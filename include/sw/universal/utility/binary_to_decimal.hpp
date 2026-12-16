#pragma once
// binary_to_decimal.hpp: correctly rounded decimal digits of a sum of doubles
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under
// an MIT Open Source license.
//
// -----------------------------------------------------------------------------
// What this does
// -----------------------------------------------------------------------------
//
// The multi-double types (dd, qd, and the floatcascade-based dd_cascade, td_cascade and
// qd_cascade) hold a value as an unevaluated sum of doubles. Their decimal output scaled the
// value by a power of ten and peeled off one digit at a time, multiplying by ten in their own
// arithmetic. Every step of that rounds, so the last digits were not correctly rounded and a
// value printed at full precision did not parse back to itself: dd at 34 significant digits
// failed for about 1 value in 3 (#2226).
//
// The sum of a finite set of doubles is a dyadic rational, so its decimal expansion is finite
// and can be computed exactly. This header does that with a small unsigned big integer:
//
//     |v[0] + ... + v[n-1]| = M * 2^E          (M an integer, E = min(0, smallest limb exponent))
//                           = M * 5^-E * 10^E
//
// and then rounds the digit string of M * 5^-E to the requested number of significant digits, to
// nearest, ties to even. The parse side (decimal_to_binary::parse_expansion) converts exactly at a
// width that follows the string, deep enough for every limb an expansion can hold. A value reads
// back from its exact expansion, and a value whose limbs are all in use reads back once printed
// to half a unit in the last place of its last limb. No fixed digit count does that for every
// value: the limbs are not one fixed-width significand, and a zero limb is a spare one that the
// nearest value to a rounded string uses for the string's own rounding error.
//
// Cost: proportional to the span of the limb exponents. A typical dd (limbs 2^-60 apart)
// needs a few hundred bits; the extreme span, a limb near DBL_MAX with one near 2^-1074,
// needs about 4600 bits and 1400 digits, still well under a millisecond.

#include <algorithm>   // std::reverse
#include <cmath>       // std::frexp, std::ldexp, std::isfinite
#include <cstddef>
#include <cstdint>
#include <limits>      // std::numeric_limits<double>::infinity
#include <string>
#include <vector>

namespace sw { namespace universal { namespace binary_to_decimal {

namespace detail {

// little-endian base 2^32 magnitude
using limbs = std::vector<std::uint32_t>;

inline void trim(limbs& x) {
	while (!x.empty() && x.back() == 0) x.pop_back();
}

// x += m * 2^shift
inline void add_shifted(limbs& x, std::uint64_t m, unsigned shift) {
	const std::size_t word = shift / 32u;
	const unsigned    bit  = shift % 32u;
	// m << bit spans at most three 32-bit words
	std::uint32_t part[3];
	part[0] = static_cast<std::uint32_t>(m << bit);
	part[1] = static_cast<std::uint32_t>((bit == 0) ? (m >> 32) : (m >> (32u - bit)));
	part[2] = static_cast<std::uint32_t>((bit == 0) ? 0u : (m >> (64u - bit)));
	if (x.size() < word + 4) x.resize(word + 4, 0u);
	std::uint64_t carry = 0;
	std::size_t i = word;
	for (unsigned k = 0; k < 3; ++k, ++i) {
		const std::uint64_t s = std::uint64_t(x[i]) + part[k] + carry;
		x[i] = static_cast<std::uint32_t>(s);
		carry = s >> 32;
	}
	while (carry != 0) {
		if (i == x.size()) x.push_back(0u);
		const std::uint64_t s = std::uint64_t(x[i]) + carry;
		x[i] = static_cast<std::uint32_t>(s);
		carry = s >> 32;
		++i;
	}
}

inline int compare(const limbs& a, const limbs& b) {
	if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
	for (std::size_t i = a.size(); i-- > 0;) {
		if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
	}
	return 0;
}

// a -= b, precondition a >= b, both trimmed
inline void subtract(limbs& a, const limbs& b) {
	std::int64_t borrow = 0;
	for (std::size_t i = 0; i < a.size(); ++i) {
		std::int64_t d = std::int64_t(a[i]) - borrow - (i < b.size() ? std::int64_t(b[i]) : 0);
		borrow = (d < 0) ? 1 : 0;
		if (d < 0) d += (std::int64_t(1) << 32);
		a[i] = static_cast<std::uint32_t>(d);
	}
	trim(a);
}

inline void multiply_small(limbs& x, std::uint32_t f) {
	std::uint64_t carry = 0;
	for (auto& w : x) {
		const std::uint64_t p = std::uint64_t(w) * f + carry;
		w = static_cast<std::uint32_t>(p);
		carry = p >> 32;
	}
	if (carry != 0) x.push_back(static_cast<std::uint32_t>(carry));
}

// x *= 5^k
inline void multiply_by_5_to_the(limbs& x, unsigned k) {
	constexpr std::uint32_t five13 = 1220703125u;   // 5^13, the largest power of 5 below 2^32
	while (k >= 13) { multiply_small(x, five13); k -= 13; }
	std::uint32_t f = 1;
	while (k-- > 0) f *= 5u;
	if (f != 1) multiply_small(x, f);
}

// x /= d, returns the remainder; x stays trimmed
inline std::uint32_t divide_small(limbs& x, std::uint32_t d) {
	std::uint64_t rem = 0;
	for (std::size_t i = x.size(); i-- > 0;) {
		const std::uint64_t cur = (rem << 32) | x[i];
		x[i] = static_cast<std::uint32_t>(cur / d);
		rem = cur % d;
	}
	trim(x);
	return static_cast<std::uint32_t>(rem);
}

// decimal digits of x, most significant first, no leading zeros; x is consumed
inline std::string to_decimal(limbs& x) {
	std::string out;
	while (!x.empty()) {
		std::uint32_t chunk = divide_small(x, 1000000000u);
		for (int k = 0; k < 9; ++k) {
			out.push_back(static_cast<char>('0' + chunk % 10u));
			chunk /= 10u;
		}
	}
	while (out.size() > 1 && out.back() == '0') out.pop_back();
	std::reverse(out.begin(), out.end());
	return out;
}

} // namespace detail

// A stream precision as a digit count. A negative precision means nothing as a count and is 0,
// as #1404 has it for blocktriple. The exact expansion of a sum of doubles has at most about 1400
// significant digits and none below 2^-1126, so every digit past max_precision is 0: the count is
// capped there, which also keeps it inside int. A precision of 2^32 - 1 used to narrow to -1 and
// put the string's terminator into the output (#2226).
inline constexpr long long max_precision = 65536;
template<typename Size>
constexpr int digit_count(Size precision) noexcept {
	const long long p = static_cast<long long>(precision);
	return p < 0 ? 0 : static_cast<int>(p > max_precision ? max_precision : p);
}

// How a set of limbs that is not all finite prints: 0 when every limb is finite, 1 for +inf,
// -1 for -inf, 2 for NaN (a NaN limb, or infinities of both signs). A multi-double's isinf() and
// isnan() read the leading limb only, so a raw {1, +inf} reached the digit generator, which
// refuses a non-finite limb, and printed as 0 (#2226).
inline int nonfinite(const double* v, std::size_t n) noexcept {
	bool pos = false, neg = false;
	for (std::size_t i = 0; i < n; ++i) {
		if (v[i] != v[i]) return 2;
		if (v[i] == std::numeric_limits<double>::infinity()) pos = true;
		if (v[i] == -std::numeric_limits<double>::infinity()) neg = true;
	}
	if (pos && neg) return 2;
	return pos ? 1 : (neg ? -1 : 0);
}

// The exact sum of finite limbs: |v[0] + ... + v[n-1]| = mag * 2^emin, with emin <= 0. Returns the
// sign of the sum, -1, 0 or +1, which need not be the sign of v[0] when the limbs overlap: {1, -2}
// is -1. Precondition: every limb is finite.
inline int exact_sum(const double* v, std::size_t n, detail::limbs& mag, int& emin) {
	mag.clear();
	emin = 0;
	bool any = false;
	for (std::size_t i = 0; i < n; ++i) {
		if (v[i] == 0.0) continue;
		int e;
		(void)std::frexp(v[i], &e);
		e -= 53;   // v[i] = integer significand * 2^e, the significand below 2^53
		if (!any || e < emin) emin = e;
		any = true;
	}
	if (!any) return 0;
	if (emin > 0) emin = 0;   // an integer sum: shift the limbs up to it, so mag is the value itself

	// sum the limbs as integers scaled by 2^-emin, positive and negative parts apart
	detail::limbs pos, neg;
	for (std::size_t i = 0; i < n; ++i) {
		if (v[i] == 0.0) continue;
		int e;
		const double m = std::frexp(v[i], &e);
		const std::uint64_t significand = static_cast<std::uint64_t>(std::ldexp(m < 0 ? -m : m, 53));
		const unsigned shift = static_cast<unsigned>((e - 53) - emin);
		detail::add_shifted(m < 0 ? neg : pos, significand, shift);
	}
	detail::trim(pos);
	detail::trim(neg);
	const int c = detail::compare(pos, neg);
	if (c == 0) return 0;   // the limbs cancel exactly
	if (c > 0) { detail::subtract(pos, neg); mag.swap(pos); }
	else       { detail::subtract(neg, pos); mag.swap(neg); }
	return c;
}

// The sign of the exact sum of finite limbs: -1, 0 or +1. A multi-double's sign() and iszero()
// read the leading limb only, so {0, 1} printed 0 and {1, -2} printed 1 (#2226).
inline int sum_sign(const double* v, std::size_t n) {
	detail::limbs mag;
	int emin;
	return exact_sum(v, n, mag, emin);
}

// The sign of a multi-double whose limbs sum to zero: negative only when every limb is zero and the
// leading one is -0.0. Limbs that cancel exactly give +0, as IEEE addition does, so {-1, 1} and
// {1, -1} both print 0 (#2246).
inline bool zero_is_negative(const double* v, std::size_t n) {
	for (std::size_t i = 0; i < n; ++i) if (v[i] != 0.0) return false;
	return n > 0 && std::signbit(v[0]);
}

// The exact decimal expansion of |v[0] + ... + v[n-1]|: digits[0] has weight 10^exponent. Returns
// false for a zero sum or a non-finite limb, with digits empty.
inline bool exact_digits(const double* v, std::size_t n, std::string& digits, int& exponent) {
	digits.clear();
	exponent = 0;
	for (std::size_t i = 0; i < n; ++i) if (!std::isfinite(v[i])) return false;
	detail::limbs mag;
	int emin = 0;
	if (exact_sum(v, n, mag, emin) == 0) return false;

	// value = mag * 2^emin = mag * 5^-emin * 10^emin
	detail::multiply_by_5_to_the(mag, static_cast<unsigned>(-emin));
	digits = detail::to_decimal(mag);
	exponent = static_cast<int>(digits.size()) - 1 + emin;
	return true;
}

// Round an exact digit string (most significant first, no leading zero) to `keep` digits, to
// nearest, ties to even. Returns true when the rounding carried into a new leading digit, in
// which case the result is "1000..." and the caller adds one to the decimal exponent.
// keep == 0 rounds the whole string against half a unit of the leading digit's position; the
// result is then "" (rounded down) or "1" (rounded up, with the carry flag set).
inline bool round_digits(std::string& digits, std::size_t keep) {
	if (digits.size() <= keep) {
		digits.append(keep - digits.size(), '0');
		return false;
	}
	bool up;
	const char first = digits[keep];
	if (first > '5') up = true;
	else if (first < '5') up = false;
	else {
		bool sticky = false;
		for (std::size_t i = keep + 1; i < digits.size(); ++i) if (digits[i] != '0') { sticky = true; break; }
		// a tie rounds to even; with nothing kept, the "last digit" is an implied 0
		up = sticky || (keep > 0 && ((digits[keep - 1] - '0') & 1));
	}
	digits.resize(keep);
	if (!up) return false;
	for (std::size_t i = keep; i-- > 0;) {
		if (digits[i] == '9') { digits[i] = '0'; continue; }
		++digits[i];
		return false;
	}
	// every kept digit was 9, or nothing was kept
	digits.insert(digits.begin(), '1');
	if (digits.size() > keep && keep > 0) digits.pop_back();
	return true;
}

// The to_digits contract of dd, qd and floatcascade: `precision` significant digits of
// |v[0] + ... + v[n-1]|, correctly rounded, written to s[0 .. precision-1] with s[precision] = 0,
// and the decimal exponent of s[0] in `exponent`. A zero sum writes zeros and exponent 0.
// s must hold at least precision + 1 characters.
inline void to_digits(const double* v, std::size_t n, std::vector<char>& s, int& exponent, int precision) {
	if (precision < 0) precision = 0;
	if (s.size() < static_cast<std::size_t>(precision) + 1) s.resize(static_cast<std::size_t>(precision) + 1);
	std::string d;
	int e = 0;
	if (!exact_digits(v, n, d, e)) {
		for (int i = 0; i < precision; ++i) s[static_cast<std::size_t>(i)] = '0';
		s[static_cast<std::size_t>(precision)] = 0;
		exponent = 0;
		return;
	}
	if (round_digits(d, static_cast<std::size_t>(precision))) ++e;
	for (int i = 0; i < precision; ++i) s[static_cast<std::size_t>(i)] = d[static_cast<std::size_t>(i)];
	s[static_cast<std::size_t>(precision)] = 0;
	exponent = e;
}

// The float field of a stream: std::fixed (%f), std::scientific (%e), or neither, which is %g, as
// std::ostream prints a double under std::defaultfloat (#2252).
enum class float_format { fixed, scientific, general };

namespace detail {

// Round the exact digits d1.d2d3... * 10^exponent to their first `keep` digits, to nearest, ties to
// even. keep may be 0 or negative: the rounding position is then above the leading digit. Trailing
// zeros are dropped and a result of zero is "". A carry out of the leading digit increments exponent.
inline void round_at(std::string& digits, int& exponent, long long keep) {
	if (digits.empty() || keep >= static_cast<long long>(digits.size())) return;
	if (keep < 0) {   // below half a unit of the rounding position
		digits.clear();
		return;
	}
	const std::size_t k = static_cast<std::size_t>(keep);
	const char next = digits[k];
	const bool rest = digits.find_first_not_of('0', k + 1) != std::string::npos;
	const bool odd = (k > 0) && (((digits[k - 1] - '0') & 1) != 0);   // with nothing kept, the digit is an implied 0
	const bool up = (next > '5') || (next == '5' && (rest || odd));
	digits.erase(k);
	if (up) {
		std::size_t i = k;
		while (i > 0 && digits[i - 1] == '9') {
			digits[i - 1] = '0';
			--i;
		}
		if (i == 0) {   // a carry out of the leading digit, or nothing kept
			digits.insert(digits.begin(), '1');
			++exponent;
		}
		else {
			++digits[i - 1];
		}
	}
	const std::size_t last = digits.find_last_not_of('0');
	if (last == std::string::npos) digits.clear();
	else digits.erase(last + 1);
}

// the digit of 10^power in d1.d2d3... * 10^exponent, '0' outside the digits
inline char digit_at(const std::string& digits, int exponent, long long power) {
	const long long i = static_cast<long long>(exponent) - power;
	if (digits.empty() || i < 0 || i >= static_cast<long long>(digits.size())) return '0';
	return digits[static_cast<std::size_t>(i)];
}

// rounded digits in fixed notation, `fraction` digits after the point
inline std::string fixed_body(const std::string& digits, int exponent, long long fraction, bool showpoint) {
	std::string s;
	if (digits.empty() || exponent < 0) s += '0';
	else for (long long p = exponent; p >= 0; --p) s += digit_at(digits, exponent, p);
	if (fraction > 0 || showpoint) s += '.';
	for (long long p = -1; p >= -fraction; --p) s += digit_at(digits, exponent, p);
	return s;
}

// rounded digits in scientific notation, `fraction` digits after the point, an exponent of at least
// two digits as printf writes it
inline std::string scientific_body(const std::string& digits, int exponent, long long fraction, bool showpoint, bool uppercase) {
	const int e = digits.empty() ? 0 : exponent;
	std::string s;
	s += digit_at(digits, 0, 0);   // the significand d1.d2d3...
	if (fraction > 0 || showpoint) s += '.';
	for (long long p = -1; p >= -fraction; --p) s += digit_at(digits, 0, p);
	s += uppercase ? 'E' : 'e';
	s += (e < 0) ? '-' : '+';
	const int a = (e < 0) ? -e : e;
	if (a < 10) s += '0';
	s += std::to_string(a);
	return s;
}

// %g without '#': drop the fraction's trailing zeros, and the point when no fraction is left
inline void strip_fraction_zeros(std::string& s) {
	const std::size_t dot = s.find('.');
	if (dot == std::string::npos) return;
	std::size_t end = s.find_first_of("eE", dot);
	if (end == std::string::npos) end = s.size();
	std::size_t last = end;
	while (last > dot + 1 && s[last - 1] == '0') --last;
	if (last == dot + 1) last = dot;
	s.erase(last, end - last);
}

} // namespace detail

// |v[0] + ... + v[n-1]| as printf prints a double with "%.*f", "%.*e" or "%.*g" (the field), and
// with the '#' flag when showpoint is set; the sign is the caller's. Rounded once, to nearest, ties
// to even, from the exact decimal expansion. A zero sum prints as a zero in that notation. %g takes
// precision significant digits (0 counts as 1), prints fixed when the rounded value's decimal
// exponent X satisfies precision > X >= -4 and scientific otherwise, and drops trailing zeros
// unless showpoint. Precondition: every limb is finite.
inline std::string format(const double* v, std::size_t n, int precision, float_format field, bool showpoint, bool uppercase) {
	const long long p = precision < 0 ? 0 : precision;
	std::string d;
	int e = 0;
	if (!exact_digits(v, n, d, e)) d.clear();   // a zero sum
	if (field == float_format::fixed) {
		detail::round_at(d, e, static_cast<long long>(e) + 1 + p);
		return detail::fixed_body(d, e, p, showpoint);
	}
	if (field == float_format::scientific) {
		detail::round_at(d, e, p + 1);
		return detail::scientific_body(d, e, p, showpoint, uppercase);
	}
	const long long P = (p == 0) ? 1 : p;
	detail::round_at(d, e, P);
	const long long X = d.empty() ? 0 : e;
	std::string body = (P > X && X >= -4) ? detail::fixed_body(d, e, P - 1 - X, showpoint)
	                                      : detail::scientific_body(d, e, P - 1, showpoint, uppercase);
	if (!showpoint) detail::strip_fraction_zeros(body);
	return body;
}

}}} // namespace sw::universal::binary_to_decimal
