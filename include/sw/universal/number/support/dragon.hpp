#pragma once
// dragon.hpp: exact binary floating-point to decimal string conversion
//
// Copyright (C) 2017-2025 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A binary floating-point value v = f * 2^e is a finite decimal fraction:
//   e >= 0:  v = (f * 2^e)              an integer
//   e <  0:  v = (f * 5^(-e)) * 10^e    because 2^e = 5^(-e) * 10^e
// So the exact decimal digits of v are the digits of one big integer, f * 2^e or f * 5^(-e),
// computed here with support::decimal. This is the fixed-format mode of Dragon4 (Steele and
// White, 1990): every digit is exact, so rounding the digits to the requested precision is
// correctly rounded, and a tie is a true tie of the exact value (#2230).
//
// The digits are then formatted with the semantics of std::ostream (C's printf):
//   scientific   %e: precision + 1 significant digits, d.ddde+xx
//   fixed        %f: precision digits after the decimal point
//   neither      %g: precision significant digits (0 means 1), fixed for exponents in
//                    [-4, precision), scientific otherwise, trailing zeros removed
// Rounding is round-half-to-even on the exact value, as glibc's printf does.
// showpos, showpoint and uppercase are honoured. hexfloat (fixed | scientific) is not
// supported and is formatted as scientific.

#include <cstdint>
#include <string>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <universal/number/support/decimal.hpp>

namespace sw { namespace universal {

// Forward declarations
namespace internal {
	template<unsigned fbits> class value;
}

namespace dragon {

/// <summary>
/// Dragon context: configuration for decimal conversion
/// </summary>
struct dragon_context {
	std::ios_base::fmtflags flags;
	std::streamsize precision;
	bool use_scientific;
	bool use_fixed;
	bool show_pos;
	bool show_point;
	bool uppercase;

	dragon_context(std::ios_base::fmtflags f = std::ios_base::dec, std::streamsize prec = 6)
		: flags(f), precision(prec)
	{
		use_scientific = (flags & std::ios_base::scientific) != 0;
		use_fixed = (flags & std::ios_base::fixed) != 0;
		show_pos = (flags & std::ios_base::showpos) != 0;
		show_point = (flags & std::ios_base::showpoint) != 0;
		uppercase = (flags & std::ios_base::uppercase) != 0;

		// fixed | scientific is hexfloat in std::ostream, which is not supported: use scientific
		if (use_scientific && use_fixed) use_fixed = false;

		// a negative precision means the default, as in printf; a precision of 0 stays 0
		if (precision < 0) precision = 6;
	}
};

/// <summary>
/// multiply_by_small: d *= m, for the magnitude of d, with m < 2^32
/// </summary>
inline void multiply_by_small(support::decimal& d, uint32_t m) {
	if (d.iszero()) return;
	uint64_t carry = 0;
	for (auto& digit : d) {
		uint64_t t = static_cast<uint64_t>(digit) * m + carry;
		digit = static_cast<uint8_t>(t % 10);
		carry = t / 10;
	}
	while (carry > 0) {
		d.push_back(static_cast<uint8_t>(carry % 10));
		carry /= 10;
	}
	d.unpad();
}

/// <summary>
/// multiply_by_power_of_2: d *= 2^exp
/// </summary>
inline void multiply_by_power_of_2(support::decimal& d, int exp) {
	// 2^31 per pass: a digit times 2^31 plus the carry stays below 2^64
	while (exp >= 31) {
		multiply_by_small(d, 1u << 31);
		exp -= 31;
	}
	if (exp > 0) multiply_by_small(d, 1u << exp);
}

/// <summary>
/// multiply_by_power_of_5: d *= 5^exp
/// </summary>
inline void multiply_by_power_of_5(support::decimal& d, int exp) {
	constexpr uint32_t five13 = 1220703125u;  // 5^13, the largest power of 5 below 2^32
	while (exp >= 13) {
		multiply_by_small(d, five13);
		exp -= 13;
	}
	uint32_t m = 1;
	for (int i = 0; i < exp; ++i) m *= 5;
	if (m > 1) multiply_by_small(d, m);
}

/// <summary>
/// exact_digits: the exact decimal digits of f * 2^e, most significant first, without
/// trailing zeros. The value is d1.d2d3... * 10^decimal_exponent. A zero f gives "".
/// </summary>
inline std::string exact_digits(const support::decimal& f, int e, int& decimal_exponent) {
	decimal_exponent = 0;
	if (f.iszero()) return std::string();
	support::decimal n = f;
	n.setpos();
	int q = 0;  // the value is n * 10^q
	if (e >= 0) {
		multiply_by_power_of_2(n, e);
	}
	else {
		multiply_by_power_of_5(n, -e);
		q = e;
	}
	std::string digits;
	digits.reserve(n.size());
	for (auto it = n.rbegin(); it != n.rend(); ++it) digits += static_cast<char>('0' + *it);
	decimal_exponent = static_cast<int>(digits.size()) - 1 + q;
	std::size_t last = digits.find_last_not_of('0');
	digits.erase(last + 1);
	return digits;
}

/// <summary>
/// round_digits: round the exact digits d1.d2d3... * 10^decimal_exp to their first `keep`
/// digits, round half to even. keep may be 0 or negative: the rounding position is then above
/// the leading digit. A result of zero is "". A carry out of the leading digit increments
/// decimal_exp.
/// </summary>
inline void round_digits(std::string& digits, int& decimal_exp, long long keep) {
	if (digits.empty() || keep >= static_cast<long long>(digits.size())) return;
	if (keep < 0) {  // below half a unit of the rounding position
		digits.clear();
		return;
	}
	std::size_t k = static_cast<std::size_t>(keep);
	char next = digits[k];
	bool rest = digits.find_first_not_of('0', k + 1) != std::string::npos;
	bool odd = (k > 0) && (((digits[k - 1] - '0') & 1) != 0);
	bool up = (next > '5') || (next == '5' && (rest || odd));
	digits.erase(k);
	if (up) {
		std::size_t i = k;
		while (i > 0 && digits[i - 1] == '9') {
			digits[i - 1] = '0';
			--i;
		}
		if (i == 0) {  // a carry out of the leading digit, or keep == 0
			digits.insert(digits.begin(), '1');
			++decimal_exp;
		}
		else {
			++digits[i - 1];
		}
	}
	std::size_t last = digits.find_last_not_of('0');
	if (last == std::string::npos) digits.clear();
	else digits.erase(last + 1);
}

// the digit of 10^power in d1.d2d3... * 10^decimal_exp, '0' outside the digits
inline char digit_at(const std::string& digits, int decimal_exp, long long power) {
	long long i = static_cast<long long>(decimal_exp) - power;
	if (digits.empty() || i < 0 || i >= static_cast<long long>(digits.size())) return '0';
	return digits[static_cast<std::size_t>(i)];
}

// fixed notation of already rounded digits, `fraction` digits after the decimal point
inline std::string fixed_body(const std::string& digits, int decimal_exp, long long fraction, bool show_point) {
	std::string s;
	if (digits.empty() || decimal_exp < 0) {
		s += '0';
	}
	else {
		for (long long p = decimal_exp; p >= 0; --p) s += digit_at(digits, decimal_exp, p);
	}
	if (fraction > 0 || show_point) s += '.';
	for (long long p = -1; p >= -fraction; --p) s += digit_at(digits, decimal_exp, p);
	return s;
}

// scientific notation of already rounded digits, `fraction` digits after the decimal point
inline std::string scientific_body(const std::string& digits, int decimal_exp, long long fraction, bool show_point, bool uppercase) {
	int e = digits.empty() ? 0 : decimal_exp;
	std::string s;
	// the leading digit is the digit of 10^0 of the significand d1.d2d3...
	s += digit_at(digits, 0, 0);
	if (fraction > 0 || show_point) s += '.';
	for (long long p = -1; p >= -fraction; --p) s += digit_at(digits, 0, p);
	s += uppercase ? 'E' : 'e';
	s += (e < 0) ? '-' : '+';
	long long a = (e < 0) ? -static_cast<long long>(e) : static_cast<long long>(e);
	if (a < 10) s += '0';
	s += std::to_string(a);
	return s;
}

// %g: remove the trailing zeros of the fraction, and the decimal point if no fraction is left
inline void strip_fraction_zeros(std::string& s) {
	std::size_t dot = s.find('.');
	if (dot == std::string::npos) return;
	std::size_t end = s.find_first_of("eE", dot);
	if (end == std::string::npos) end = s.size();
	std::size_t last = end;
	while (last > dot + 1 && s[last - 1] == '0') --last;
	if (last == dot + 1) last = dot;
	s.erase(last, end - last);
}

/// <summary>
/// format_decimal_string: format the exact digits d1.d2d3... * 10^decimal_exp according to the
/// context, rounding them to the context's precision. Empty digits are a zero.
/// </summary>
inline std::string format_decimal_string(bool sign, const std::string& digits, int decimal_exp, const dragon_context& ctx) {
	std::string d = digits;
	int e = decimal_exp;
	long long precision = static_cast<long long>(ctx.precision);
	std::string body;
	if (ctx.use_fixed) {
		round_digits(d, e, static_cast<long long>(e) + 1 + precision);
		body = fixed_body(d, e, precision, ctx.show_point);
	}
	else if (ctx.use_scientific) {
		round_digits(d, e, precision + 1);
		body = scientific_body(d, e, precision, ctx.show_point, ctx.uppercase);
	}
	else {
		long long P = (precision == 0) ? 1 : precision;
		round_digits(d, e, P);
		long long X = d.empty() ? 0 : e;
		if (P > X && X >= -4) {
			body = fixed_body(d, e, P - 1 - X, ctx.show_point);
		}
		else {
			body = scientific_body(d, e, P - 1, ctx.show_point, ctx.uppercase);
		}
		if (!ctx.show_point) strip_fraction_zeros(body);
	}

	std::string s;
	if (sign) s += '-';
	else if (ctx.show_pos) s += '+';
	return s + body;
}

/// <summary>
/// to_decimal_string: decimal string of (-1)^sign * mantissa * 2^scale
/// fbits is the number of fraction bits of the source format; the conversion is exact and
/// does not need it.
/// </summary>
inline std::string to_decimal_string(bool sign, int scale, const support::decimal& mantissa, int /* fbits */,
                                      std::ios_base::fmtflags flags = std::ios_base::dec,
                                      std::streamsize precision = 6) {
	dragon_context ctx(flags, precision);
	int decimal_exp = 0;
	std::string digits = exact_digits(mantissa, scale, decimal_exp);
	return format_decimal_string(sign, digits, decimal_exp, ctx);
}

} // namespace dragon

}} // namespace sw::universal
