#pragma once
// pow.hpp: pow functions for fixed-points
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cerrno>
#include <cmath>         // the <cmath> functions used below
#include <limits>
#include <universal/number/fixpnt/math/beyond_double.hpp>
#include <universal/number/fixpnt/math/exponent.hpp>   // the power-of-two placement past double's range
namespace sw { namespace universal {

namespace detail {

	// pow(x, y) through double: past double's range, x^y = 2^(y log2 |x|) with log2 |x| from the exact
	// split of x, placed on the fixpnt grid as exp2 is: pow(2, 1050) was maxpos while exp2(1050) was
	// 2^1050 (#2369). pow(0, y < 0) is a pole: errno = ERANGE and maxpos in both modes; a negative x
	// with a y that is not an integer is a domain error: errno = EDOM and 0.
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_pow(const fixpnt<nbits, rbits, arithmetic, bt>& x, double y) {
		using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
		// a negative x with a y that is not an integer, decided on x: double(x) can be 0 or -inf past
		// double's range, where std::pow gives no NaN (CodeRabbit on #2369)
		if (x.isneg() && !(std::trunc(y) == y)) {
			errno = EDOM;
			return Fixpnt(0);
		}
		const double xd = double(x);
		const double d = std::pow(xd, y);
		if (d != d) {
			errno = EDOM;
			return Fixpnt(0);
		}
		if (x.iszero()) return fixpnt_pole_or<nbits, rbits, arithmetic, bt>(d);
		const double ad = (d < 0.0 ? -d : d);
		const bool inside = ad <= std::numeric_limits<double>::max() && ad >= std::numeric_limits<double>::min();
		if (inside && !fixpnt_beyond_double(x)) return Fixpnt(d);
		// |x|^y, with the sign of x for an odd integer y, decided on x and y: d can underflow to a zero
		// of either sign, (-1 + 2^-21)^2147483649 is 0 in double and -2^-1477 in fixpnt<1700,1600>
		// (CodeRabbit on #2372). A negative x has an integer y here, see above; an infinite y is even:
		// fmod(inf, 2) is NaN, and pow(-2, inf) is +inf
		int s = 0;
		const double m = fixpnt_split(x, s);
		const double L = y * (static_cast<double>(s) + std::log2(m < 0.0 ? -m : m));
		// a result inside double's normal range is rounded from exp2(L): the placement helpers are
		// for the extremes, and drop the bits below a coarse grid, pow(2^1024, 2^-11) was 1, not 1.5,
		// in fixpnt<1100,1> (CodeRabbit on #2372)
		const Fixpnt p = (L >= -1022.0 && L < 1024.0) ? Fixpnt(std::exp2(L)) : fixpnt_pow2_beyond<nbits, rbits, arithmetic, bt>(L);
		if (!(x.isneg() && std::isfinite(y) && std::fmod(y, 2.0) != 0.0)) return p;
		if constexpr (arithmetic == Saturate) {
			if (p == Fixpnt(SpecificValue::maxpos)) return Fixpnt(SpecificValue::maxneg);
		}
		return -p;
	}

	// bounds on a power of a positive integer, m 2^e with a K-bit m: the low bound truncates each
	// product and the high bound rounds it up, so low <= A^n <= high
	template<unsigned K, typename bt>
	struct pow_bound {
		fixpnt_native::bb<K + 2u, bt> m;
		long long e;   // 2^(2^31) for pow(2, INT_MIN): past int
	};

	template<unsigned K, typename bt>
	pow_bound<K, bt> pow_bound_mul(const pow_bound<K, bt>& a, const pow_bound<K, bt>& b, bool up) {
		using P = fixpnt_native::bb<2u * K + 5u, bt>;
		P p(a.m);
		p *= P(b.m);   // a.m, b.m <= 2^K: exact
		long long e = a.e + b.e;
		const int len = p.msb() + 1;
		if (len > static_cast<int>(K)) {
			const int sh = len - static_cast<int>(K);
			const bool lost = p.any(static_cast<unsigned>(sh - 1));
			p >>= sh;
			e += sh;
			if (up && lost) ++p;   // at most 2^K
		}
		return pow_bound<K, bt>{ fixpnt_native::bb<K + 2u, bt>(p), e };
	}

	// the fixpnt nearest x^n, or false when the K-bit bounds do not decide it
	template<unsigned K, unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	bool fixpnt_ipow_bounded(const fixpnt_native::bb<nbits + 1u, bt>& A, bool negative, unsigned long long n, bool reciprocal,
	                         fixpnt<nbits, rbits, arithmetic, bt>& result) {
		using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
		pow_bound<K, bt> lo{ fixpnt_native::bb<K + 2u, bt>(1), 0 }, hi = lo;
		pow_bound<K, bt> blo{ fixpnt_native::bb<K + 2u, bt>(A), 0 }, bhi = blo;   // A < 2^nbits <= 2^K: exact
		for (unsigned long long k = n; k > 0; k >>= 1) {
			if (k & 1u) {
				lo = pow_bound_mul(lo, blo, false);
				hi = pow_bound_mul(hi, bhi, true);
			}
			if (k > 1) {
				blo = pow_bound_mul(blo, blo, false);
				bhi = pow_bound_mul(bhi, bhi, true);
			}
		}
		// x^n = A^n 2^(-rbits n): in units of the lsb, A^n 2^(rbits (1 - n)), and x^-n = 2^(rbits (n + 1)) / A^n
		const long long r = static_cast<long long>(rbits);
		const long long nn = static_cast<long long>(n);
		auto clampL = [](long long v) -> int {
			constexpr long long big = 1ll << 30;
			return static_cast<int>(v > big ? big : (v < -big ? -big : v));
		};
		Fixpnt a, b;
		if (!reciprocal) {
			a = fixpnt_native::place<nbits, rbits, arithmetic, bt>(negative, lo.m, clampL(lo.e + r * (1 - nn)));
			b = fixpnt_native::place<nbits, rbits, arithmetic, bt>(negative, hi.m, clampL(hi.e + r * (1 - nn)));
		}
		else {
			const fixpnt_native::bb<2u, bt> one(1);
			a = fixpnt_native::divide<nbits, rbits, arithmetic, bt>(negative, one, clampL(r * (nn + 1) - lo.e), lo.m);
			b = fixpnt_native::divide<nbits, rbits, arithmetic, bt>(negative, one, clampL(r * (nn + 1) - hi.e), hi.m);
		}
		result = b;
		if constexpr (arithmetic == Modulo) {
			// past the range the bounds wrap: two truncated bounds can agree on low bits neither has
			// (10.5^23 in fixpnt<8,1> gave 0 from both at K = 72), so there agreement decides only an
			// exact power, equal bounds
			const bool exact = (lo.e == hi.e) && (lo.m == hi.m);
			const long long top = static_cast<long long>(nbits) - 1;
			const bool inRange = !reciprocal
				? (hi.m.msb() + hi.e + r * (1 - nn) < top)    // |x^n| <= hi < 2^(nbits-1) lsb
				: (r * (nn + 1) - lo.e - lo.m.msb() <= top);  // |x^-n| <= 2^S / lo < 2^(nbits-1) lsb
			if (!exact && !inRange) return false;
		}
		return a == b;
	}
}

// x^n, the integer power (#1875), correctly rounded once: it was std::pow(double(x), double(n)), so
// fixpnt<96,0>(3)^40 lost its low bits (#2369). The power of the magnitude is bounded from below and
// above with nbits + 64 bits, then 2 nbits + 192; when both bounds round to the same fixpnt that is the
// result. An exact power (an integer power of an integer that fits the bounds, every tie among them)
// has equal bounds. A Modulo result past the range keeps the low bits of the wider high bound, which
// are exact when the power has at most 2 nbits + 192 significant bits; for an integer x it is exact for
// every n, by modular square and multiply. x^0 is 1; 0^n for n < 0 is a pole: errno = ERANGE and maxpos.
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> pow(fixpnt<nbits, rbits, arithmetic, bt> x, int n) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if (n == 0) return Fixpnt(1);
	const bool reciprocal = (n < 0);
	const unsigned long long un = reciprocal ? 0ull - static_cast<unsigned long long>(static_cast<long long>(n)) : static_cast<unsigned long long>(n);
	if (x.iszero()) {
		if (!reciprocal) return Fixpnt(0);
		errno = ERANGE;
		return Fixpnt(SpecificValue::maxpos);
	}
	bool xneg = false;
	const auto A = fixpnt_native::magnitude(x, xneg);
	const bool negative = xneg && (un & 1u);
	if constexpr (arithmetic == Modulo) {
		// an integer x: x^n mod 2^(nbits - rbits) by square and multiply, in nbits + 1 bits that wrap,
		// exact for every n, where the bounds below hold 2 nbits + 192 significant bits of the power
		bool integral = !reciprocal;
		for (unsigned i = 0; integral && i < rbits; ++i) integral = !A.at(i);
		if (integral) {
			auto base = A;
			base >>= static_cast<int>(rbits);   // |x|
			decltype(base) p(1);
			for (unsigned long long e = un; e != 0; e >>= 1) {
				if (e & 1u) { p *= base; p.setbit(nbits, false); }   // the low nbits are all that count
				base *= base;
				base.setbit(nbits, false);
			}
			return fixpnt_native::place<nbits, rbits, arithmetic, bt>(negative, p, static_cast<int>(rbits));
		}
	}
	Fixpnt result;
	if (detail::fixpnt_ipow_bounded<nbits + 64u>(A, negative, un, reciprocal, result)) return result;
	detail::fixpnt_ipow_bounded<2u * nbits + 192u>(A, negative, un, reciprocal, result);
	return result;
}

// x^y: an integer y is the integer power above, exact where std::pow(double, double) is not
// (fixpnt<5,0,Modulo>(13)^15 was 8, the low bits of the double 13^15, not 5); any other y goes
// through double (#2369)
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> pow(fixpnt<nbits, rbits, arithmetic, bt> x, double y) {
	// INT_MIN included: -2^31 is an int, and through double 1 + 2^-60 is 1 (CodeRabbit on #2372)
	if (std::trunc(y) == y && y >= -2147483648.0 && y <= 2147483647.0) return pow(x, static_cast<int>(y));
	return detail::fixpnt_pow(x, y);
}

template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> pow(fixpnt<nbits, rbits, arithmetic, bt> x, fixpnt<nbits, rbits, arithmetic, bt> y) {
	return pow(x, double(y));   // an integer y past 2^53 is past the int range too
}

}} // namespace sw::universal
