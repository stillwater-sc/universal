#pragma once
// logarithm.hpp: logarithm functions for fixed-points
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cerrno>
#include <cmath>         // the <cmath> functions used below
#include <universal/number/fixpnt/math/beyond_double.hpp>
namespace sw { namespace universal {

// The logarithms compute through double. An argument beyond double's normal range, at or past 2^1024
// or below 2^-1022 (a fixpnt with more than 1024 integer or 1022 fraction bits), is split exactly
// into m 2^s with m in [1, 2], and log(x) = s log(2) + log(m): log2(2^1050) was maxpos, and log2 of
// 2^-1150 was -2^49 (#2369).
//
// log(0) is a pole: errno = ERANGE and maxneg, in both modes (as cordic::log); Modulo gave 0, the
// value of log(1). A negative argument is outside the domain: errno = EDOM and 0, as fixpnt has no NaN.

namespace detail {
	template<typename Fixpnt, typename LogOfMantissa>
	Fixpnt fixpnt_log(const Fixpnt& x, double log2_of_base_e, LogOfMantissa f) {
		if (x.iszero()) {
			errno = ERANGE;
			return Fixpnt(SpecificValue::maxneg);
		}
		if (x.isneg()) {
			errno = EDOM;
			return Fixpnt(0);
		}
		if (fixpnt_beyond_double(x)) {
			int s = 0;
			const double m = fixpnt_split(x, s);
			return Fixpnt(static_cast<double>(s) * log2_of_base_e + f(m));
		}
		return Fixpnt(f(double(x)));
	}
}

// Natural logarithm of x
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> log(fixpnt<nbits, rbits, arithmetic, bt> x) {
	return detail::fixpnt_log(x, 0.69314718055994531, [](double m) { return std::log(m); });     // ln 2
}

// Binary logarithm of x
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> log2(fixpnt<nbits, rbits, arithmetic, bt> x) {
	return detail::fixpnt_log(x, 1.0, [](double m) { return std::log2(m); });
}

// Decimal logarithm of x
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> log10(fixpnt<nbits, rbits, arithmetic, bt> x) {
	return detail::fixpnt_log(x, 0.30102999566398120, [](double m) { return std::log10(m); });   // log10(2)
}

// Natural logarithm of 1+x: x itself below 2^-1022, where log1p(x) = x - x^2/2 + ... rounds to x,
// and log(x) at or past 2^1024, where log1p(x) = log(x) + log1p(1/x) and 1/x is below double's
// precision. log1p(-1) is a pole (ERANGE, maxneg), below -1 a domain error (EDOM, 0). Below -1/2,
// 1 + x is formed exactly in fixed point first and log1p(x) = log(1 + x): double(x) rounds
// -1 + 2^-60 to -1, a pole, where log1p is -41.6 (CodeRabbit on #2369).
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> log1p(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if (detail::fixpnt_below_double(x)) return x;
	if (!x.isneg() && detail::fixpnt_beyond_double(x)) return log(x);
	if (double(x) < -0.5) {
		using W = fixpnt<nbits + 2u, rbits, arithmetic, bt>;   // holds 1 + x exactly
		W w;
		w = x;
		const W r = w + W(1);
		if (r.isneg()) { errno = EDOM; return Fixpnt(0); }
		if (r.iszero()) { errno = ERANGE; return Fixpnt(SpecificValue::maxneg); }
		Fixpnt result;
		result = log(r);
		return result;
	}
	const double d = std::log1p(double(x));
	if (d != d) {
		errno = EDOM;
		return Fixpnt(0);
	}
	return detail::fixpnt_pole_or<nbits, rbits, arithmetic, bt>(d);
}

}} // namespace sw::universal
