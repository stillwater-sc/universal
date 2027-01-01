#pragma once
// hyperbolic.hpp: hyperbolic functions for fixed-points
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cerrno>
#include <cmath>
#include <limits>
#include <universal/number/fixpnt/math/beyond_double.hpp>
#include <universal/number/fixpnt/math/exponent.hpp>   // the power-of-two placement past double's range
#include <universal/number/fixpnt/math/logarithm.hpp>

namespace sw { namespace universal {

// The hyperbolic functions compute through double. Past double's range sinh and cosh are
// +-exp(|x|) / 2, placed on the fixpnt grid as exp is: they saturated at 2^1024 while exp(800) gave
// 2^1154 (#2369). Below 2^-1022 the odd functions return x, as f(x) = x + O(x^3) rounds to it, and
// asinh and acosh of an argument past 2^1024 are log(2x) = log(x) + log(2).

// hyperbolic sine of an angle of x radians
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> sinh(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if (detail::fixpnt_below_double(x)) return x;
	const double xd = double(x);
	const double d = std::sinh(xd);
	if (d > std::numeric_limits<double>::max() || d < -std::numeric_limits<double>::max()) {
		const double ax = (xd < 0.0 ? -xd : xd);
		const Fixpnt h = detail::fixpnt_pow2_beyond<nbits, rbits, arithmetic, bt>(ax * 1.4426950408889634 - 1.0);   // exp(|x|) / 2
		if (xd > 0.0) return h;
		if constexpr (arithmetic == Saturate) {
			if (h == Fixpnt(SpecificValue::maxpos)) return Fixpnt(SpecificValue::maxneg);
		}
		return -h;
	}
	return Fixpnt(d);
}

// hyperbolic cosine of an angle of x radians
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> cosh(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	const double xd = double(x);
	const double d = std::cosh(xd);
	if (d > std::numeric_limits<double>::max()) {
		const double ax = (xd < 0.0 ? -xd : xd);
		return detail::fixpnt_pow2_beyond<nbits, rbits, arithmetic, bt>(ax * 1.4426950408889634 - 1.0);   // exp(|x|) / 2
	}
	return Fixpnt(d);
}

// hyperbolic tangent of an angle of x radians
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> tanh(fixpnt<nbits, rbits, arithmetic, bt> x) {
	if (detail::fixpnt_below_double(x)) return x;
	return fixpnt<nbits, rbits, arithmetic, bt>(std::tanh(double(x)));
}

// inverse hyperbolic tangent: atanh(+-1) is a pole, errno = ERANGE and maxpos or maxneg in both modes
// (as cordic::atanh); beyond +-1 a domain error, errno = EDOM and 0. For |x| > 1/2 the distance
// r = 1 - |x| is formed exactly in fixed point first, atanh(|x|) = (log(2 - r) - log(r)) / 2: double(x)
// rounds 1 - 2^-60 to 1, a pole, where atanh is 21.1 (CodeRabbit on #2369).
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> atanh(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if (detail::fixpnt_below_double(x)) return x;
	const double xd = double(x);
	if (xd > 0.5 || xd < -0.5) {
		using W = fixpnt<nbits + 2u, rbits, arithmetic, bt>;   // holds 1 and 1 - |x| exactly
		const bool negative = x.isneg();
		W ax;
		ax = x;
		if (negative) ax = -ax;
		const W r = W(1) - ax;
		if (r.isneg()) { errno = EDOM; return Fixpnt(0); }
		if (r.iszero()) { errno = ERANGE; return Fixpnt(negative ? SpecificValue::maxneg : SpecificValue::maxpos); }
		// log(r) in double, one rounding at the end; below 2^-1022 from the exact split of r
		const double lr = detail::fixpnt_below_double(r) ? double(log(r)) : std::log(double(r));
		const double a = 0.5 * (std::log(2.0 - double(r)) - lr);
		return Fixpnt(negative ? -a : a);
	}
	return Fixpnt(std::atanh(xd));
}

// inverse hyperbolic cosine
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> acosh(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	// x < 1 is a domain error, errno = EDOM and 0, decided on x: Apple's libm does not set errno, and a
	// fixpnt below 2^-1022 is 0 in double (CodeRabbit on #2369)
	if (x.isneg() || detail::fixpnt_scale(x) < 0) {
		errno = EDOM;
		return Fixpnt(0);
	}
	// past 2^1024 acosh(x) = log(2x)
	if (detail::fixpnt_beyond_double(x)) {
		int s = 0;
		const double m = detail::fixpnt_split(x, s);
		return Fixpnt((static_cast<double>(s) + 1.0) * 0.69314718055994531 + std::log(m));   // log(2x)
	}
	return Fixpnt(std::acosh(double(x)));
}

// inverse hyperbolic sine
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> asinh(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if (detail::fixpnt_below_double(x)) return x;
	if (detail::fixpnt_beyond_double(x)) {
		int s = 0;
		const double m = detail::fixpnt_split(x, s);
		const double am = (m < 0.0 ? -m : m);
		const double r = (static_cast<double>(s) + 1.0) * 0.69314718055994531 + std::log(am);   // log(2|x|)
		return Fixpnt(m < 0.0 ? -r : r);
	}
	return Fixpnt(std::asinh(double(x)));
}


}} // namespace sw::universal
