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
// (as cordic::atanh); beyond +-1 a domain error, errno = EDOM and 0
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> atanh(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if (detail::fixpnt_below_double(x)) return x;
	const double d = std::atanh(double(x));
	if (d != d) {
		errno = EDOM;
		return Fixpnt(0);
	}
	return detail::fixpnt_pole_or<nbits, rbits, arithmetic, bt>(d);
}

// inverse hyperbolic cosine
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> acosh(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if (!x.isneg() && detail::fixpnt_beyond_double(x)) {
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
