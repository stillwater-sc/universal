#pragma once
// error_and_gamma.hpp: error and gamma functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// erf, erfc, tgamma and lgamma still go through double. The argument is rounded to a double first,
// 53 bits: hfp64's 56 and hfp128's 112 fraction bits are cut to 53, and the result then has at
// most double's 53 bits, truncated once more to the hfloat. They are not hex-native yet, as exp,
// log, sqrt, pow, the hyperbolic functions and the rounding functions are (#2167, #2175); #2176
// tracks them.

namespace sw { namespace universal {

// Compute the error function erf(x) = 2 over sqrt(PI) times Integral from 0 to x of e ^ (-t)^2 dt
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> erf(hfloat<ndigits, es, bt> x) {
	return hfloat<ndigits, es, bt>(std::erf(double(x)));
}

// Compute the complementary error function: 1 - erf(x)
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> erfc(hfloat<ndigits, es, bt> x) {
	return hfloat<ndigits, es, bt>(std::erfc(double(x)));
}

// Compute the gamma function
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> tgamma(hfloat<ndigits, es, bt> x) {
	return hfloat<ndigits, es, bt>(std::tgamma(double(x)));
}

// Compute the natural logarithm of the gamma function
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> lgamma(hfloat<ndigits, es, bt> x) {
	return hfloat<ndigits, es, bt>(std::lgamma(double(x)));
}

}} // namespace sw::universal
