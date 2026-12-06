#pragma once
// trigonometry.hpp: trigonometric functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The trigonometric functions still go through double. The argument is rounded to a double first,
// about 16 significant digits within double's range: a decimal128 argument or result past 1e308 is
// inf or 0, and arguments that differ past the 16th digit are the same argument (decimal128 1e30
// and 1e30 + 1 give the same sin, though their true sines differ by 0.8). The result then has at
// most double's 16 digits, and can have far fewer. They are not decimal-native yet, as exp, log,
// pow, sqrt and the rounding functions are (#2166, #2172); #2173 tracks them.

namespace sw { namespace universal {

// value representing an angle expressed in radians
// One radian is equivalent to 180/PI degrees

// sine of an angle of x radians
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> sin(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::sin(double(x)));
}

// cosine of an angle of x radians
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> cos(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::cos(double(x)));
}

// tangent of an angle of x radians
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> tan(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::tan(double(x)));
}

// arc sine
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> asin(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::asin(double(x)));
}

// arc cosine
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> acos(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::acos(double(x)));
}

// arc tangent
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> atan(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::atan(double(x)));
}

// arc tangent with two parameters
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> atan2(dfloat<ndigits, es, Encoding, bt> y, dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::atan2(double(y), double(x)));
}

}} // namespace sw::universal
