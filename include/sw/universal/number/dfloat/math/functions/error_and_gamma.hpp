#pragma once
// error_and_gamma.hpp: error and gamma functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// erf, erfc, tgamma and lgamma still go through double. The argument is rounded to a double first,
// about 16 significant digits within double's range: a decimal128 argument or result past 1e308 is
// inf or 0, and arguments that differ past the 16th digit are the same argument (decimal128 1e30
// and 1e30 + 1 are both 1e30). The result then has at most double's 16 digits, and can have far
// fewer. They are not decimal-native yet, as exp, log, pow, sqrt and the rounding functions are
// (#2166, #2172); #2173 tracks them.

namespace sw { namespace universal {

// error function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> erf(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::erf(double(x)));
}

// complementary error function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> erfc(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::erfc(double(x)));
}

// true gamma function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> tgamma(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::tgamma(double(x)));
}

// log of the gamma function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> lgamma(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::lgamma(double(x)));
}

}} // namespace sw::universal
