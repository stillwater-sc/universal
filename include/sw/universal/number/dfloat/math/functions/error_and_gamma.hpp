#pragma once
// error_and_gamma.hpp: error and gamma functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// erf, erfc, tgamma and lgamma still go through double: about 16 significant digits, and double's range, so a
// decimal128 argument or result past 1e308 is inf or 0.  They are not decimal-native yet, as
// exp, log, sqrt and the rounding functions are (#2166).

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
