#pragma once
// hyperbolic.hpp: hyperbolic functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The hyperbolic functions still go through double. The argument is rounded to a double first,
// about 16 significant digits within double's range: a decimal128 argument or result past 1e308 is
// inf or 0, and arguments that differ past the 16th digit are the same argument (decimal128 1e30
// and 1e30 + 1 are both 1e30). The result then has at most double's 16 digits, and can have far
// fewer. They are not decimal-native yet, as exp, log, sqrt and the rounding functions are
// (#2166).

namespace sw { namespace universal {

// hyperbolic sine of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> sinh(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::sinh(double(x)));
}

// hyperbolic cosine of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> cosh(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::cosh(double(x)));
}

// hyperbolic tangent of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> tanh(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::tanh(double(x)));
}

// inverse hyperbolic sine of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> asinh(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::asinh(double(x)));
}

// inverse hyperbolic cosine of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> acosh(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::acosh(double(x)));
}

// inverse hyperbolic tangent of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> atanh(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat<ndigits, es, Encoding, bt>(std::atanh(double(x)));
}

}} // namespace sw::universal
