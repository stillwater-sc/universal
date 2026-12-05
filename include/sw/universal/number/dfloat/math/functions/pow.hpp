#pragma once
// pow.hpp: pow functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// pow still goes through double: about 16 significant digits, and double's range, so a
// decimal128 argument or result past 1e308 is inf or 0.  It is not decimal-native yet, as exp,
// log, sqrt and the rounding functions are (#2166).

namespace sw { namespace universal {

// power function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> pow(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> y) {
	return dfloat<ndigits, es, Encoding, bt>(std::pow(double(x), double(y)));
}

}} // namespace sw::universal
