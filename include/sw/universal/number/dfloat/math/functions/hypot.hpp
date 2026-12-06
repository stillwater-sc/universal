#pragma once
// hypot.hpp: hypotenuse function for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// hypot still goes through double. The argument is rounded to a double first, about 16 significant
// digits within double's range: a decimal128 argument or result past 1e308 is inf or 0, and
// arguments that differ past the 16th digit are the same argument (decimal128 1e30 and 1e30 + 1
// are both 1e30). The result then has at most double's 16 digits, and can have far fewer. It is
// not decimal-native yet, as exp, log, sqrt and the rounding functions are (#2166).

namespace sw { namespace universal {

// hypotenuse function: sqrt(x*x + y*y) without undue overflow or underflow
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> hypot(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> y) {
	return dfloat<ndigits, es, Encoding, bt>(std::hypot(double(x), double(y)));
}

}} // namespace sw::universal
