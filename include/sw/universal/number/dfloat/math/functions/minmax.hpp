#pragma once
// minmax.hpp: min and max for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Compared in decimal (#2166): these used to compare double(x) and double(y), which could not
// tell apart decimal64 or decimal128 values that agree in their first 16 digits, and returned
// the rounded double.  As fmin and fmax, a NaN operand yields the other operand.

namespace sw { namespace universal {

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt>
min(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> y) {
	if (x.isnan()) return y;
	if (y.isnan()) return x;
	return (y < x) ? y : x;
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt>
max(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> y) {
	if (x.isnan()) return y;
	if (y.isnan()) return x;
	return (x < y) ? y : x;
}

}} // namespace sw::universal
