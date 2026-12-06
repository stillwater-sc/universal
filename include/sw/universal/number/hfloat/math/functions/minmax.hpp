#pragma once
// minmax.hpp: min/max functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// min and max compare the hfloats themselves (#2167): they used to convert both arguments through
// double and back, which cut hfp64's and hfp128's fractions to 53 bits.

namespace sw { namespace universal {

template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt>
min(hfloat<ndigits, es, bt> x, hfloat<ndigits, es, bt> y) {
	return (y < x) ? y : x;
}

template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt>
max(hfloat<ndigits, es, bt> x, hfloat<ndigits, es, bt> y) {
	return (x < y) ? y : x;
}

}} // namespace sw::universal
