#pragma once
// minmax.hpp: min/max functions for logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// min and max compare the encodings, as fmin/fmax do: a NaN operand gives the other operand. They
// went through double, which flushed minpos to 0 and turned maxpos into inf on lns<32,8>, and
// treated a NaN differently in the first and the second position (#2150).
namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...>
min(lns<nbits, rbits, bt, xtra...> x, lns<nbits, rbits, bt, xtra...> y) {
	if (x.isnan()) return y;
	if (y.isnan()) return x;
	return (y < x) ? y : x;
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...>
max(lns<nbits, rbits, bt, xtra...> x, lns<nbits, rbits, bt, xtra...> y) {
	if (x.isnan()) return y;
	if (y.isnan()) return x;
	return (x < y) ? y : x;
}

}} // namespace sw::universal
