#pragma once
// error_gamma.hpp: error and gamma functions for lns
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// libm when the layout fits a double, checked against its error, and efloat past it (lns_math::unary,
// #2294); they went through double at every width, and lns<64,48> erf was off by 4.3 ULPs
#include <cmath>
#include <universal/number/lns/math/evaluate.hpp>

namespace sw { namespace universal {

// Compute the error function erf(x) = 2 over sqrt(PI) times Integral from 0 to x of e ^ (-t)^2 dt
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> erf(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::erf(v); }, [](const lns_math::E& v) { return erf(v); });
}

// Compute the complementary error function: 1 - erf(x)
// glibc documents erfc to 5 ulps on x86_64: twice that
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> erfc(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::erfc(v); }, [](const lns_math::E& v) { return erfc(v); }, false, false, 10);
}

}} // namespace sw::universal
