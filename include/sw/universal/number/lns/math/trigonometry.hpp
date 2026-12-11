#pragma once
// trigonometric.hpp: trigonometric functions for logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// libm when the layout fits a double, efloat past it (lns_math::unary, #2150); sin, cos, tan and their
// reciprocals are periodic: an argument too large to reduce at the 2048-bit cap gives NaN
#include <cmath>         // the trigonometric functions
#include <universal/number/lns/math/evaluate.hpp>

namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> sin(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::sin(v); }, [](const lns_math::E& v) { return sin(v); }, true);
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> cos(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::cos(v); }, [](const lns_math::E& v) { return cos(v); }, true);
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> tan(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::tan(v); }, [](const lns_math::E& v) { return tan(v); }, true);
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> atan(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::atan(v); }, [](const lns_math::E& v) { return atan(v); });
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> atan2(lns<nbits, rbits, bt, xtra...> y, lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::binary(y, x, [](double a, double b) { return std::atan2(a, b); },
		[](const lns_math::E& a, const lns_math::E& b) { return atan2(a, b); });
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> acos(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::acos(v); }, [](const lns_math::E& v) { return acos(v); }, false, true);
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> asin(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::asin(v); }, [](const lns_math::E& v) { return asin(v); }, false, true);
}

// cot = 1 / tan, sec = 1 / cos, csc = 1 / sin
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> cot(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return 1.0 / std::tan(v); }, [](const lns_math::E& v) { return lns_math::E(1.0) / tan(v); }, true);
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> sec(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return 1.0 / std::cos(v); }, [](const lns_math::E& v) { return lns_math::E(1.0) / cos(v); }, true);
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> csc(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return 1.0 / std::sin(v); }, [](const lns_math::E& v) { return lns_math::E(1.0) / sin(v); }, true);
}

}} // namespace sw::universal
