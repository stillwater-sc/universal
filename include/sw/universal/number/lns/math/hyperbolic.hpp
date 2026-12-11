#pragma once
// hyperbolic.hpp: hyperbolic functions for logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// libm when the layout fits a double, efloat past it (lns_math::unary, #2150)
#include <cmath>
#include <universal/number/lns/math/evaluate.hpp>

namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> sinh(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::sinh(v); }, [](const lns_math::E& v) { return sinh(v); });
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> cosh(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::cosh(v); }, [](const lns_math::E& v) { return cosh(v); });
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> tanh(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::tanh(v); }, [](const lns_math::E& v) { return tanh(v); });
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> atanh(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::atanh(v); }, [](const lns_math::E& v) { return atanh(v); }, false, true);
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> acosh(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::acosh(v); }, [](const lns_math::E& v) { return acosh(v); }, false, true);
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> asinh(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::asinh(v); }, [](const lns_math::E& v) { return asinh(v); });
}

}} // namespace sw::universal
