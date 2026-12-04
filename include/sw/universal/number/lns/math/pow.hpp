#pragma once
// pow.hpp: pow functions for logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cmath>         // std::pow
#include <universal/number/lns/math/evaluate.hpp>
namespace sw { namespace universal {

// pow(x, y): libm when the layout fits a double, efloat past it (#2150)
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> pow(lns<nbits, rbits, bt, xtra...> x, lns<nbits, rbits, bt, xtra...> y) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	if (y.iszero() || x == Lns(1)) return Lns(1);   // pow(x, 0) and pow(1, y) are 1, NaN included, as in libm
	return lns_math::binary(x, y, [](double a, double b) { return std::pow(a, b); },
		[](const lns_math::E& a, const lns_math::E& b) { return pow(a, b); });
}
// (the lns overload above: y = lns(3) is not the integer 3, so a negative x gives NaN, as libm does for double(lns(3)): use
// pow(x, int) for an integer power)

// pow(x, n) is exact in the exponent: k n, then the Behavior's range rule (#2150). It went through
// double, which lost every value past double's range.
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> pow(lns<nbits, rbits, bt, xtra...> x, int n) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	if (n == 0) return Lns(1);                     // as std::pow, even for 0^0 and NaN^0
	if (x.isnan()) return x;
	if (x.iszero()) {
		Lns r;
		if (n > 0) r.setzero(); else r.setinf(false);   // 0^-n = inf, which lns maps to maxpos
		return r;
	}
	const bool negative = x.sign() && (n % 2 != 0);
	Lns r;
	int64_t k = 0;
	if (lns_rounding::exponentInt64(x, k) && k > -(int64_t(1) << 31) && k < (int64_t(1) << 31)) {
		lns_rounding::encodeInt(k * static_cast<int64_t>(n), negative, r);   // |k n| < 2^62
		return r;
	}
	lns_rounding::encode(lns_rounding::exponentOf(x) * lns_rounding::E(static_cast<long long>(n)), negative, r);
	return r;
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> pow(lns<nbits, rbits, bt, xtra...> x, double y) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	if constexpr (lns_math::fits_double<Lns>()) {
		return Lns(std::pow(double(x), y));
	}
	else {
		if (y == 0.0 || x == Lns(1)) return Lns(1);   // pow(x, 0) and pow(1, y) are 1, NaN included, as in libm
		if (x.isnan()) return x;
		const lns_math::E e(y);   // y exactly: an lns(y) would round it (lns(3) is not 3)
		return lns_math::evaluate<Lns>([&](unsigned W) { return pow(lns_math::valueOf(x, W), e); });
	}
}

}} // namespace sw::universal
