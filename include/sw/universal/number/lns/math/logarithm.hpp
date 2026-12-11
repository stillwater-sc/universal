#pragma once
// logarithm.hpp: logarithm functions for logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// log2|x| = k 2^-rbits is a dyadic, read from the exponent field and converted once, so log2 is
// correctly rounded at every width. log and log10 are constant multiples of it: the dyadic times the
// constant in double when the layout fits a double, efloat past it (#2150). log2(maxpos) on
// lns<32,8> was inf through double. std::log(double(x)) lost the relative accuracy near 1, where
// double(x) - 1 keeps few of x's bits: lns<48,40> log(2^(2^-40)) was 73 million units off (#2204).
// x = 0 gives -inf, which lns maps to maxneg; x < 0 gives NaN; x = 1 gives 0.
#include <cmath>
#include <universal/number/lns/math/evaluate.hpp>

namespace sw { namespace universal {

namespace lns_math {
	// the special cases of the logarithms: true when r holds the answer
	template<typename Lns>
	bool logSpecial(const Lns& x, Lns& r) {
		if (x.isnan() || (x.sign() && !x.iszero())) { r.setnan(); return true; }
		if (x.iszero()) { r.setinf(true); return true; }
		int64_t k = 0;
		if (lns_rounding::exponentInt64(x, k) && k == 0) { r.setzero(); return true; }   // log(1) = 0
		return false;
	}

	// c log2|x| in double, for a layout that fits a double: log2|x| = k 2^-rbits is exact there, and
	// the product rounds once, so the error is relative to the result also near 1
	template<typename Lns>
	Lns scaledLog2Double(const Lns& x, double c) {
		int64_t k = 0;
		lns_rounding::exponentInt64(x, k);
		return Lns(std::ldexp(static_cast<double>(k), -static_cast<int>(Lns::rbits)) * c);
	}
}

// Natural logarithm of x
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> log(lns<nbits, rbits, bt, xtra...> x) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	Lns r;
	if (lns_math::logSpecial(x, r)) return r;
	if constexpr (lns_math::fits_double<Lns>()) {
		return lns_math::scaledLog2Double(x, 0.69314718055994530942);   // ln 2
	}
	else {
		return lns_math::scaledLog2(x, [](unsigned W) { lns_math::E two(2.0); two.set_precision(W); return log(two); });
	}
}

// Binary logarithm of x: exact from the exponent, rounded once
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> log2(lns<nbits, rbits, bt, xtra...> x) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	Lns r;
	if (lns_math::logSpecial(x, r)) return r;
	int64_t k = 0;
	if (lns_rounding::exponentInt64(x, k) && k > -(int64_t(1) << 53) && k < (int64_t(1) << 53)) {
		lns_rounding::encodeDouble(std::ldexp(static_cast<double>(k), -static_cast<int>(rbits)), r);   // exact as a double
		return r;
	}
	lns_rounding::encodeValue(ldexp(lns_rounding::exponentOf(x), -static_cast<int>(rbits)), r);
	return r;
}

// Decimal logarithm of x
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> log10(lns<nbits, rbits, bt, xtra...> x) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	Lns r;
	if (lns_math::logSpecial(x, r)) return r;
	if constexpr (lns_math::fits_double<Lns>()) {
		return lns_math::scaledLog2Double(x, 0.30102999566398119521);   // log10(2)
	}
	else {
		return lns_math::scaledLog2(x, [](unsigned W) {
			lns_math::E two(2.0), ten(10.0);
			two.set_precision(W);
			ten.set_precision(W);
			return log(two) / log(ten);
		});
	}
}

// Natural logarithm of 1+x
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> log1p(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::unary(x, [](double v) { return std::log1p(v); }, [](const lns_math::E& v) { return log1p(v); });
}

}} // namespace sw::universal
