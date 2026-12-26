#pragma once
// hypot.hpp: the hypotenuse function for posits
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Correctly rounded at every nbits (#1855): computed by efloat's correctly rounded math library and
// rounded once into the posit by posit_limbs::evaluate, which applies Ziv's test on the posit side.
// No native floating-point type is involved, so the posit's whole precision and range hold.
#include <utility>   // std::swap
#include <universal/number/posit/math/evaluate.hpp>

namespace sw { namespace universal {

	// sqrt(x^2 + y^2), without overflow or underflow in between: hypot(x, y), hypot(y, x) and
	// hypot(x, -y) are the same, and hypot(x, 0) is |x|. NaR in, NaR out.
	template<unsigned nbits, unsigned es, typename bt>
	posit<nbits, es, bt> hypot(posit<nbits, es, bt> x, posit<nbits, es, bt> y) {
		using Posit = posit<nbits, es, bt>;
		if (x.isnar() || y.isnar()) return Posit(SpecificValue::nar);
		return posit_limbs::evaluate<Posit>([&](unsigned W) { return hypot(posit_limbs::argument(x, W), posit_limbs::argument(y, W)); });
	}

	// sqrt(x^2 + y^2 + z^2)
	template<unsigned nbits, unsigned es, typename bt>
	posit<nbits, es, bt> hypot(posit<nbits, es, bt> x, posit<nbits, es, bt> y, posit<nbits, es, bt> z) {
		using Posit = posit<nbits, es, bt>;
		if (x.isnar() || y.isnar() || z.isnar()) return Posit(SpecificValue::nar);
		// The squares are exact, and so is their sum, or, when a square lies wholly below the last of
		// 4W + 8 bits of the larger, the larger plus a proxy of the smaller (efloat's exact_sum): the
		// proxy keeps which side of the larger the sum lies on, so a sum on a posit tie point with a
		// tiny third square above it still rounds up. The 2W-bit sum dropped that square and rounded
		// the tie to even: posit<64,3> hypot(a, b, minpos) with a = (m^2 - n^2) 2^-59, b = 2mn 2^-59,
		// m = 536883257, n = 536883256, whose hypot(a, b) = (m^2 + n^2) 2^-59 is a tie, came out even,
		// below the exact value (#2323). The root is taken at 2W bits or at the sum's precision, if
		// wider, and is not rounded to W (see below): within an ulp at 2W of the exact value, inside
		// the +-1 ulp that evaluate() tests.
		// hypot(hypot(x, y), z) would round twice and could not form an exact result on a tie point.
		return posit_limbs::evaluate<Posit>([&](unsigned W) {
			auto a = efloat_detail::exact_product(posit_limbs::to_efloat(x), posit_limbs::to_efloat(x));
			auto b = efloat_detail::exact_product(posit_limbs::to_efloat(y), posit_limbs::to_efloat(y));
			auto c = efloat_detail::exact_product(posit_limbs::to_efloat(z), posit_limbs::to_efloat(z));
			// smallest first, so the proxy, if any, stands for the smallest square
			auto smaller = [](const auto& u, const auto& v) { return u.iszero() || (!v.iszero() && u.scale() < v.scale()); };
			if (smaller(b, a)) std::swap(a, b);
			if (smaller(c, b)) std::swap(b, c);
			if (smaller(b, a)) std::swap(a, b);
			const unsigned pad = 4u * W + 8u;
			const auto sum = efloat_detail::exact_sum(efloat_detail::exact_sum(a, b, pad), c, pad);
			// not rounded to W: a proxied sum, 4W + 12 bits wide, just above a tie has a root just above
			// it, by about 2^-(4W) relative, which a rounding to W bits turns into the tie itself
			return sqrt(efloat_detail::widened(sum, 2u * W));   // widening appends zeros: exact
		});
	}

	// the float and long double variants of the C library: one hypot for posits
	template<unsigned nbits, unsigned es, typename bt>
	posit<nbits, es, bt> hypotf(posit<nbits, es, bt> x, posit<nbits, es, bt> y) { return hypot(x, y); }

	template<unsigned nbits, unsigned es, typename bt>
	posit<nbits, es, bt> hypotl(posit<nbits, es, bt> x, posit<nbits, es, bt> y) { return hypot(x, y); }

}} // namespace sw::universal
