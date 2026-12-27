#pragma once
// pow.hpp: pow functions for logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cmath>         // std::pow, std::exp2, std::fma
#include <cstdint>
#include <universal/number/lns/math/evaluate.hpp>
namespace sw { namespace universal {

namespace lns_math {

	// pow(x, y) of a layout that fits a double, in the log domain (#2310). It was libm's
	// pow(double(x), double(y)), converted: double(x) is off by up to 2^-53 relative, an lns value
	// being irrational, and the result's exponent y log2|x| carries that error times |y|, 914 ULPs at
	// lns<40,30>. Here the exponent is exact, log2|x| = k 2^-rbits, and the result's exponent field is
	// z = y k rounded to the nearest integer. y k is evaluated in double: exact when the product is (y
	// a power of 2, or a double y with few bits), and then a tie rounds to even. Otherwise a double y
	// is exact and z is within |z| 2^-53 (the product's rounding), and an lns y adds std::exp2 of its
	// exponent, within an ulp: |z| 1.5 2^-52. z is taken when the nearest integer is clear of a tie
	// by |z| 2^-51 for a double y and |z| 2^-50 for an lns y, 4 times those bounds and room for an
	// exp2 off by 3.5 ulps; the margin was |z| 2^-46, and sent a large z to efloat (#2325): 39% of
	// pow at lns<48,40>. Otherwise efloat decides, by evaluate's Ziv loop.
	//
	// x is finite, nonzero and not 1; negative is the result's sign, the caller having checked that a
	// negative x has an integer y. y is yd, exact when yExact. wide(W) is |x|^y at about W bits, and
	// zWide(W) is z = y k at about W bits, exact for a double y.
	template<typename Lns, typename Wide, typename ZWide>
	Lns powLogDomain(const Lns& x, double yd, bool yExact, bool negative, Wide&& wide, ZWide&& zWide) {
		constexpr int rbits = static_cast<int>(Lns::rbits);
		Lns r;
		int64_t k = 0;
		lns_rounding::exponentInt64(x, k);   // a layout that fits a double has an int64 exponent
		const double kd = static_cast<double>(k);   // |k| < 1022 2^40: exact
		const double z = yd * kd;
		const bool zExact = yExact && std::isfinite(z) && std::fma(yd, kd, -z) == 0.0;
		const double margin = zExact ? 0.0 : std::fabs(z) * (yExact ? 0x1p-51 : 0x1p-50) + 0x1p-60;
		// past double's range, where libm overflowed to inf (log2 >= 1024) or underflowed to 0 (log2
		// at most -1075: 2^-1075 is the tie between 0 and 2^-1074, to even), converted as before:
		// maxpos or maxneg, and zero, under every Behavior. A Wrapping layout would otherwise wrap them.
		// The test is on the exact z: a product within its error of a cutoff is decided in efloat.
		const double hiCut = std::ldexp(1024.0, rbits), loCut = std::ldexp(-1075.0, rbits);
		auto exactCompare = [&](double cut) {   // the sign of z - cut, z exact or irrational
			const E c(cut);
			for (unsigned W = 256u; ; W = 2u * W) {
				const E d = zWide(W) - c;
				if (d.iszero()) return 0;
				if (W >= lns_rounding::zivCap || abs(d) > ldexp(abs(c), 8 - static_cast<int>(W))) return d.sign() < 0 ? -1 : 1;
			}
		};
		if (!std::isfinite(z)) {
			if (z > 0.0) r.setinf(negative); else r.setzero();
			return r;
		}
		if (z - margin >= hiCut || (z + margin >= hiCut && exactCompare(hiCut) >= 0)) { r.setinf(negative); return r; }
		if (z + margin <= loCut || (z - margin <= loCut && exactCompare(loCut) <= 0)) { r.setzero(); return r; }
		// |z| <= 1075 2^40 < 2^51 from here: every double near it is exact in an int64
		if (zExact) {   // round to nearest, ties to even
			double n = std::floor(z);
			const double d = z - n;
			if (d > 0.5 || (d == 0.5 && std::fmod(n, 2.0) != 0.0)) n += 1.0;
			lns_rounding::encodeInt(static_cast<int64_t>(n), negative, r);
			return r;
		}
		const double n = std::floor(z + 0.5);
		if (std::fabs(z - n) < 0.5 - margin) {
			lns_rounding::encodeInt(static_cast<int64_t>(n), negative, r);
			return r;
		}
		if constexpr (Lns::behavior == Behavior::Saturating) {
			// clearly past the range: the range rule gives maxpos or zero whatever the integer
			constexpr unsigned ebits = Lns::nbits - 1u;
			const double kmax = std::ldexp(1.0, static_cast<int>(ebits) - 1) - 1.0;
			const double kmin = -std::ldexp(1.0, static_cast<int>(ebits) - 1);
			if (z - margin > kmax + 1.0 || z + margin < kmin - 1.0) {
				lns_rounding::encodeInt(static_cast<int64_t>(n), negative, r);
				return r;
			}
		}
		r = evaluate<Lns>(wide);
		return negative ? -r : r;
	}

}  // namespace lns_math

// pow(x, y): in the log domain when the layout fits a double (#2310), efloat past it (#2150)
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> pow(lns<nbits, rbits, bt, xtra...> x, lns<nbits, rbits, bt, xtra...> y) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	if (y.iszero() || x == Lns(1)) return Lns(1);   // pow(x, 0) and pow(1, y) are 1, NaN included, as in libm
	if constexpr (lns_math::fits_double<Lns>()) {
		if (x.isnan()) return x;
		if (y.isnan()) return y;
		if (x.iszero()) return Lns(std::pow(0.0, double(y)));   // 0 or a pole, as in libm
		// |y| = 2^(j 2^-rbits) is an integer when j is a nonnegative multiple of 2^rbits, and odd
		// when j is 0; otherwise it is irrational, and a negative x has no real power
		int64_t j = 0;
		lns_rounding::exponentInt64(y, j);
		constexpr int64_t unit = int64_t(1) << rbits;
		const bool powerOfTwo = (j % unit == 0);
		if (x.sign() && !(powerOfTwo && j >= 0)) { Lns r; r.setnan(); return r; }
		const bool negative = x.sign() && j == 0;
		double yd = powerOfTwo ? std::ldexp(1.0, static_cast<int>(j / unit)) : std::exp2(static_cast<double>(j) / static_cast<double>(unit));
		if (y.sign()) yd = -yd;
		const Lns ax = abs(x);
		const lns_math::E ke(static_cast<long long>(lns_rounding::exponentOf64(ax)));
		return lns_math::powLogDomain(x, yd, powerOfTwo, negative,
			[&](unsigned W) { return pow(lns_math::valueOf(ax, W), lns_math::valueOf(y, W)); },
			[&](unsigned W) { return lns_math::valueOf(y, W) * ke; });
	}
	else {
		return lns_math::binary(x, y, [](double a, double b) { return std::pow(a, b); },
			[](const lns_math::E& a, const lns_math::E& b) { return pow(a, b); });
	}
}
// (the lns overload above: y = lns(3) is not the integer 3, so a negative x gives NaN: use pow(x, int)
// for an integer power. Only an lns y that is a power of 2 at least 1 is an integer.)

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
	if (y == 0.0 || x == Lns(1)) return Lns(1);   // pow(x, 0) and pow(1, y) are 1, NaN included, as in libm
	if (x.isnan()) return x;
	if constexpr (lns_math::fits_double<Lns>()) {
		if (y != y) { Lns r; r.setnan(); return r; }
		if (x.iszero() || !std::isfinite(y)) return Lns(std::pow(double(x), y));   // the limits, as in libm
		const bool integer = (std::trunc(y) == y);
		if (x.sign() && !integer) { Lns r; r.setnan(); return r; }
		const bool negative = x.sign() && std::fmod(y, 2.0) != 0.0;
		const Lns ax = abs(x);
		const lns_math::E e(y);
		// z = y k exactly: 53 and 51 bits in a 128-bit product. Both operands carry that precision, or
		// the product would round at the thread's default, set_default_precision(32) included.
		lns_math::E ye(y), ke(static_cast<long long>(lns_rounding::exponentOf64(ax)));
		ye.set_precision(128);
		ke.set_precision(128);
		const lns_math::E ze = ye * ke;
		return lns_math::powLogDomain(x, y, true, negative,
			[&](unsigned W) { return pow(lns_math::valueOf(ax, W), e); },
			[&](unsigned) { return ze; });
	}
	else {
		const lns_math::E e(y);   // y exactly: an lns(y) would round it (lns(3) is not 3)
		return lns_math::evaluate<Lns>([&](unsigned W) { return pow(lns_math::valueOf(x, W), e); });
	}
}

}} // namespace sw::universal
