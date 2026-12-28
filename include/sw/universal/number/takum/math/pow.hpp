// pow.hpp: power functions for takums
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#pragma once
#include <algorithm>
#include <cmath>
#include <universal/number/takum/math/wide_range.hpp>
#include <universal/number/takum/math/saturate.hpp>
#include <cstdint>
#include <universal/number/takum/math/takum_log_domain.hpp>
#include <universal/number/takum/math/efloat_engine.hpp>
#include <universal/number/takum/math/takum_log_engine.hpp>

namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> pow(const takum<nbits, rbits, bt>& x, const takum<nbits, rbits, bt>& y) {
	if (x.isnar()) return x;   // NaR propagates, as takum_log does: pow(NaR, 0) was 1 (#2324)
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, y)) return *far;
	}
	// a zero base gives a genuine 0 or a genuine pole (0^-y), never a range limit
	if (x.iszero()) return takum<nbits, rbits, bt>(std::pow(double(x), double(y)));
	if (y.isnar()) return y;
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::pow(takum_wide_range::libm_argument(x), takum_wide_range::libm_argument(y)); },
		[&](unsigned W) { return pow(takum_math::argument(x, W), takum_math::argument(y, W)); }, takum_math::Saturation::both);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> pow(const takum<nbits, rbits, bt>& x, int y) {
	if (x.isnar()) return x;   // NaR propagates, as takum_log does: pow(NaR, 0) was 1 (#2324)
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, double(y))) return *far;
	}
	if (x.iszero()) return takum<nbits, rbits, bt>(std::pow(double(x), double(y)));
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::pow(takum_wide_range::libm_argument(x), double(y)); },
		[&](unsigned W) { return pow(takum_math::argument(x, W), y); }, takum_math::Saturation::both);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> pow(const takum<nbits, rbits, bt>& x, double y) {
	if (x.isnar()) return x;   // NaR propagates, as takum_log does: pow(NaR, 0) was 1 (#2324)
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, y)) return *far;
	}
	if (x.iszero()) return takum<nbits, rbits, bt>(std::pow(double(x), y));
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::pow(takum_wide_range::libm_argument(x), y); },
		[&](unsigned W) { takum_math::efloat_t e(y); e.set_precision(W); return pow(takum_math::argument(x, W), e); }, takum_math::Saturation::both);
}

// ---------------------------------------------------------------------------
// takum_log
// ---------------------------------------------------------------------------

// An integer power scales the logarithmic value: |x^n| == sqrt(e)^(n*l).  The
// scaling is exact whenever the products fit, so this rounds once rather than
// three times, and unlike std::pow it never routes the intermediate through a
// double.  Falls back to the real-valued path when n*l would overflow int64.
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> pow(const takum_log<nbits, rbits, bt>& x, int n) {
	using TL = takum_log<nbits, rbits, bt>;
	TL result;
	if (x.isnar()) { result.setnar(); return result; }
	if (n == 0) return TL(1.0);                       // x^0 == 1, including 0^0 by convention
	if (x.iszero()) {
		if (n > 0) return x;                          // 0^n == 0
		result.setnar(); return result;               // 0^-n has no value
	}
	// A negative base is real only for an integer exponent, and the sign of the
	// result is the parity of that exponent.
	const bool negative = x.sign() && ((n & 1) != 0);

	auto l = to_log_value(x);
	// l scaled by n, exactly: n*(c + N/2^q) == n*c + n*N/2^q, then renormalize the
	// fraction back into [0,1) by folding its integer part into the characteristic.
	// N < 2^q and |n| < 2^31, so n*N fits 128 bits and its integer part n*N / 2^q is
	// below 2^31; only n*c can leave int64_t, and then the result is far past the
	// range and saturates.  This used to fall back to a double for |n| > ~32 at 64
	// bits, one ulp off (#2335).
	const int64_t  a  = (n < 0) ? -static_cast<int64_t>(n) : static_cast<int64_t>(n);
	const uint64_t ua = static_cast<uint64_t>(a);
	const takum_wide::u128 prod = takum_wide::mul64(l.N, ua);
	uint64_t carry = 0, Nn = 0;
	if (l.q == 0) { carry = prod.lo; Nn = 0; }                     // N == 0
	else {
		carry = (l.q >= 64) ? prod.hi : ((prod.hi << (64u - l.q)) | (prod.lo >> l.q));
		Nn = prod.lo & ((l.q >= 64) ? ~0ull : ((1ull << l.q) - 1ull));
	}
	const int64_t cmag = (l.c < 0) ? -l.c : l.c;
	if (cmag != 0 && a > (INT64_MAX / 4) / cmag) {
		// |n c| > 2^61: past every characteristic range (rbits 5 reaches 2^32). The sign of n l
		// decides overflow or underflow; c and l share a sign unless c == -1, which cmag rules out
		const bool grows = (l.c > 0) == (n > 0);
		TL r;
		if (grows) { if (negative) r.maxneg(); else r.maxpos(); }
		else       { if (negative) r.minneg(); else r.minpos(); }
		return r;
	}
	const int64_t cn = l.c * a + static_cast<int64_t>(carry);
	takum_log_value scaled{ cn, Nn, l.q };
	if (n < 0) scaled = negate(scaled);
	return from_log_value<TL>(scaled, negative);
}

// General real exponent: |x|^y = sqrt(e)^(y l), so the result's log value is y l, with the
// exponent's value the one transcendental (#2286). A negative base has a real power only for an
// integer exponent, and a takum_log value e^(l/2) is an integer only at +-1 (l == 0).
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> pow(const takum_log<nbits, rbits, bt>& x,
                                       const takum_log<nbits, rbits, bt>& y) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, y)) return *far;
	}
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar() || y.isnar()) { result.setnar(); return result; }
	// a zero base gives a genuine 0 or a genuine pole (0^-y), never a range limit
	if (x.iszero()) return TL(std::pow(0.0, double(y)));
	if (y.iszero()) return TL(1.0);
	const takum_log_value ly = to_log_value(y);
	const bool y_is_unit = (ly.c == 0 && ly.N == 0);  // y == +-1
	if (x.sign()) {
		if (!y_is_unit) { result.setnar(); return result; }
		return y.sign() ? TL(1.0) / x : x;
	}
	if (y_is_unit) return y.sign() ? TL(1.0) / x : x;
	const takum_log_value lx = to_log_value(x);
	return lm::evaluate<TL>(false,
		[&] { const double yv = std::exp(0.5 * to_double(ly)); return (y.sign() ? -yv : yv) * to_double(lx); },
		[&](unsigned W) { lm::E yv = lm::magnitude(y, W); if (y.sign()) yv = -yv; return yv * lm::exact_l(lx, W); });
}

// A double exponent is dyadic, so y l is exact in efloat (#2286); a double y l tries first (#2324)
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> pow(const takum_log<nbits, rbits, bt>& x, double y) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, y)) return *far;
	}
	using TL = takum_log<nbits, rbits, bt>;
	namespace lm = takum_log_math;
	TL result;
	if (x.isnar() || std::isnan(y)) { result.setnar(); return result; }
	if (x.iszero()) return TL(std::pow(0.0, y));
	if (y == 0.0) return TL(1.0);
	if (std::isinf(y)) return saturate_from_double<TL>(std::pow(double(x), y), true);
	bool negative = false;
	if (x.sign()) {
		if (std::trunc(y) != y) { result.setnar(); return result; }   // no real value
		negative = std::fmod(std::fabs(y), 2.0) == 1.0;              // an odd integer power
	}
	// L = y l, exact in efloat: y (53 bits) times l (at most 33 + 63 bits) fits 160 bits. Where l is
	// exact in a double, y l in double is within half an ulp of it, far inside evaluate()'s margin,
	// and decides all but the L next to a rounding boundary: efloat ran on every call, at 3.5 times
	// the cost of exp at takum_log<16> (#2324). Wider, the exact L is rounded once, without a Ziv
	// loop, whose margin would be sized to its W and not to the exact L.
	const takum_log_value lx = to_log_value(x);
	auto exact_L = [&](unsigned W) {
		const unsigned P = std::max(W, 160u);
		lm::E L(y); L.set_precision(P);
		return L * lm::exact_l(lx, P);
	};
	// When the double test cannot decide, the exact L is encoded directly. Handing it to evaluate()'s
	// Ziv loop instead cost 1.8-3.3x for a dyadic y (0.5, 1.5, 3): there y l often lies exactly on a
	// rounding boundary, so no margin ever cleared it and all four attempts ran (#2335).
	if constexpr (lm::double_fast_path<TL>) {
		const double L = y * to_double(lx);
		if (std::isinf(L)) return lm::encode<TL>(L, negative);            // past every range: saturates
		const double margin = std::ldexp(std::max(1.0, std::fabs(L)), -44);
		const TL lo = lm::encode<TL>(L - margin, negative), hi = lm::encode<TL>(L + margin, negative);
		if (lo == hi && !lo.isnar()) return lo;
	}
	const takum_math::efloat_environment_guard environment;
	return lm::encode<TL>(exact_L(160u), negative);
}

// Exact integer power via repeated squaring; no double round-trip.
#ifndef UNIVERSAL_MATH_INTEGER_POWER_DEFINED
#define UNIVERSAL_MATH_INTEGER_POWER_DEFINED
template<typename Scalar>
Scalar integer_power(Scalar base, int exponent) {
	if (exponent < 0) {
		base = Scalar(1) / base;
		exponent = -exponent;
	}
	if (exponent == 0) return Scalar(1);
	Scalar power = Scalar(1);
	while (exponent > 1) {
		if (exponent & 0x1) {
			power = base * power;
			base *= base;
			exponent = (exponent - 1) / 2;
		}
		else {
			base *= base;
			exponent /= 2;
		}
	}
	return base * power;
}
#endif // UNIVERSAL_MATH_INTEGER_POWER_DEFINED

}} // namespace sw::universal
