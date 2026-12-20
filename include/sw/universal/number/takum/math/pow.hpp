// pow.hpp: power functions for takums
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#pragma once
#include <cmath>
#include <universal/number/takum/math/wide_range.hpp>
#include <universal/number/takum/math/saturate.hpp>
#include <cstdint>
#include <universal/number/takum/math/takum_log_domain.hpp>
#include <universal/number/takum/math/efloat_engine.hpp>

namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> pow(const takum<nbits, rbits, bt>& x, const takum<nbits, rbits, bt>& y) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, y)) return *far;
	}
	// a zero base gives a genuine 0 or a genuine pole (0^-y), never a range limit
	if (x.iszero()) return takum<nbits, rbits, bt>(std::pow(double(x), double(y)));
	if (y.isnar()) return y;
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::pow(double(x), double(y)); },
		[&](unsigned W) { return pow(takum_math::argument(x, W), takum_math::argument(y, W)); }, takum_math::Saturation::both);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> pow(const takum<nbits, rbits, bt>& x, int y) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, double(y))) return *far;
	}
	if (x.iszero()) return takum<nbits, rbits, bt>(std::pow(double(x), double(y)));
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::pow(double(x), double(y)); },
		[&](unsigned W) { return pow(takum_math::argument(x, W), y); }, takum_math::Saturation::both);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> pow(const takum<nbits, rbits, bt>& x, double y) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, y)) return *far;
	}
	if (x.iszero()) return takum<nbits, rbits, bt>(std::pow(double(x), y));
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::pow(double(x), y); },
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
	const int64_t  a  = (n < 0) ? -static_cast<int64_t>(n) : static_cast<int64_t>(n);
	const uint64_t ua = static_cast<uint64_t>(a);
	// guard the two products before forming them
	const uint64_t den = (l.q > 0) ? (1ull << l.q) : 1ull;
	if (ua != 0 && (l.N > (~0ull) / ua)) {
		if constexpr (!TL::range_fits_double) {   // #1626
			if (auto far = takum_wide_range::pow(x, double(n))) return *far;
		}
		return saturate_from_double<TL>(std::pow(double(x), double(n)), true);    // fraction product would wrap
	}
	const int64_t  cmag = (l.c < 0) ? -l.c : l.c;
	if (cmag != 0 && a > (INT64_MAX - 1) / cmag) {
		if constexpr (!TL::range_fits_double) {   // #1626
			if (auto far = takum_wide_range::pow(x, double(n))) return *far;
		}
		return saturate_from_double<TL>(std::pow(double(x), double(n)), true);    // characteristic product would wrap
	}
	uint64_t Nn   = l.N * ua;
	int64_t  cn   = l.c * a;
	if (l.q > 0) { cn += static_cast<int64_t>(Nn / den); Nn = Nn % den; }
	takum_log_value scaled{ cn, Nn, l.q };
	if (n < 0) scaled = negate(scaled);
	return from_log_value<TL>(scaled, negative);
}

// General real exponent: no shortcut exists, so this is the double round trip.
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> pow(const takum_log<nbits, rbits, bt>& x,
                                       const takum_log<nbits, rbits, bt>& y) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, y)) return *far;
	}
	// a zero base gives a genuine 0 or a genuine pole (0^-y), never a range limit
	if (x.iszero()) return takum_log<nbits, rbits, bt>(std::pow(double(x), double(y)));
	return saturate_from_double<takum_log<nbits, rbits, bt>>(std::pow(double(x), double(y)), true);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> pow(const takum_log<nbits, rbits, bt>& x, double y) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::pow(x, y)) return *far;
	}
	if (x.iszero()) return takum_log<nbits, rbits, bt>(std::pow(double(x), y));
	return saturate_from_double<takum_log<nbits, rbits, bt>>(std::pow(double(x), y), true);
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
