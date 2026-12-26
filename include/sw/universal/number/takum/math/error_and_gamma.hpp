// error_and_gamma.hpp: error and gamma functions for takums
//
// takum: libm where a double holds the argument, checked against libm's error, and efloat past it
// (takum_math::evaluate, #2294). erfc saturates at minpos where its value passes the range.
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#pragma once
#include <cmath>
#include <universal/number/takum/math/wide_range.hpp>
#include <universal/number/takum/math/saturate.hpp>
#include <universal/number/takum/math/efloat_engine.hpp>
#include <universal/number/takum/math/takum_log_engine.hpp>

namespace sw { namespace universal {

// Error function: erf(x) = (2/sqrt(pi)) * integral_0^x e^(-t^2) dt
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> erf(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::erf(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::erf(takum_wide_range::libm_argument(x)); },
		[&](unsigned W) { return erf(takum_math::argument(x, W)); });
}

// Complementary error function: erfc(x) = 1 - erf(x)
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> erfc(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::erfc(x)) return *far;
	}
	// glibc documents erfc to 5 ulps on x86_64: twice that, as kLibmUlps is for the other functions
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::erfc(takum_wide_range::libm_argument(x)); },
		[&](unsigned W) { return erfc(takum_math::argument(x, W)); }, takum_math::Saturation::both, 10);
}

// ---------------------------------------------------------------------------
// takum_log: applied to the argument's value and rounded in the log domain
// (takum_log_math::evaluate_real, #2294)
// ---------------------------------------------------------------------------
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> erf(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::erf(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::erf(v), 1.1283791670955126 * std::exp(-v * v)); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, erf(v), takum_log_math::two_over_sqrt_pi(v) * exp(-(v * v))); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> erfc(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::erfc(x)) return *far;
	}
	// erfc(v) < e^(-v^2): past the smallest L it saturates at minpos without evaluating it
	if (!x.isnar() && !x.iszero() && !x.sign()) {
		const double lg = 0.5 * takum_log_math::l_double(x);                    // ln v
		const double minL = static_cast<double>(takum_log<nbits, rbits, bt>::Codec::min_characteristic()) - 2.0;
		if (lg > 0.0 && -2.0 * std::exp(2.0 * lg) < minL) { takum_log<nbits, rbits, bt> r; r.minpos(); return r; }
	}
	// glibc documents erfc to 5 ulps on x86_64: twice that
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::erfc(v), -1.1283791670955126 * std::exp(-v * v)); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, erfc(v), -(takum_log_math::two_over_sqrt_pi(v) * exp(-(v * v)))); }, false, 10);
}

}} // namespace sw::universal
