// hyperbolic.hpp: hyperbolic functions for takums
//
// takum: libm where a double holds the argument, checked against libm's error, and efloat past it
// (takum_math::evaluate, #2294). Overflow saturates at +-maxpos, as before.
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

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> sinh(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::sinh(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::sinh(takum_wide_range::libm_argument(x)); },
		[&](unsigned W) { return sinh(takum_math::argument(x, W)); }, takum_math::Saturation::overflow);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> cosh(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::cosh(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::cosh(takum_wide_range::libm_argument(x)); },
		[&](unsigned W) { return cosh(takum_math::argument(x, W)); }, takum_math::Saturation::overflow);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> tanh(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::tanh(takum_wide_range::libm_argument(x)); },
		[&](unsigned W) { return tanh(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> asinh(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::asinh(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::asinh(takum_wide_range::libm_argument(x)); },
		[&](unsigned W) { return asinh(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> acosh(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::acosh(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::acosh(takum_wide_range::libm_argument(x)); },
		[&](unsigned W) { return acosh(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> atanh(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::atanh(takum_wide_range::libm_argument(x)); },
		[&](unsigned W) { return atanh(takum_math::argument(x, W)); });
}

// ---------------------------------------------------------------------------
// takum_log: hyperbolic functions are sums of exponentials, and the sum is the
// linear-domain operation this representation is worst at, so no shortcut: they
// are applied to the argument's value and rounded in the log domain
// (takum_log_math::evaluate_real, #2294). Past |v| = 20 sinh and cosh take the
// log form |v| - ln 2 + ln(1 -+ e^(-2|v|)), which never overflows.
// ---------------------------------------------------------------------------
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> sinh(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::sinh(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { const double a = std::fabs(v); if (a > 20.0) return takum_log_math::real_double{ 2.0 * (a - 0.6931471805599453 + std::log1p(-std::exp(-2.0 * a))), v < 0.0, a }; return takum_log_math::from_value(v, std::sinh(v), std::cosh(v)); },
		[](const takum_log_math::E& v) { const takum_log_math::E a = abs(v); if (a > takum_log_math::E(20)) return takum_log_math::real_efloat{ ldexp(a - takum_log_math::ln_of(2, a) + log1p(-exp(-ldexp(a, 1))), 1), v.sign() < 0, a }; return takum_log_math::from_value(v, sinh(v), cosh(v)); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> cosh(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::cosh(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { const double a = std::fabs(v); if (a > 20.0) return takum_log_math::real_double{ 2.0 * (a - 0.6931471805599453 + std::log1p(std::exp(-2.0 * a))), false, a }; return takum_log_math::from_value(v, std::cosh(v), std::sinh(v)); },
		[](const takum_log_math::E& v) { const takum_log_math::E a = abs(v); if (a > takum_log_math::E(20)) return takum_log_math::real_efloat{ ldexp(a - takum_log_math::ln_of(2, a) + log1p(exp(-ldexp(a, 1))), 1), false, a }; return takum_log_math::from_value(v, cosh(v), sinh(v)); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> tanh(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { const double t = std::tanh(v); return takum_log_math::from_value(v, t, 1.0 - t * t); },
		[](const takum_log_math::E& v) { const takum_log_math::E t = tanh(v); return takum_log_math::from_value(v, t, takum_log_math::E(1) - t * t); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> asinh(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::asinh(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::asinh(v), 1.0 / std::sqrt(v * v + 1.0)); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, asinh(v), takum_log_math::reciprocal(sqrt(v * v + takum_log_math::E(1)))); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> acosh(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::acosh(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::acosh(v), 1.0 / std::sqrt((v - 1.0) * (v + 1.0))); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, acosh(v), takum_log_math::reciprocal(sqrt((v - takum_log_math::E(1)) * (v + takum_log_math::E(1))))); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> atanh(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::atanh(v), 1.0 / ((1.0 - v) * (1.0 + v))); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, atanh(v), takum_log_math::reciprocal((takum_log_math::E(1) - v) * (takum_log_math::E(1) + v))); }, false);
}

}} // namespace sw::universal
