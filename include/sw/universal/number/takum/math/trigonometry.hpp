// trigonometric.hpp: trigonometric functions for takums
//
// takum: libm where a double holds the argument, checked against libm's error, and efloat past it
// (takum_math::evaluate, #2294). takum<64,3> carries 60 bits near 1: double(x) rounded them, and
// the rounding of a large x is an error in the phase.
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#pragma once
#include <cmath>
#include <limits>
#include <universal/number/takum/math/wide_range.hpp>
#include <universal/number/takum/math/efloat_engine.hpp>
#include <universal/number/takum/math/takum_log_engine.hpp>

namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> sin(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::sin(double(x)); },
		[&](unsigned W) { return sin(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> cos(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::one_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::cos(double(x)); },
		[&](unsigned W) { return cos(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> tan(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::tan(double(x)); },
		[&](unsigned W) { return tan(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> atan(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::atan(double(x)); },
		[&](unsigned W) { return atan(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> atan2(const takum<nbits, rbits, bt>& y, const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::atan2(y, x)) return *far;
	}
	if (y.iszero() && x.iszero()) return takum<nbits, rbits, bt>(std::atan2(double(y), double(x)));   // +-0 or +-pi, by the signs
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] {
			// an argument past double's range has no double: atan2(inf, inf) would be a normal pi/4
			if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {
				if (takum_wide_range::is_far(x) || takum_wide_range::is_far(y)) return std::numeric_limits<double>::quiet_NaN();
			}
			return std::atan2(double(y), double(x));
		},
		[&](unsigned W) { return atan2(takum_math::argument(y, W), takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> asin(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::asin(double(x)); },
		[&](unsigned W) { return asin(takum_math::argument(x, W)); });
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> acos(const takum<nbits, rbits, bt>& x) {
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::acos(double(x)); },
		[&](unsigned W) { return acos(takum_math::argument(x, W)); });
}

// cot(x) = 1 / tan(x): tan(pi/2 - x) in double lost x's low bits to the subtraction, and gave a
// finite cot(0) where the pole is (#2294)
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> cot(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::reciprocal_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return 1.0 / std::tan(double(x)); },
		[&](unsigned W) { return takum_math::reciprocal(tan(takum_math::argument(x, W))); }, takum_math::Saturation::none, takum_math::kLibmUlps + 1);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> sec(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::one_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return 1.0 / std::cos(double(x)); },
		[&](unsigned W) { return takum_math::reciprocal(cos(takum_math::argument(x, W))); }, takum_math::Saturation::none, takum_math::kLibmUlps + 1);
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> csc(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::reciprocal_if_tiny(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return 1.0 / std::sin(double(x)); },
		[&](unsigned W) { return takum_math::reciprocal(sin(takum_math::argument(x, W))); }, takum_math::Saturation::none, takum_math::kLibmUlps + 1);
}

// ---------------------------------------------------------------------------
// takum_log: the circular functions have no logarithmic-domain form. They are
// applied to the argument's value and rounded in the log domain, with a margin
// for the rounding of that value, which for sin, cos and tan is an error in the
// phase (takum_log_math::evaluate_real, #2294).
// ---------------------------------------------------------------------------
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> sin(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::sin(v), std::cos(v)); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, sin(v), cos(v)); }, true);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> cos(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::one_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::cos(v), -std::sin(v)); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, cos(v), -sin(v)); }, true);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> tan(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { const double t = std::tan(v); return takum_log_math::from_value(v, t, 1.0 + t * t); },
		[](const takum_log_math::E& v) { const takum_log_math::E t = tan(v); return takum_log_math::from_value(v, t, takum_log_math::E(1) + t * t); }, true);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> asin(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::asin(v), 1.0 / std::sqrt((1.0 - v) * (1.0 + v))); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, asin(v), takum_log_math::reciprocal(sqrt((takum_log_math::E(1) - v) * (takum_log_math::E(1) + v)))); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> acos(const takum_log<nbits, rbits, bt>& x) {
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::acos(v), -1.0 / std::sqrt((1.0 - v) * (1.0 + v))); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, acos(v), -takum_log_math::reciprocal(sqrt((takum_log_math::E(1) - v) * (takum_log_math::E(1) + v)))); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> atan(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { return takum_log_math::from_value(v, std::atan(v), 1.0 / (1.0 + v * v)); },
		[](const takum_log_math::E& v) { return takum_log_math::from_value(v, atan(v), takum_log_math::reciprocal(takum_log_math::E(1) + v * v)); }, false);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> atan2(const takum_log<nbits, rbits, bt>& y,
                                         const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::atan2(y, x)) return *far;
	}
	// atan2's result is an angle: rounded in the log domain from efloat values of both arguments,
	// with a Ziv margin on L (#2294). Only a zero result is exact; +-pi/2 and pi on the axes are
	// irrational and take the efloat path too, with an exact zero for a zero argument
	using TL = takum_log<nbits, rbits, bt>;
	if (y.isnar() || x.isnar()) { TL r; r.setnar(); return r; }
	if (y.iszero() && (x.iszero() || !x.sign())) return TL(0.0);
	const takum_math::efloat_environment_guard environment;
	TL t;
	for (unsigned W = TL::maxCharBits + 1u + 30u, attempt = 0; ; W *= 2u, ++attempt) {
		takum_log_math::E vy(0), vx(0);
		vy.set_precision(W); vx.set_precision(W);
		if (!y.iszero()) { vy = takum_log_math::magnitude(y, W); if (y.sign()) vy = -vy; }
		if (!x.iszero()) { vx = takum_log_math::magnitude(x, W); if (x.sign()) vx = -vx; }
		const takum_log_math::E a = atan2(vy, vx);
		const takum_log_math::E L = ldexp(log(abs(a)), 1);
		t = takum_log_math::encode<TL>(L, a.sign() < 0);
		if (attempt == 3) break;
		// kappa of atan2 in either argument is |x y| / ((x^2 + y^2) |atan2|) <= 1 / (2 |atan2|)
		takum_log_math::E margin = abs(L);
		if (margin < takum_log_math::E(1)) margin = takum_log_math::E(1);
		margin = ldexp(margin, 8 - static_cast<int>(W)) + ldexp(takum_log_math::reciprocal(abs(a)), 6 - static_cast<int>(W));
		if (takum_log_math::encode<TL>(L - margin, a.sign() < 0) == t && takum_log_math::encode<TL>(L + margin, a.sign() < 0) == t) break;
	}
	return t;
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> sec(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::one_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { const double c = std::cos(v); return takum_log_math::from_value(v, 1.0 / c, std::sin(v) / (c * c)); },
		[](const takum_log_math::E& v) { const takum_log_math::E c = cos(v); return takum_log_math::from_value(v, takum_log_math::reciprocal(c), sin(v) / (c * c)); }, true, takum_math::kLibmUlps + 1);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> csc(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::reciprocal_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { const double s = std::sin(v); return takum_log_math::from_value(v, 1.0 / s, -std::cos(v) / (s * s)); },
		[](const takum_log_math::E& v) { const takum_log_math::E s = sin(v); return takum_log_math::from_value(v, takum_log_math::reciprocal(s), -cos(v) / (s * s)); }, true, takum_math::kLibmUlps + 1);
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> cot(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::reciprocal_if_tiny(x)) return *far;
	}
	return takum_log_math::evaluate_real<takum_log<nbits, rbits, bt>>(x,
		[](double v) { const double c = 1.0 / std::tan(v); return takum_log_math::from_value(v, c, -(1.0 + c * c)); },
		[](const takum_log_math::E& v) { const takum_log_math::E c = takum_log_math::reciprocal(tan(v)); return takum_log_math::from_value(v, c, -(takum_log_math::E(1) + c * c)); }, true, takum_math::kLibmUlps + 1);
}

}} // namespace sw::universal
