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
#include <universal/number/takum/math/wide_range.hpp>
#include <universal/number/takum/math/efloat_engine.hpp>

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
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::atan2(double(y), double(x)); },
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
// takum_log: the circular functions have no logarithmic-domain form; they are
// evaluated as reals.  Kept here so takum_log is a complete plug-in type.
// ---------------------------------------------------------------------------
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> sin(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::sin(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> cos(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::one_if_tiny(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::cos(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> tan(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::tan(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> asin(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::asin(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> acos(const takum_log<nbits, rbits, bt>& x) {
	return takum_log<nbits, rbits, bt>(std::acos(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> atan(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::identity_if_tiny(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::atan(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> atan2(const takum_log<nbits, rbits, bt>& y,
                                         const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::atan2(y, x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::atan2(double(y), double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> sec(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::one_if_tiny(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(1.0 / std::cos(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> csc(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::reciprocal_if_tiny(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(1.0 / std::sin(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> cot(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::reciprocal_if_tiny(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(1.0 / std::tan(double(x)));
}

}} // namespace sw::universal
