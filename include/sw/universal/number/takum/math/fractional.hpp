// fractional.hpp: fractional functions for takums
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#pragma once
#include <cmath>
#include <universal/number/takum/math/wide_range.hpp>
#include <universal/number/takum/math/exact_rounding.hpp>   // #2335

namespace sw { namespace universal {

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> fmod(const takum<nbits, rbits, bt>& x, const takum<nbits, rbits, bt>& y) {
	if constexpr (takum_exact::exceeds_double<takum<nbits, rbits, bt>>) {   // #2335: 1 + p > 53
		if (auto r = takum_wide_range::fmod_exact(x, y, false, true)) return *r;
	}
	else if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::fmod_exact(x, y, false)) return *far;
	}
	return takum<nbits, rbits, bt>(std::fmod(double(x), double(y)));
}

template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> remainder(const takum<nbits, rbits, bt>& x, const takum<nbits, rbits, bt>& y) {
	if constexpr (takum_exact::exceeds_double<takum<nbits, rbits, bt>>) {   // #2335: 1 + p > 53
		if (auto r = takum_wide_range::fmod_exact(x, y, true, true)) return *r;
	}
	else if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::fmod_exact(x, y, true)) return *far;
	}
	return takum<nbits, rbits, bt>(std::remainder(double(x), double(y)));
}

// Fractional part: x - trunc(x)
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> frac(const takum<nbits, rbits, bt>& x) {
	if constexpr (takum_exact::exceeds_double<takum<nbits, rbits, bt>>) {   // #2335: 1 + p > 53
		return takum_exact::frac(x);
	}
	else if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::frac(x)) return *far;
	}
	return takum<nbits, rbits, bt>(double(x) - std::trunc(double(x)));
}

// ---------------------------------------------------------------------------
// takum_log: remainder and modulus are linear-domain operations.
// ---------------------------------------------------------------------------

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> fmod(const takum_log<nbits, rbits, bt>& x,
                                        const takum_log<nbits, rbits, bt>& y) {
	if constexpr (takum_exact::log_exceeds_double<takum_log<nbits, rbits, bt>>) {   // #2335: 1 + p > 53
		return takum_exact::remainder_log(x, y, false);
	}
	else if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::fmod_exact(x, y, false)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::fmod(double(x), double(y)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> remainder(const takum_log<nbits, rbits, bt>& x,
                                             const takum_log<nbits, rbits, bt>& y) {
	if constexpr (takum_exact::log_exceeds_double<takum_log<nbits, rbits, bt>>) {   // #2335: 1 + p > 53
		return takum_exact::remainder_log(x, y, true);
	}
	else if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::fmod_exact(x, y, true)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::remainder(double(x), double(y)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> frac(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (takum_exact::log_exceeds_double<takum_log<nbits, rbits, bt>>) {   // #2335: 1 + p > 53
		return takum_exact::frac_log(x);
	}
	else if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::frac(x)) return *far;
	}
	double v = double(x);
	return takum_log<nbits, rbits, bt>(v - std::trunc(v));
}

}} // namespace sw::universal
