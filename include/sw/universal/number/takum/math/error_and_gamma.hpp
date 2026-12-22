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

namespace sw { namespace universal {

// Error function: erf(x) = (2/sqrt(pi)) * integral_0^x e^(-t^2) dt
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> erf(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::erf(x)) return *far;
	}
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::erf(double(x)); },
		[&](unsigned W) { return erf(takum_math::argument(x, W)); });
}

// Complementary error function: erfc(x) = 1 - erf(x)
template<unsigned nbits, unsigned rbits, typename bt>
takum<nbits, rbits, bt> erfc(const takum<nbits, rbits, bt>& x) {
	if constexpr (!takum<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::erfc(x)) return *far;
	}
	// glibc documents erfc to 5 ulps on x86_64: twice that, as kLibmUlps is for the other functions
	return takum_math::evaluate<takum<nbits, rbits, bt>>([&] { return std::erfc(double(x)); },
		[&](unsigned W) { return erfc(takum_math::argument(x, W)); }, takum_math::Saturation::both, 10);
}

// ---------------------------------------------------------------------------
// takum_log
// ---------------------------------------------------------------------------
template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> erf(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::erf(x)) return *far;
	}
	return takum_log<nbits, rbits, bt>(std::erf(double(x)));
}

template<unsigned nbits, unsigned rbits, typename bt>
inline takum_log<nbits, rbits, bt> erfc(const takum_log<nbits, rbits, bt>& x) {
	if constexpr (!takum_log<nbits, rbits, bt>::range_fits_double) {   // #1626
		if (auto far = takum_wide_range::erfc(x)) return *far;
	}
	return saturate_from_double<takum_log<nbits, rbits, bt>>(std::erfc(double(x)), true);
}

}} // namespace sw::universal
