#pragma once
// error_gamma.hpp: error and gamma functions for fixed-points
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cmath>
#include <universal/number/fixpnt/math/beyond_double.hpp>

namespace sw { namespace universal {

// Compute the error function erf(x) = 2 over sqrt(PI) times Integral from 0 to x of e ^ (-t)^2 dt
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> erf(fixpnt<nbits, rbits, arithmetic, bt> x) {
	// below 2^-1022 erf(x) = 2x / sqrt(pi) + O(x^3), one rounding of x times the constant (#2369)
	if (detail::fixpnt_below_double(x)) return x * 1.1283791670955126;
	return fixpnt<nbits, rbits, arithmetic, bt>(std::erf(double(x)));
}

// Compute the complementary error function: 1 - erf(x)
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> erfc(fixpnt<nbits, rbits, arithmetic, bt> x) {
	return fixpnt<nbits, rbits, arithmetic, bt>(std::erfc(double(x)));
}

}} // namespace sw::universal
