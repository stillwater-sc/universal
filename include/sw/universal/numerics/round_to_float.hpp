#pragma once
// round_to_float.hpp: a multi-double rounded once to float
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <bit>
#include <cstdint>
#include <limits>

namespace sw { namespace universal {

	// infinity and NaN by comparison: inf - inf makes a NaN, which constant evaluation rejects
	constexpr bool round_to_float_nonfinite(double v) noexcept {
		return v != v || v == std::numeric_limits<double>::infinity() || v == -std::numeric_limits<double>::infinity();
	}

	// A value v = d + r, where d is the double nearest v and r the exact rest, rounded once to float.
	// static_cast<float>(d) rounds twice: when d lands exactly on the midpoint of two floats, the
	// tie goes to even although r says which way v lies, so float(dd(1) + 2^-24 + 2^-80) was 1
	// instead of 1 + 2^-23 (#2259). Float midpoints are doubles, and no double lies strictly between
	// d and v, so only that case needs r; its sign is enough.
	constexpr float round_to_float(double d, int residualSign) noexcept {
		const float f = static_cast<float>(d);
		if (residualSign == 0 || d != d) return f;
		const double fd = static_cast<double>(f);
		if (fd == d) return f;                       // d is a float, and v is within half a double ulp of it
		if (round_to_float_nonfinite(fd)) {
			// f overflowed: d is at or past the overflow midpoint 2^128 - 2^103, where the tie goes to
			// inf; a rest toward zero keeps v below it, at the largest float
			constexpr double overflowMidpoint = 0x1.ffffffp+127;
			constexpr float largest = 0x1.fffffep+127f;
			if (d == overflowMidpoint && residualSign < 0) return largest;
			if (d == -overflowMidpoint && residualSign > 0) return -largest;
			return f;
		}
		// the float on d's other side: one encoding step from f toward d, which keeps f's sign
		const std::uint32_t b = std::bit_cast<std::uint32_t>(f);
		const bool awayFromZero = (fd < 0.0 ? -fd : fd) < (d < 0.0 ? -d : d);
		const float g = std::bit_cast<float>(awayFromZero ? b + 1u : b - 1u);
		const double gd = static_cast<double>(g);
		if (fd + gd != 2.0 * d) return f;            // not a midpoint: the double already rounded correctly (exact sums)
		// a tie in d: v lies on the side of r
		return ((residualSign > 0) == (gd > fd)) ? g : f;
	}

	// The same, for a canonical expansion x[0] + ... + x[n-1] (each limb at most half an ulp of the
	// one before, as dd and qd keep them): d = x[0] + x[1] rounded, and the sign of the exact rest is
	// that of x[1]'s rounding error, or of the first nonzero limb after it when that error is zero.
	constexpr float expansion_to_float(const double* x, int n) noexcept {
		if (n == 1 || x[0] == 0.0) return static_cast<float>(x[0]);
		const double s = x[0] + x[1];
		if (round_to_float_nonfinite(s)) return static_cast<float>(s);   // inf or NaN
		const double e = x[1] - (s - x[0]);              // exact, as |x[0]| >= |x[1]|
		int sign = (e > 0.0) - (e < 0.0);
		for (int k = 2; sign == 0 && k < n; ++k) sign = (x[k] > 0.0) - (x[k] < 0.0);
		return round_to_float(s, sign);
	}

}} // namespace sw::universal
