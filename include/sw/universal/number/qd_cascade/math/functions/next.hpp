#pragma once
// next.hpp: nextafter/nexttoward functions for quad-double cascade (qd_cascade) floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cmath>
#include <limits>

namespace sw { namespace universal {

	// The next value after x toward target, by one unit in the last place of x's last limb: the
	// smallest step of the expansion's tail at x, with dd_cascade's conventions (#2205). Equal
	// operands give target and a NaN gives NaN (C99 nextafter); a zero steps its leading limb, an
	// infinity steps to the finite extreme, and a step past max() is a clean infinity. Neither
	// existed: a call resolved to std::nextafter(double, double) and did not compile (#2238).
	inline qd_cascade nextafter(const qd_cascade& x, const qd_cascade& target) {
		if (x.isnan() || target.isnan()) return qd_cascade(std::numeric_limits<double>::quiet_NaN());
		if (x == target) return target;
		const double dir = (x < target) ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity();
		if (x.iszero()) return qd_cascade(std::nextafter(0.0, dir));
		if (x.isinf()) return (dir > 0.0) ? std::numeric_limits<qd_cascade>::lowest() : (std::numeric_limits<qd_cascade>::max)();
		// step the last limb by one unit toward d, then renormalize the limbs
		auto step = [](const qd_cascade& v, double d) {
			double a0 = v[0], a1 = v[1], a2 = v[2], a3 = std::nextafter(v[3], d), a4 = 0.0;
			expansion_ops::renorm5(a0, a1, a2, a3, a4);
			// x is finite, so a non-finite sum is a step past max(): the infinity alone, as the
			// renormalization turns the overflow into inf - inf
			if (!std::isfinite(a0)) return qd_cascade(d);
			// a step to zero keeps the sign of the leading limb, as std::nextafter does: -denorm_min
			// stepped up is -0, which the renormalization's cancellation made +0
			if (a0 == 0.0) return qd_cascade(std::copysign(0.0, v[0]));
			return qd_cascade(a0, a1, a2, a3);
		};
		const qd_cascade next = step(x, dir);
		if (next.isinf()) return next;
		// a carry into a higher limb can leave the last limb in a finer binade, with a value between
		// x and next: one unit of the new last limb back toward x finds it, as in dd_cascade (#2205)
		const qd_cascade closer = step(next, -dir);
		const bool between = (dir > 0.0) ? (x < closer && closer < next) : (next < closer && closer < x);
		// When every lower limb of x is an exact half-ulp tie, (1, 2^-53, 2^-106) say, the carry clears
		// them, and above x the values are as dense as the subnormals: a step back from the result
		// then lands between x and it, not on x
		return between ? closer : next;
	}

	// nexttoward takes its target in the type itself: the same step as nextafter
	inline qd_cascade nexttoward(const qd_cascade& x, const qd_cascade& target) { return nextafter(x, target); }

}} // namespace sw::universal
