#pragma once
// next.hpp: nextafter/nexttoward functions for double-double (dd) floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cmath>
#include <limits>

namespace sw { namespace universal {

	/*
	Parameters
		x  Base value.
		t  Value toward which the return value is approximated.
	If both parameters compare equal, the function returns t.

	Return Value
		The next representable value after x in the direction of t.

		If x is the largest finite value representable in the type,
		and the result is infinite or not representable, an overflow range error occurs.

		If an overflow range error occurs:
		- And math_errhandling has MATH_ERRNO set: the global variable errno is set to ERANGE.
		- And math_errhandling has MATH_ERREXCEPT set: FE_OVERFLOW is raised.
		*/
	// The next value after x toward target, by one unit in the last place of x's last limb: the
	// smallest step of the expansion's tail at x. Equal operands give target and a NaN gives NaN
	// (C99 nextafter); a zero steps its leading limb, and an infinity steps to the finite extreme.
	// It stepped x down for x == target and for a NaN target (#2205).
	inline dd_cascade nextafter(const dd_cascade& x, const dd_cascade& target) {
		if (x.isnan() || target.isnan()) return dd_cascade(std::numeric_limits<double>::quiet_NaN());
		if (x == target) return target;
		const double dir = (x < target) ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity();
		if (x.iszero()) return dd_cascade(std::nextafter(0.0, dir));
		if (x.isinf()) return (dir > 0.0) ? std::numeric_limits<dd_cascade>::lowest() : (std::numeric_limits<dd_cascade>::max)();
		// step the low limb, then renormalize: |high| >= |low| keeps fast two-sum exact
		const double hi = x.high();
		const double lo = std::nextafter(x.low(), dir);
		const double s = hi + lo;
		if (!std::isfinite(s)) return dd_cascade(s);   // a step past max(): the infinity alone, not (inf, -inf)
		return dd_cascade(s, lo - (s - hi));
	}
		
	/* TODO
	inline dd nexttoward(dd x, dd target) {
		double _x(x);
		if (_x == target) return x;
		if (target.isnan()) {
			if (_x.isneg()) {
				--_x;
			}
			else {
				++_x;
			}
		}
		else {
			if (_x > target) {
				--_x;
			}
			else {
				++_x;
			}
		}
		x = _x;
		return x;
	}
	*/

}} // namespace sw::universal
