#pragma once
// next.hpp: nextafter/nexttoward functions for quad-double (qd) floating-point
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
	// It returned x unchanged (#2205).
	inline qd nextafter(const qd& x, const qd& target) {
		if (x.isnan() || target.isnan()) return qd(std::numeric_limits<double>::quiet_NaN());
		if (x == target) return target;
		const double dir = (x < target) ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity();
		if (x.iszero()) return qd(std::nextafter(0.0, dir));
		if (x.isinf()) return (dir > 0.0) ? std::numeric_limits<qd>::lowest() : (std::numeric_limits<qd>::max)();
		// step the last limb, then renormalize the four
		double x0 = x[0], x1 = x[1], x2 = x[2], x3 = std::nextafter(x[3], dir);
		renorm(x0, x1, x2, x3);
		if (!std::isfinite(x0)) return qd(x0);   // a step past max(): the infinity alone
		return qd(x0, x1, x2, x3);
	}
		
	inline qd nexttoward(const qd& x, const qd& target) { return nextafter(x, target); }


}} // namespace sw::universal
