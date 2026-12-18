#pragma once
// next.hpp: nextafter/nexttoward functions for Google's brain floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cerrno>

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
// nextafter is IEEE-754 nextUp/nextDown on the encoding. It does not use ++ and --, which
// saturate at maxpos/maxneg and leave inf in place (#2096/#2106): nextafter(maxpos, inf) is inf,
// nextafter(inf, 0) is maxpos, and the step from the smallest subnormal to zero keeps x's sign,
// so nextafter(-minpos, +inf) is -0 (#2265).
inline bfloat16 nextafter(bfloat16 x, bfloat16 target) {
	if (x.isnan() || target.isnan()) {  // a NaN operand gives a quiet NaN, as for cfloat (#2265)
		bfloat16 qnan;
		qnan.setnan(NAN_TYPE_QUIET);
		return qnan;
	}
	if (x == target) return target;
	unsigned bits = x.bits();
	bool up = (target > x);
	if ((bits & 0x7FFFu) == 0u) {
		bits = up ? 0x0001u : 0x8001u;  // +/-0 steps to the smallest subnormal toward the target
	}
	else if (up != x.isneg()) {
		++bits;                         // away from zero: the magnitude grows, maxpos -> inf
	}
	else {
		--bits;                         // toward zero: the magnitude shrinks, inf -> maxpos
	}
	bfloat16 next;
	next.setbits(bits);
	if (next.isinf() && !x.isinf()) errno = ERANGE;  // overflow range error
	return next;
}
		
/* TODO
bfloat16 nexttoward(bfloat16 x, double target) {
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
