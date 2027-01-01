#pragma once
// hypot.hpp: hypotenuse functions for fixed-points
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cmath>         // the <cmath> functions used below
#include <limits>
#include <universal/number/fixpnt/math/beyond_double.hpp>
/*
Computes the square root of the sum of the squares of x and y, without undue overflow or underflow at intermediate stages of the computation.

Parameters
x	-	floating point value
y	-	floating point value
Return value
If no errors occur, the hypotenuse of a right-angled triangle, sqrt(x^2 + y^2), is returned.

If a range error due to overflow occurs, +HUGE_VAL, +HUGE_VALF, or +HUGE_VALL is returned.

If a range error due to underflow occurs, the correct result (after rounding) is returned.

Error handling
Errors are reported as specified in math_errhandling.

If the implementation supports IEEE floating-point arithmetic (IEC 60559),

hypot(x, y), hypot(y, x), and hypot(x, -y) are equivalent
if one of the arguments is +/-0, hypot is equivalent to fabs called with the non-zero argument
if one of the arguments is +/-inf, hypot returns +inf even if the other argument is NaN
otherwise, if any of the arguments is NaN, NaN is returned

Notes
Implementations usually guarantee precision of less than 1 ulp (units in the last place): GNU, BSD, Open64.

hypot(x, y) is equivalent to cabs(x + I*y).

POSIX specifies that underflow may only occur when both arguments are subnormal and the correct result is also subnormal (this forbids naive implementations).

hypot(INFINITY, NAN) returns +8, but sqrt(INFINITY*INFINITY+NAN*NAN) returns NaN.
*/

namespace sw { namespace universal {

// hypot computes through double (hypotf through float, hypotl through long double), so the result is
// correct to at most 53 bits. cordic::hypot in math/cordic.hpp computes it in the fixpnt arithmetic
// itself, to any width, and models a CORDIC unit for hardware experiments (#2015).
//
// Past double's range both operands are scaled by the same power of two first, exactly, and the
// root is placed back on the fixpnt grid with one rounding: hypot(2^1050, 1) was maxpos (#2369).
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> hypot(fixpnt<nbits, rbits, arithmetic, bt> x, fixpnt<nbits, rbits, arithmetic, bt> y) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if constexpr (nbits - rbits > 1000u || rbits > 1000u) {
		if (x.iszero() && y.iszero()) return Fixpnt(0);
		int sx = std::numeric_limits<int>::min(), sy = std::numeric_limits<int>::min();
		double mx = 0.0, my = 0.0;
		if (!x.iszero()) mx = detail::fixpnt_split(x, sx);
		if (!y.iszero()) my = detail::fixpnt_split(y, sy);
		const int S = (sx > sy ? sx : sy);
		if (S >= 1000 || S < -1000) {
			// the smaller operand, scaled by 2^(s - S), is below 2^-1000 of the larger past -1000,
			// far below the root's last bit: 0, without the ldexp that underflows and sets ERANGE
			// for a representable result (CodeRabbit on #2369)
			const double a = (x.iszero() || sx - S < -1000) ? 0.0 : std::ldexp(mx, sx - S);
			const double b = (y.iszero() || sy - S < -1000) ? 0.0 : std::ldexp(my, sy - S);
			return detail::fixpnt_ldexp<nbits, rbits, arithmetic, bt>(std::hypot(a, b), S);
		}
	}
	return Fixpnt(std::hypot(double(x), double(y)));
}

template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> hypotf(fixpnt<nbits, rbits, arithmetic, bt> x, fixpnt<nbits, rbits, arithmetic, bt> y) {
	return fixpnt<nbits, rbits, arithmetic, bt>(std::hypotf(float(x),float(y)));
}

template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> hypotl(fixpnt<nbits, rbits, arithmetic, bt> x, fixpnt<nbits, rbits, arithmetic, bt> y) {
	return fixpnt<nbits, rbits, arithmetic, bt>(std::hypotl((long double)(x),(long double)(y)));
}

}} // namespace sw::universal
