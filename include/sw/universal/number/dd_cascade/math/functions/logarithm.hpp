#pragma once
// logarithm.hpp: logarithm functions for double-double (dd) floating-point
//
// base algorithm strategy courtesy Scibuilder, Jack Poulson
// 
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cerrno>
#include <cmath>
#include <limits>

#include <universal/number/shared/multidouble_exact.hpp>

namespace sw { namespace universal {

	/// <summary>
	/// Natural logarithm (base = e)
	/// </summary>
	/// <param name="a">input</param>
	/// <returns>natural logarithm of a</returns>
	inline dd_cascade log(const dd_cascade& a) {
		if (a.isnan() || a.isinf()) return a;

		if (a.iszero()) return dd_cascade(SpecificValue::infneg);

		if (a.isone()) return dd_cascade(0.0);

		// a domain error is reported as std::log reports it: EDOM and a NaN, with no message
		if (a.signbit())	{
			errno = EDOM;
		    return dd_cascade(SpecificValue::qnan);
		}

		/* Strategy.  The Taylor series for log converges much more
		   slowly than that of exp, due to the lack of the factorial
		   term in the denominator.  Hence this routine instead tries
		   to determine the root of the function

			   f(x) = exp(x) - a

		   using Newton iteration.  The iteration is given by

			   x' = x - f(x)/f'(x)
				  = x - (1 - a * exp(-x))
				  = x + a * exp(-x) - 1.

		   Two iterations are needed for dd_cascade, since Newton's iteration
		   approximately doubles the number of digits per iteration:
		   16 digits (double) -> 32 digits -> full dd precision (~104 bits).
	   */

		// A huge or tiny a puts exp(-x) in the Newton steps below near the bottom of double's range,
		// where its low limbs are lost: log(1e300) kept 89 bits.  Take the binary exponent out first;
		// beyond 2^500 k ln 2 dominates the result, so nothing cancels (#1667).
		{
			const int k = std::ilogb(a[0]);
			if (k > 500 || k < -500) return log(ldexp(a, -k)) + multidouble::constant<dd_cascade>(multidouble::constants::ln2) * dd_cascade(static_cast<double>(k));
		}

		// Near 1 the Newton step's a exp(-x) - 1 cancels, and its error stays near the precision of 1
		// however small the result: log(1 + 2^-60) kept 18 of dd's 32 digits.  a - 1 is exact there,
		// and the atanh series of log1p keeps its full relative accuracy (#2168).
		if (std::fabs(a[0] - 1.0) < 0.25) return multidouble::log1p_small(a - 1.0);

		dd_cascade x = std::log(a.high());  // Initial approximation (~16 digits)
		x = x + a * exp(-x) - 1.0;          // First Newton step (~32 digits)
		x = x + a * exp(-x) - 1.0;          // Second Newton step (full dd precision)
		return x;
	}

	/// <summary>
	/// binary logarithm (base = 2)
	/// </summary>
	/// <param name="a">input</param>
	/// <returns>binary logarithm of a</returns>
    inline dd_cascade log2(const dd_cascade& a) {
		if (a.isnan() || a.isinf()) return a;

		if (a.iszero()) return dd_cascade(SpecificValue::infneg);

		if (a.isone()) return dd_cascade(0.0);

		if (a.signbit()) {
			errno = EDOM;
		    return dd_cascade(SpecificValue::qnan);
		}

		return log(a) * ddc_lge;
	}

	/// <summary>
	/// decimal logarithm (base = 10)
	/// </summary>
	/// <param name="a">input</param>
	/// <returns>binary logarithm of a</returns>
    inline dd_cascade log10(const dd_cascade& a) {
		if (a.isnan() || a.isinf()) return a;

		if (a.iszero()) return dd_cascade(SpecificValue::infneg);

		if (a.isone()) return dd_cascade(0.0);

		if (a.signbit()) {
			errno = EDOM;
		    return dd_cascade(SpecificValue::qnan);
		}

		return log(a) / ddc_ln10;
	}

	/// <summary>
	/// Natural logarithm of 1+x
	/// </summary>
	/// <param name="a">input</param>
	/// <returns>binary logarithm of a</returns>
    inline dd_cascade log1p(const dd_cascade& a) {
		if (a.isnan() || a.isinf()) return a;

		if (a.iszero()) return dd_cascade(0.0);

		if (a == -1.0) return dd_cascade(SpecificValue::infneg);

		if (a < -1.0) {
			errno = EDOM;
		    return dd_cascade(SpecificValue::qnan);
		}

		if ((a >= 2.0) || (a <= -0.5))			//	a >= 2.0 - no loss of significant bits - use log()
			return log(1.0 + a);

		// near 0, 1 + a would drop every limb of a below 1's last bit: log1p(1e-70) was 0 (#1667)
		if (std::fabs(a[0]) < 0.25) return multidouble::log1p_small(a);

		// at this point, -1.0 < a < 2.0 and |a| >= 1/4: 1 + a loses no relative accuracy
		return log(1.0 + a);
	}

}} // namespace sw::universal
