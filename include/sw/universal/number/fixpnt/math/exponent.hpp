#pragma once
// exponent.hpp: exponent functions for fixed-points
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cmath>         // the <cmath> functions used below
#include <limits>        // std::numeric_limits<double>::min
namespace sw { namespace universal {

// the current shims are NON-COMPLIANT with the Universal standard, which says that every function must be
// correctly rounded for every input value. Anything less sacrifices bitwise reproducibility of results.

namespace detail {
	// 2^L for a double L whose power of two is below double's normal range, where double rounds it
	// to fewer bits or to 0 before the fixpnt rounds it again: a fixpnt with more than 1022 fraction
	// bits holds it (exp2(fixpnt<1100,1075>(-1075)) is minpos, exp2(-1074.5) is minpos too). m = 2^(L + s) is in [1, 2) for
	// the integer s = ceil(-L); m / 4 is exact in the fixpnt, and its product with the power of two
	// 2^-(s - 2) rounds once to the fixpnt grid. Below 2^-(rbits + 2) the value rounds to 0
	// (CodeRabbit on #2258).
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_pow2_underflow(double L) {
		using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
		Fixpnt result(0);
		if (!(L < 0.0)) return result;                      // NaN
		const double sd = std::ceil(-L);
		if (sd > static_cast<double>(rbits) + 2.0) return result;
		const int s = static_cast<int>(sd);
		const double m = std::exp2(L + sd);                 // [1, 2]
		Fixpnt p2(0);
		p2.setbit(rbits + 2u - static_cast<unsigned>(s));   // 2^-(s - 2): s >= 2, as 2^L underflowed double
		return Fixpnt(m / 4.0) * p2;
	}
}

// The exponentials through double. A result below double's normal range rounds to the fixpnt grid,
// not to double's subnormals, 0 or minpos: d == 0 gave minpos, so exp(-1000) was minpos in fixpnt<16,4> while exp(-20) was 0
// (#2258); a fixpnt with more fraction bits than double's range still gets its nonzero value.

// Base-e exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp(fixpnt<nbits, rbits, arithmetic, bt> x) {
	const double xd = double(x);
	const double d = std::exp(xd);
	if (d < std::numeric_limits<double>::min()) return detail::fixpnt_pow2_underflow<nbits, rbits, arithmetic, bt>(xd * 1.4426950408889634);   // log2(e)
	return fixpnt<nbits, rbits, arithmetic, bt>(d);
}

// Base-2 exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp2(fixpnt<nbits, rbits, arithmetic, bt> x) {
	const double xd = double(x);
	const double d = std::exp2(xd);
	if (d < std::numeric_limits<double>::min()) return detail::fixpnt_pow2_underflow<nbits, rbits, arithmetic, bt>(xd);
	return fixpnt<nbits, rbits, arithmetic, bt>(d);
}

// Base-10 exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp10(fixpnt<nbits, rbits, arithmetic, bt> x) {
	const double xd = double(x);
	const double d = std::pow(10.0, xd);
	if (d < std::numeric_limits<double>::min()) return detail::fixpnt_pow2_underflow<nbits, rbits, arithmetic, bt>(xd * 3.3219280948873622);   // log2(10)
	return fixpnt<nbits, rbits, arithmetic, bt>(d);
}
		
// Base-e exponential function exp(x)-1
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> expm1(fixpnt<nbits, rbits, arithmetic, bt> x) {
	return fixpnt<nbits, rbits, arithmetic, bt>(std::expm1(double(x)));
}


}} // namespace sw::universal
