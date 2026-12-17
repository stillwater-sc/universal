#pragma once
// exponent.hpp: exponent functions for fixed-points
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <cmath>         // the <cmath> functions used below
#include <limits>        // std::numeric_limits<double>::min
#include <cstdint>       // std::uint64_t
namespace sw { namespace universal {

// the current shims are NON-COMPLIANT with the Universal standard, which says that every function must be
// correctly rounded for every input value. Anything less sacrifices bitwise reproducibility of results.

namespace detail {
	// 2^L for a double L whose power of two is below double's normal range, where double rounds it
	// to fewer bits or to 0 before the fixpnt rounds it again: a fixpnt with more than 1022 fraction
	// bits holds it (exp2(fixpnt<1100,1075>(-1075)) is minpos, exp2(-1074.5) is minpos too).
	// m = 2^(L + s) is in [1, 2) for the integer s = ceil(-L); m / 4 is exact in the fixpnt, and its
	// product with the power of two 2^-(s - 2) rounds once to the fixpnt grid. Below 2^-(rbits + 2)
	// the value rounds to 0. side is the sign of the exact exponent minus L, when L is a rounded
	// fixpnt argument: an integer L then makes 2^L a power of two, which may be the tie at half of
	// minpos that the exact argument lies just above or below (CodeRabbit on #2258).
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_pow2_underflow(double L, int side) {
		using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
		Fixpnt result(0);
		if (!(L < 0.0)) return result;                      // NaN
		const double sd = std::ceil(-L);
		if (sd > static_cast<double>(rbits) + 2.0) return result;
		const int s = static_cast<int>(sd);
		double m = std::exp2(L + sd);                       // [1, 2)
		if (m == 1.0 && side != 0) m = std::nextafter(1.0, side > 0 ? 2.0 : 0.0);
		Fixpnt p2(0);
		p2.setbit(rbits + 2u - static_cast<unsigned>(s));   // 2^-(s - 2): s >= 1023, as 2^L < 2^-1022
		return Fixpnt(m / 4.0) * p2;
	}

	// 2^L for a double L at or above 1024, where double overflows but a wide fixpnt may not:
	// exp2(fixpnt<1100,0>(1024)) is 2^1024, and the infinity converted to 0 in Modulo. m 2^s with
	// m = 2^(L - s) in [1, 2) and s = floor(L) has its 53 bits at weights 2^(s - 52) and up, all above
	// the radix point, so they are placed without rounding: Modulo keeps the bits below nbits, as
	// its conversions wrap, and Saturate clamps a value of 2^(ib - 1) or more (CodeRabbit on #2258).
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_pow2_overflow(double L) {
		using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
		constexpr int ib = static_cast<int>(nbits) - static_cast<int>(rbits);
		Fixpnt result(0);
		if constexpr (arithmetic == Saturate) {
			if (L >= static_cast<double>(ib - 1)) return result.maxpos();
		}
		else {
			if (L >= static_cast<double>(nbits) + 64.0) return result;   // every bit above nbits
		}
		const double sd = std::floor(L);
		const int s = static_cast<int>(sd);
		const std::uint64_t M = static_cast<std::uint64_t>(std::ldexp(std::exp2(L - sd), 52));   // [2^52, 2^53)
		for (int i = 0; i < 53; ++i) {
			const int j = s - 52 + i + static_cast<int>(rbits);   // fixpnt bit of weight 2^(s - 52 + i)
			if (j < static_cast<int>(nbits) && ((M >> i) & 1u)) result.setbit(static_cast<unsigned>(j));
		}
		return result;
	}
}

// The exponentials through double. A result beyond double's normal range is placed on the fixpnt
// grid, not on double's subnormals, 0, minpos or an infinity: d == 0 gave minpos, so exp(-1000) was
// minpos in fixpnt<16,4> while exp(-20) was 0 (#2258); a fixpnt with more fraction or integer bits
// than double's range gets the value it holds.

// Base-e exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp(fixpnt<nbits, rbits, arithmetic, bt> x) {
	constexpr double log2e = 1.4426950408889634;
	const double xd = double(x);
	const double d = std::exp(xd);
	if (d < std::numeric_limits<double>::min()) return detail::fixpnt_pow2_underflow<nbits, rbits, arithmetic, bt>(xd * log2e, 0);
	if (d > std::numeric_limits<double>::max()) return detail::fixpnt_pow2_overflow<nbits, rbits, arithmetic, bt>(xd * log2e);
	return fixpnt<nbits, rbits, arithmetic, bt>(d);
}

// Base-2 exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp2(fixpnt<nbits, rbits, arithmetic, bt> x) {
	const double xd = double(x);
	const double d = std::exp2(xd);
	if (d < std::numeric_limits<double>::min()) {
		const int side = (x > xd) ? 1 : ((x < xd) ? -1 : 0);   // the exact comparison: xd may be rounded
		return detail::fixpnt_pow2_underflow<nbits, rbits, arithmetic, bt>(xd, side);
	}
	if (d > std::numeric_limits<double>::max()) return detail::fixpnt_pow2_overflow<nbits, rbits, arithmetic, bt>(xd);
	return fixpnt<nbits, rbits, arithmetic, bt>(d);
}

// Base-10 exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp10(fixpnt<nbits, rbits, arithmetic, bt> x) {
	constexpr double log2_10 = 3.3219280948873622;
	const double xd = double(x);
	const double d = std::pow(10.0, xd);
	if (d < std::numeric_limits<double>::min()) return detail::fixpnt_pow2_underflow<nbits, rbits, arithmetic, bt>(xd * log2_10, 0);
	if (d > std::numeric_limits<double>::max()) return detail::fixpnt_pow2_overflow<nbits, rbits, arithmetic, bt>(xd * log2_10);
	return fixpnt<nbits, rbits, arithmetic, bt>(d);
}

// Base-e exponential function exp(x)-1
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> expm1(fixpnt<nbits, rbits, arithmetic, bt> x) {
	return fixpnt<nbits, rbits, arithmetic, bt>(std::expm1(double(x)));
}


}} // namespace sw::universal
