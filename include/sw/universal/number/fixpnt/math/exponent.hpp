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
#include <universal/number/fixpnt/math/truncate.hpp>   // floor, for exp2
#include <universal/number/fixpnt/math/beyond_double.hpp>
namespace sw { namespace universal {

// the current shims are NON-COMPLIANT with the Universal standard, which says that every function must be
// correctly rounded for every input value. Anything less sacrifices bitwise reproducibility of results.

namespace detail {
	// 2^(k + r), with an integer k and r in [0, 1), for a value beyond double's normal range, where
	// double would round it to fewer bits, to 0 or to an infinity before the fixpnt rounds it again.
	// A fixpnt with more fraction or integer bits than double's range holds it:
	// exp2(fixpnt<1100,1075>(-1075)) is minpos, exp2(fixpnt<1100,0>(1024)) is 2^1024 (CodeRabbit on
	// #2258). exp2 splits its argument exactly, x = floor(x) + residual, so only the residual is
	// rounded to double; exp and exp10 split the double exponent x log2(e) or x log2(10).

	// below 2^-1022: m = 2^r in [1, 2); m / 4 is exact in the fixpnt, and its product with the power
	// of two 2^(k + 2) rounds once to the fixpnt grid. Below 2^-(rbits + 2) the value rounds to 0.
	// positiveResidual says the exact residual is above 0: a residual that double cannot hold would
	// make m exactly 1, and 2^k may be the tie at half of minpos that the exact value lies just above.
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_pow2_underflow(double k, double r, bool positiveResidual) {
		using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
		Fixpnt result(0);
		if (k + 2.0 < -static_cast<double>(rbits)) return result;
		double m = std::exp2(r);                            // [1, 2)
		if (m == 1.0 && positiveResidual) m = std::nextafter(1.0, 2.0);
		Fixpnt p2(0);
		p2.setbit(static_cast<unsigned>(static_cast<int>(rbits) + static_cast<int>(k) + 2));   // 2^(k + 2), k + 2 <= -1021
		return Fixpnt(m / 4.0) * p2;
	}

	// at or above 2^1024: m 2^k with m = 2^r in [1, 2) has its 53 bits at weights 2^(k - 52) and up,
	// all above the radix point, so they are placed without rounding: Modulo keeps the bits below
	// nbits, as its conversions wrap, and Saturate clamps a value of 2^(ib - 1) or more
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_pow2_overflow(double k, double r) {
		using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
		constexpr int ib = static_cast<int>(nbits) - static_cast<int>(rbits);
		Fixpnt result(0);
		if constexpr (arithmetic == Saturate) {
			if (k >= static_cast<double>(ib - 1)) return result.maxpos();
		}
		else {
			if (k >= static_cast<double>(nbits) + 64.0) return result;   // every bit above nbits
		}
		int s = static_cast<int>(k);
		std::uint64_t M = static_cast<std::uint64_t>(std::ldexp(std::exp2(r), 52));   // [2^52, 2^53]
		if (M >> 53) {
			// a residual just below 1 rounds to 1 in double, and 2^r to 2: the carry moves into the
			// exponent, and the range is checked again (CodeRabbit on #2258)
			M >>= 1;
			++s;
			if constexpr (arithmetic == Saturate) {
				if (s >= ib - 1) return result.maxpos();
			}
		}
		for (int i = 0; i < 53; ++i) {
			const int j = s - 52 + i + static_cast<int>(rbits);   // fixpnt bit of weight 2^(s - 52 + i)
			if (j < static_cast<int>(nbits) && ((M >> i) & 1u)) result.setbit(static_cast<unsigned>(j));
		}
		return result;
	}

	// 2^L for a double exponent L beyond double's normal range
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_pow2_beyond(double L) {
		const double k = std::floor(L);
		if (L < 0.0) return fixpnt_pow2_underflow<nbits, rbits, arithmetic, bt>(k, L - k, false);
		return fixpnt_pow2_overflow<nbits, rbits, arithmetic, bt>(k, L - k);
	}
}

// The exponentials through double. A result beyond double's normal range is placed on the fixpnt
// grid, not on double's subnormals, 0, minpos or an infinity: d == 0 gave minpos, so exp(-1000) was
// minpos in fixpnt<16,4> while exp(-20) was 0 (#2258); a fixpnt with more fraction or integer bits
// than double's range gets the value it holds.

// Base-e exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp(fixpnt<nbits, rbits, arithmetic, bt> x) {
	const double xd = double(x);
	const double d = std::exp(xd);
	if (d < std::numeric_limits<double>::min() || d > std::numeric_limits<double>::max()) {
		return detail::fixpnt_pow2_beyond<nbits, rbits, arithmetic, bt>(xd * 1.4426950408889634);   // log2(e)
	}
	return fixpnt<nbits, rbits, arithmetic, bt>(d);
}

// Base-2 exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp2(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	const double xd = double(x);
	const double d = std::exp2(xd);
	if (d < std::numeric_limits<double>::min() || d > std::numeric_limits<double>::max()) {
		// far past either end, the integer part need not be formed: 0, or the overflow's policy
		if (xd < -static_cast<double>(rbits) - 4.0) return Fixpnt(0);
		if (xd > static_cast<double>(nbits) + 128.0) return detail::fixpnt_pow2_overflow<nbits, rbits, arithmetic, bt>(xd, 0.0);
		const Fixpnt k = floor(x);                          // exact, as is the residual
		const Fixpnt residual = x - k;                      // [0, 1)
		const double kd = double(k);                        // an integer, exact in double at these magnitudes
		if (xd < 0.0) return detail::fixpnt_pow2_underflow<nbits, rbits, arithmetic, bt>(kd, double(residual), !residual.iszero());
		return detail::fixpnt_pow2_overflow<nbits, rbits, arithmetic, bt>(kd, double(residual));
	}
	return Fixpnt(d);
}

// Base-10 exponential function
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> exp10(fixpnt<nbits, rbits, arithmetic, bt> x) {
	const double xd = double(x);
	const double d = std::pow(10.0, xd);
	if (d < std::numeric_limits<double>::min() || d > std::numeric_limits<double>::max()) {
		return detail::fixpnt_pow2_beyond<nbits, rbits, arithmetic, bt>(xd * 3.3219280948873622);   // log2(10)
	}
	return fixpnt<nbits, rbits, arithmetic, bt>(d);
}

// Base-e exponential function exp(x)-1: x itself below 2^-1022, where exp(x) - 1 = x + x^2/2 + ...
// rounds to x, and exp(x) - 1 where exp(x) is past double's range; both saturated or vanished (#2369)
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> expm1(fixpnt<nbits, rbits, arithmetic, bt> x) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	if (detail::fixpnt_below_double(x)) return x;
	const double d = std::expm1(double(x));
	if (d > std::numeric_limits<double>::max()) {
		const Fixpnt e = exp(x);
		if constexpr (arithmetic == Saturate) {
			if (e == Fixpnt(SpecificValue::maxpos)) return e;   // saturated: so is exp(x) - 1
		}
		return e - Fixpnt(1);
	}
	return Fixpnt(d);
}


}} // namespace sw::universal
