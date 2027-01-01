#pragma once
// beyond_double.hpp: helpers for the fixpnt functions that compute through double, for values
// beyond double's normal range
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A fixpnt with more than 1024 integer bits or more than 1022 fraction bits holds values double
// cannot: double(x) is then an infinity, 0 or a subnormal with fewer bits, and the function's result
// saturated or vanished (#2369). These helpers split the power of two off exactly, so the function
// computes through double on a mantissa in [1, 2), and place a double times a power of two on the
// fixpnt's grid with one rounding.

#include <cerrno>
#include <cmath>
#include <cstdint>
#include <limits>

namespace sw { namespace universal {

namespace detail {

	// floor(log2 |x|) for x != 0
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	int fixpnt_scale(const fixpnt<nbits, rbits, arithmetic, bt>& x) {
		bool negative = false;
		const auto A = fixpnt_native::magnitude(x, negative);
		return A.msb() - static_cast<int>(rbits);
	}

	// whether x is a nonzero value at or past 2^1024 or below 2^-1022, where double(x) is not x to
	// double's precision
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	bool fixpnt_beyond_double(const fixpnt<nbits, rbits, arithmetic, bt>& x) {
		if constexpr (nbits - rbits <= 1024u && rbits <= 1022u) {
			(void)x;
			return false;
		}
		else {
			if (x.iszero()) return false;
			const int s = fixpnt_scale(x);
			return s >= 1024 || s < -1022;
		}
	}

	// whether x is nonzero and below 2^-1022: an odd function with f(x) = x + O(x^3) then rounds to x,
	// as the rest lies below half the lsb of a fixpnt with fewer than 3066 fraction bits
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	bool fixpnt_below_double(const fixpnt<nbits, rbits, arithmetic, bt>& x) {
		if constexpr (rbits <= 1022u) {
			(void)x;
			return false;
		}
		else {
			return !x.iszero() && fixpnt_scale(x) < -1022;
		}
	}

	// x = m 2^s with |m| in [1, 2], m the leading bits of x rounded to double, for x != 0
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	double fixpnt_split(const fixpnt<nbits, rbits, arithmetic, bt>& x, int& s) {
		bool negative = false;
		const auto A = fixpnt_native::magnitude(x, negative);
		const int p = A.msb();
		std::uint64_t top = 0;
		for (int i = 0; i < 64 && p - i >= 0; ++i) {
			if (A.test(static_cast<unsigned>(p - i))) top |= (std::uint64_t(1) << (63 - i));
		}
		// the bits below the top 64 are sticky: without them a discarded bit can leave an exact tie
		// for the rounding to 53 bits, 2^1000 + 2^947 + 2^936 to 2^1000 (CodeRabbit on #2369)
		if (p >= 64 && A.any(static_cast<unsigned>(p - 64))) top |= 1u;
		s = p - static_cast<int>(rbits);
		const double m = std::ldexp(static_cast<double>(top), -63);   // the conversion rounds to 53 bits
		return negative ? -m : m;
	}

	// the fixpnt nearest m 2^k, rounded once: Saturate clamps, Modulo keeps the low nbits
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_ldexp(double m, int k) {
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		fixpnt_native::operand<54u, bt> d;
		if (!fixpnt_native::decompose<bt>(m, d)) return T(m);
		return fixpnt_native::place<nbits, rbits, arithmetic, bt>(d.negative, d.mag, d.exp + k + static_cast<int>(rbits));
	}

	// a pole of the function (d is an infinity): errno = ERANGE and maxpos or maxneg in both modes,
	// as cordic::log(0) and cordic::atanh(+-1) give (#2041); the conversion gave 0 in Modulo, the value
	// of log(1) for log(0) (#2369). Otherwise the fixpnt of d.
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	fixpnt<nbits, rbits, arithmetic, bt> fixpnt_pole_or(double d) {
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		constexpr double inf = std::numeric_limits<double>::infinity();
		if (d == inf)  { errno = ERANGE; return T(SpecificValue::maxpos); }
		if (d == -inf) { errno = ERANGE; return T(SpecificValue::maxneg); }
		return T(d);
	}

}

}} // namespace sw::universal
