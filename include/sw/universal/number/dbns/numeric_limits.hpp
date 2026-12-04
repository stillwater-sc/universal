#pragma once
// numeric_limits.hpp: definition of numeric_limits for double base number system types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <universal/utility/decimal_digits.hpp>   // exact digit/exponent counts (#1597, #1601, #1602, #1603, #1604)

namespace std {

template <unsigned nbits, unsigned fbbits, typename bt, auto... xtra>
class numeric_limits< sw::universal::dbns<nbits, fbbits, bt, xtra...> > {
public:
	using DBNS = sw::universal::dbns<nbits, fbbits, bt, xtra...>;
	static constexpr bool is_specialized = true;
	static constexpr DBNS  min() { // return minimum value
		return DBNS(sw::universal::SpecificValue::minpos);
	} 
	static constexpr DBNS  max() { // return maximum value
		return DBNS(sw::universal::SpecificValue::maxpos);
	} 
	static constexpr DBNS  lowest() { // return most negative value
		return DBNS(sw::universal::SpecificValue::maxneg);
	} 
	// the gap from 1 to the next larger value (#2151): 2^m - 1, where m = b log2(3) - a is the smallest
	// positive exponent over the encodable pairs, m = frac(b log2(3)) with a = floor(b log2(3)) <= MAX_A.
	// This stepped the encoding, which is not ordered by value: dbns<8,3> gave 2.
	static constexpr DBNS  epsilon() { // return smallest effective increment from 1.0
		constexpr double log2of3 = DBNS::log2of3;
		double best = 2.0;
		for (unsigned long long b = 1; b <= DBNS::MAX_B; ++b) {
			const double bl = static_cast<double>(b) * log2of3;
			const unsigned long long a = static_cast<unsigned long long>(bl);   // floor, bl > 0
			if (a > DBNS::MAX_A) break;
			const double m = bl - static_cast<double>(a);
			if (m > 0.0 && m < best) best = m;
		}
		if (best >= 2.0) return DBNS(sw::universal::SpecificValue::maxpos);   // no value above 1 but maxpos
		return DBNS(sw::math::constexpr_math::exp2(best) - 1.0);
	}
	static constexpr DBNS  round_error() { // return largest rounding error
		return DBNS(0.5);
	}
	static constexpr DBNS  denorm_min() {  // return minimum denormalized value
		return DBNS(sw::universal::SpecificValue::minpos);
	}
	static constexpr DBNS  infinity() { // dbns has no infinity (has_infinity is false): maxpos, as lns
		return DBNS(INFINITY); 
	}
	static constexpr DBNS  quiet_NaN() { // return non-signaling NaN
		return DBNS(NAN); 
	}
	static constexpr DBNS  signaling_NaN() { // return signaling NaN
		return DBNS(NAN);
	}

	// Same reasoning as lns: the fractional bits of the stored exponent set the
	// resolution, and the exponent range does not (#1602).
	static constexpr int digits       = static_cast<int>(fbbits) + 1;
	static constexpr int digits10     = sw::universal::decimal_digits10(digits);
	static constexpr int max_digits10 = sw::universal::decimal_max_digits10(digits);
	static constexpr bool is_signed   = true;
	static constexpr bool is_integer  = false;
	static constexpr bool is_exact    = false;
	static constexpr int radix        = 2;

	static constexpr int min_exponent = sw::universal::saturate_exponent_to_int(DBNS::min_exponent);
	// from the WIDE exponent, not from the saturated int above: the binary bound can
	// exceed int while the decimal one still fits (#1609 review).
	static constexpr int min_exponent10 = sw::universal::decimal_min_exponent10(DBNS::min_exponent);
	static constexpr int max_exponent = sw::universal::saturate_exponent_to_int(DBNS::max_exponent);
	// from the WIDE exponent, not from the saturated int above: the binary bound can
	// exceed int while the decimal one still fits (#1609 review).
	static constexpr int max_exponent10 = sw::universal::decimal_max_exponent10(DBNS::max_exponent);
	static constexpr bool has_infinity = false;
	static constexpr bool has_quiet_NaN = true;    // quiet_NaN() is the NaN encoding (#2151)
	static constexpr bool has_signaling_NaN = false;
	static constexpr float_denorm_style has_denorm = denorm_absent;
	static constexpr bool has_denorm_loss = false;

	static constexpr bool is_iec559 = false;
	static constexpr bool is_bounded = true;
	static constexpr bool is_modulo = false;
	static constexpr bool traps = false;
	static constexpr bool tinyness_before = false;
	static constexpr float_round_style round_style = round_to_nearest;   // conversion rounds to nearest (#2151)
};

}
