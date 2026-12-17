#pragma once
// numeric_limits.hpp: definition of numeric_limits for doubledouble types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <limits>
#include <universal/number/dd/dd_fwd.hpp>
namespace std {

template<>
class numeric_limits< sw::universal::dd > {
public:
	using DoubleDouble = sw::universal::dd;
	static constexpr bool is_specialized = true;
	// min() is the smallest value at full precision: below it the last limb is subnormal and the
	// expansion holds fewer than digits bits, so epsilon() no longer bounds the relative rounding
	// error. It is 2^(-1022 + 53 * (limbs - 1)), and min_exponent follows it (#1882).
	static constexpr DoubleDouble min() { // return minimum value
		return DoubleDouble(0x1p-969);
	} 
	static constexpr DoubleDouble max() { // return maximum value
		return DoubleDouble(sw::universal::SpecificValue::maxpos);
	} 
	static constexpr DoubleDouble lowest() { // return most negative value
		//return DoubleDouble(sw::universal::SpecificValue::maxneg);
		return (-(max)());
	} 
	// epsilon is eps(double)^2 / 2 = 2^-105, the same in dd_cascade
	static constexpr DoubleDouble epsilon() { // return smallest effective increment from 1.0
		return DoubleDouble(0x1p-105);
	}
	static constexpr DoubleDouble round_error() { // return largest rounding error
		return DoubleDouble(1.0 / radix);
	}
	static constexpr DoubleDouble denorm_min() {  // return minimum denormalized value
		return DoubleDouble(std::numeric_limits<double>::denorm_min());
	}
	static constexpr DoubleDouble infinity() { // return positive infinity
		return DoubleDouble(sw::universal::SpecificValue::infpos);
	}
	static constexpr DoubleDouble quiet_NaN() { // return non-signaling NaN
		return DoubleDouble(sw::universal::SpecificValue::qnan);
	}
	static constexpr DoubleDouble signaling_NaN() { // return signaling NaN
		return DoubleDouble(sw::universal::SpecificValue::snan);
	}

	static constexpr int  digits                   = 2 * std::numeric_limits<double>::digits;
	static constexpr int  digits10                 = static_cast<int>(digits * 0.30103);
	// max_digits10 covers the densest expansions: a lower limb can start up to two bits below the
	// last bit of the limb before it (its sign and a gap bit), so N limbs span digits + 2 (N - 1)
	// bits, and that many significant digits, plus one, read every such value back (#2259). The
	// plain ceil(digits * log10 2) + 1 (#2253) lost values whose low limb sits in its top binade.
	// Expansions with wider gaps between limbs hold finer values still, which no fixed count covers.
	static constexpr int  max_digits10             = ((digits + 2) * 30103 + 99999) / 100000 + 1;   // 34
	static constexpr bool is_signed                = true;
	static constexpr bool is_integer               = false;
	static constexpr bool is_exact                 = false;
	static constexpr int  radix                    = 2;

	// C++ specification: min_exponent is one more than the smallest negative power
	// of the radix that is a valid normalized number: min() == 2^(min_exponent - 1)
	static constexpr int  min_exponent             = std::numeric_limits<double>::min_exponent + std::numeric_limits<double>::digits;
	static constexpr int  min_exponent10           = static_cast<int>(min_exponent * 0.30103);
	// C++ specification: max_exponent is one more than the largest integer power 
	// of the radix that is a valid finite floating-point number
	static constexpr int  max_exponent             = DoubleDouble::MAX_EXP;
	static constexpr int  max_exponent10           = static_cast<int>(max_exponent * 0.30103);
	static constexpr bool has_infinity             = true;
	static constexpr bool has_quiet_NaN            = true;
	static constexpr bool has_signaling_NaN        = true;
	// The same in dd, qd, dd_cascade, td_cascade and qd_cascade (#1888). Below min() the low
	// limbs go subnormal and then underflow, so precision falls off gradually down to
	// denorm_min(), the double subnormal; each limb operation rounds to nearest.
	static constexpr float_denorm_style has_denorm = denorm_present;
	static constexpr bool has_denorm_loss          = std::numeric_limits<double>::has_denorm_loss;

	static constexpr bool is_iec559                = false;
	static constexpr bool is_bounded               = true;
	static constexpr bool is_modulo                = false;
	static constexpr bool traps                    = false;
	static constexpr bool tinyness_before          = false;
	static constexpr float_round_style round_style = round_to_nearest;
};

}
