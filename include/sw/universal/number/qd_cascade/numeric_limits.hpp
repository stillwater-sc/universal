#pragma once
// numeric_limits.hpp: definition of numeric_limits for qd_cascade
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <limits>

namespace std {

template <>
class numeric_limits< sw::universal::qd_cascade > {
public:
	using QD = sw::universal::qd_cascade;
	static constexpr bool is_specialized = true;
	// min() is the smallest value at full precision: below it the last limb is subnormal and the
	// expansion holds fewer than digits bits, so epsilon() no longer bounds the relative rounding
	// error. It is 2^(-1022 + 53 * (limbs - 1)), and min_exponent follows it (#1882).
	static constexpr QD min() { // return minimum value
		return QD(0x1p-863, 0.0, 0.0, 0.0);
	}
	// the largest normalized expansion: DBL_MAX, then each limb DBL_MAX * 2^-54k, below half an ulp of the one before
	static constexpr QD max() { // return maximum value
		return QD(0x1.fffffffffffffp+1023, 0x1.fffffffffffffp+969, 0x1.fffffffffffffp+915, 0x1.fffffffffffffp+861);
	}
	static constexpr QD lowest() { // return most negative value
		return QD(-0x1.fffffffffffffp+1023, -0x1.fffffffffffffp+969, -0x1.fffffffffffffp+915, -0x1.fffffffffffffp+861);
	}
	// epsilon is eps(double)^4 / 2 = 2^-209, the same in qd
	static constexpr QD epsilon() { // return smallest effective increment from 1.0
		return QD(0x1p-209, 0.0, 0.0, 0.0);
	}
	static constexpr QD round_error() { // return largest rounding error
		return QD(0.5, 0.0, 0.0, 0.0);
	}
	static constexpr QD denorm_min() {  // return minimum denormalized value
		return QD(std::numeric_limits<double>::denorm_min(), 0.0, 0.0, 0.0);
	}
	// special values carry the code in the leading limb and zeros in the rest, as setinf() and
	// setnan() build them and isinf()/isnan() test them, the same in dd and qd (#1889)
	static constexpr QD infinity() { // return positive infinity
		return QD(sw::universal::SpecificValue::infpos);
	}
	static constexpr QD quiet_NaN() { // return non-signaling NaN
		return QD(sw::universal::SpecificValue::qnan);
	}
	static constexpr QD signaling_NaN() { // return signaling NaN
		return QD(sw::universal::SpecificValue::snan);
	}

	static constexpr int digits       = 212; // 4 * 53 bits of precision
	static constexpr int digits10     = 63;  // floor(212 * log10(2))
	// max_digits10 covers the densest expansions: a lower limb can start up to two bits below the
	// last bit of the limb before it (its sign and a gap bit), so N limbs span digits + 2 (N - 1)
	// bits, and that many significant digits, plus one, read every such value back (#2259). The
	// plain ceil(digits * log10 2) + 1 (#2253) lost values whose low limb sits in its top binade.
	// Expansions with wider gaps between limbs hold finer values still, which no fixed count covers.
	static constexpr int max_digits10 = 67;  // ceil(218 * log10(2)) + 1
	static constexpr bool is_signed   = true;
	static constexpr bool is_integer  = false;
	static constexpr bool is_exact    = false;
	static constexpr int radix        = 2;

	// min() == 2^(min_exponent - 1)
	static constexpr int min_exponent   = std::numeric_limits<double>::min_exponent + 3 * std::numeric_limits<double>::digits;
	static constexpr int min_exponent10 = static_cast<int>(min_exponent * 0.30103);
	static constexpr int max_exponent   = std::numeric_limits<double>::max_exponent;
	static constexpr int max_exponent10 = std::numeric_limits<double>::max_exponent10;
	static constexpr bool has_infinity  = true;
	static constexpr bool has_quiet_NaN = true;
	static constexpr bool has_signaling_NaN = true;
	// The same in dd, qd, dd_cascade, td_cascade and qd_cascade (#1888). Below min() the low
	// limbs go subnormal and then underflow, so precision falls off gradually down to
	// denorm_min(), the double subnormal; each limb operation rounds to nearest.
	static constexpr float_denorm_style has_denorm = denorm_present;
	static constexpr bool has_denorm_loss = std::numeric_limits<double>::has_denorm_loss;

	static constexpr bool is_iec559  = false;
	static constexpr bool is_bounded = true;
	static constexpr bool is_modulo  = false;
	static constexpr bool traps      = false;
	static constexpr bool tinyness_before = false;
	static constexpr float_round_style round_style = round_to_nearest;
};

} // namespace std
