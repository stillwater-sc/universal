#pragma once
// numeric_limits.hpp: definition of numeric_limits for microfloat types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/number/microfloat/microfloat_fwd.hpp>
#include <universal/utility/decimal_digits.hpp>   // exact digits10 / max_digits10 (#1597, #1601)
namespace std {

// general specialization for microfloat
template<unsigned nbits, unsigned es, bool hasInf, bool hasNaN, bool isSaturating>
class numeric_limits< sw::universal::microfloat<nbits, es, hasInf, hasNaN, isSaturating> > {
public:
	using Microfloat = sw::universal::microfloat<nbits, es, hasInf, hasNaN, isSaturating>;
	static constexpr unsigned fbits = nbits - 1u - es;
	static constexpr int bias = (1 << (es - 1)) - 1;

	static constexpr bool is_specialized = true;
	static constexpr Microfloat min() {
		Microfloat mf;
		// smallest positive normal: biased exponent = 1, fraction = 0
		mf.setbits(1u << fbits);
		return mf;
	}
	static constexpr Microfloat max() {
		return Microfloat(sw::universal::SpecificValue::maxpos);
	}
	static constexpr Microfloat lowest() {
		return Microfloat(sw::universal::SpecificValue::maxneg);
	}
	// constexpr, as every operation they use is (#2358)
	static constexpr Microfloat epsilon() {
		Microfloat one(1.0f), oneplus(1.0f);
		++oneplus;
		return oneplus - one;
	}
	static constexpr Microfloat round_error() {
		return Microfloat(0.5f);
	}
	static constexpr Microfloat denorm_min() {
		return Microfloat(sw::universal::SpecificValue::minpos);
	}
	static constexpr Microfloat infinity() {
		// has_infinity == false requires infinity() to return T(): the format
		// has no infinity to hand back, and setinf() answers with whatever the
		// overflow policy says (maxpos, or NaN for the OCP "fn" policy), which
		// is not what this query means.
		if constexpr (hasInf) return Microfloat(sw::universal::SpecificValue::infpos);
		else return Microfloat(sw::universal::SpecificValue::zero);
	}
	static constexpr Microfloat quiet_NaN() {
		return Microfloat(sw::universal::SpecificValue::qnan);
	}
	static constexpr Microfloat signaling_NaN() {
		return Microfloat(sw::universal::SpecificValue::snan);
	}

	static constexpr int digits       = static_cast<int>(fbits) + 1;
	static constexpr int digits10     = sw::universal::decimal_digits10(digits);
	static constexpr int max_digits10 = sw::universal::decimal_max_digits10(digits);
	static constexpr bool is_signed   = true;
	static constexpr bool is_integer  = false;
	static constexpr bool is_exact    = false;
	static constexpr int radix        = 2;

	// numeric_limits::min_exponent is the minimum n with radix^(n-1) normalized, so it is
	// one MORE than the scale of the smallest normal, not equal to it (#1608).
	// smallest normal is 2^(1 - bias), so min_exponent - 1 = 1 - bias.
	static constexpr int min_exponent   = 2 - bias;
	static constexpr int min_exponent10 = sw::universal::decimal_min_exponent10(min_exponent);
	// max_exponent is one more than maxpos's scale, as min_exponent is one more than the smallest
	// normal's (#2096). The top exponent code holds maxpos unless the format spends it all on special
	// values: e5m2 puts inf and NaN there, and a format with one special value and no fraction bits
	// has nothing else in it (#2358). e4m3 and e2m1 reported 8 and 2 for 9 and 3.
	static constexpr bool top_exponent_special = (hasInf && hasNaN) || ((hasInf != hasNaN) && fbits == 0);
	static constexpr int max_exponent   = static_cast<int>((1u << es) - 1u) - (top_exponent_special ? 1 : 0) - bias + 1;
	static constexpr int max_exponent10 = sw::universal::decimal_max_exponent10(max_exponent);
	static constexpr bool has_infinity  = hasInf;
	static constexpr bool has_quiet_NaN = hasNaN;
	static constexpr bool has_signaling_NaN = hasNaN;
	static constexpr float_denorm_style has_denorm = denorm_present;
	static constexpr bool has_denorm_loss = false;

	static constexpr bool is_iec559  = false;
	static constexpr bool is_bounded = true;
	static constexpr bool is_modulo  = false;
	static constexpr bool traps      = false;
	static constexpr bool tinyness_before = false;
	static constexpr float_round_style round_style = round_to_nearest;
};

}
