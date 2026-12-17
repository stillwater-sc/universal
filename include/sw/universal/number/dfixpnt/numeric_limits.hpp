#pragma once
// numeric_limits.hpp: definition of numeric_limits for decimal fixed-point dfixpnt types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <limits>

#include <universal/number/dfixpnt/dfixpnt_fwd.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>   // SpecificValue

namespace std {

// the radix point is the template parameter rdx here, so the member can be the standard's radix (#2258)
template<unsigned ndigits, unsigned rdx, sw::universal::DecimalEncoding encoding, bool arithmetic, typename bt>
class numeric_limits< sw::universal::dfixpnt<ndigits, rdx, encoding, arithmetic, bt> > {
public:
	using Dfixpnt = sw::universal::dfixpnt<ndigits, rdx, encoding, arithmetic, bt>;

	static constexpr bool is_specialized = true;

	static constexpr Dfixpnt min() {
		return Dfixpnt(sw::universal::SpecificValue::minpos);
	}
	static constexpr Dfixpnt max() {
		return Dfixpnt(sw::universal::SpecificValue::maxpos);
	}
	static constexpr Dfixpnt lowest() {
		return Dfixpnt(sw::universal::SpecificValue::maxneg);
	}
	static constexpr Dfixpnt epsilon() {
		Dfixpnt eps(sw::universal::SpecificValue::minpos);   // 10^-rdx; built whole: a default
		return eps;                                          // dfixpnt left the other digits uninitialized (#2112)
	}
	static constexpr Dfixpnt round_error() {
		return epsilon();
	}
	static constexpr Dfixpnt denorm_min() {
		return epsilon();
	}
	static constexpr Dfixpnt infinity() {
		return max();
	}
	static constexpr Dfixpnt quiet_NaN() {
		return Dfixpnt(0);
	}
	static constexpr Dfixpnt signaling_NaN() {
		return Dfixpnt(0);
	}

	static constexpr int  digits       = static_cast<int>(ndigits);
	static constexpr int  digits10     = static_cast<int>(ndigits);
	static constexpr int  max_digits10 = static_cast<int>(ndigits);
	static constexpr bool is_signed    = true;
	static constexpr bool is_integer   = (rdx == 0);
	static constexpr bool is_exact     = true;
	static constexpr int  radix        = 10;   // digits and the exponents count decimal digits
	static constexpr int  radix_value  = radix;   // the earlier name, kept

	// the standard's convention (#2258): min() = radix^(min_exponent - 1) = 10^-rdx, and the largest
	// power of ten held is 10^(max_exponent - 1) = 10^(idigits - 1); they were -rdx and idigits - 1.
	// The exponent10 pair names the powers themselves and is unchanged.
	static constexpr int  min_exponent   = 1 - static_cast<int>(rdx);
	static constexpr int  min_exponent10 = -static_cast<int>(rdx);
	static constexpr int  max_exponent   = static_cast<int>(ndigits - rdx);
	static constexpr int  max_exponent10 = static_cast<int>(ndigits - rdx) - 1;
	static constexpr bool has_infinity       = false;
	static constexpr bool has_quiet_NaN      = false;
	static constexpr bool has_signaling_NaN  = false;
	static constexpr float_denorm_style has_denorm = denorm_absent;
	static constexpr bool has_denorm_loss    = false;

	static constexpr bool is_iec559  = false;
	static constexpr bool is_bounded = true;
	static constexpr bool is_modulo  = arithmetic;
	static constexpr bool traps      = false;
	static constexpr bool tinyness_before = false;
	static constexpr float_round_style round_style = round_to_nearest;   // * and / round half away from zero, as the conversions do (#2112)
};

} // namespace std
