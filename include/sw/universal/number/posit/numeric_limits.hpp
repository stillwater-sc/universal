#pragma once
// numeric_limits.hpp: definition of numeric_limits for generalized posit types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <universal/utility/decimal_digits.hpp>   // exact digits10 / max_digits10 (#1597, #1601)

namespace std {

	template <unsigned nbits, unsigned es, typename bt>
	class numeric_limits< sw::universal::posit<nbits, es, bt> > {
	public:
		using Posit = sw::universal::posit<nbits, es, bt>;
		static constexpr bool is_specialized = true;
		static constexpr Posit min() { // return minimum value
			return Posit(sw::universal::SpecificValue::minpos);
		} 
		static constexpr Posit max() { // return maximum value
			return Posit(sw::universal::SpecificValue::maxpos);
		} 
		static constexpr Posit lowest() { // return most negative value
			return Posit(sw::universal::SpecificValue::maxneg);
		} 
		static constexpr Posit epsilon() { // return smallest effective increment from 1.0
			Posit one{ 1 }, incr{ 1 };
			++incr;
			// in posit<2,0> 1 is maxpos and the next encoding is NaR: the gap below 1 then, as ulp() does (#2323)
			if (incr.isnar()) { Posit below{ 1 }; --below; return one - below; }
			return incr - one;
		}
		static constexpr Posit round_error() { // return largest rounding error
			return Posit(0.5);
		}
		static constexpr Posit denorm_min() {  // return minimum denormalized value
			return Posit(sw::universal::SpecificValue::minpos);
		}
		static constexpr Posit infinity() { // no infinity: maxpos is the saturation value (has_infinity is false)
			return Posit(sw::universal::SpecificValue::maxpos);
		}
		static constexpr Posit quiet_NaN() { // return non-signaling NaN
			return Posit(NAR);
		}
		static constexpr Posit signaling_NaN() { // return signaling NaN
			return Posit(NAR);
		}

		// the fraction bits and the hidden bit: posit<4,2> and posit<5,2> both keep none past the hidden
		// bit, and gave 0 and 1 (#2323)
		static constexpr int digits = int(Posit::fbits) + 1;
		static constexpr int digits10 = sw::universal::decimal_digits10(digits);
		static constexpr int max_digits10 = sw::universal::decimal_max_digits10(digits);
		static constexpr bool is_signed = true;
		static constexpr bool is_integer = false;
		static constexpr bool is_exact = false;
		static constexpr int radix = 2;

		// numeric_limits::min_exponent is the minimum n with radix^(n-1) normalized, so it
		// is one MORE than minpos's scale, not equal to it. minpos for posit<nbits, es>
		// sits at scale (2 - nbits) * 2^es (#1608).
		static constexpr int min_exponent = static_cast<int>(2 - int(nbits)) * (1 << es) + 1;
		static constexpr int min_exponent10 = sw::universal::decimal_min_exponent10(min_exponent);
		// and max_exponent is one more than maxpos's scale, (nbits - 2) * 2^es: radix^(max_exponent - 1)
		// is maxpos's binade (#2070)
		static constexpr int max_exponent = static_cast<int>(nbits - 2) * (1 << es) + 1;
		// maxpos is exactly 2^(max_exponent - 1), not just below 2^max_exponent as an IEEE maximum is:
		// the largest power of ten at or below it comes from maxpos's own scale
		static constexpr int max_exponent10 = sw::universal::decimal_max_exponent10(max_exponent - 1);
		// a posit has NaR, not an infinity, and its values are a finite set (#2070), as for bposit
		static constexpr bool has_infinity = false;
		static constexpr bool has_quiet_NaN = true;
		static constexpr bool has_signaling_NaN = false;
		static constexpr float_denorm_style has_denorm = denorm_absent;
		static constexpr bool has_denorm_loss = false;

		static constexpr bool is_iec559 = false;
		static constexpr bool is_bounded = true;
		static constexpr bool is_modulo = false;
		static constexpr bool traps = false;
		static constexpr bool tinyness_before = false;
		static constexpr float_round_style round_style = round_to_nearest;
	};

}
