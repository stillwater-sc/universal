#pragma once
// mathlib.hpp: definition of mathematical functions specialized for dfixpnt types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/number/dfixpnt/core.hpp>   // the functions compute; the core is all they need (#1334)
#include <universal/number/dfixpnt/math/cordic.hpp>   // the decimal CORDIC engine (#2042)

namespace sw { namespace universal {

// absolute value
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
dfixpnt<ndigits, radix, encoding, arithmetic, bt>
abs(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& v) {
	dfixpnt<ndigits, radix, encoding, arithmetic, bt> result(v);
	result.setsign(false);
	return result;
}

// the value 1 in the type of v. dfixpnt is trivially constructible, so a default-constructed
// value holds indeterminate digits and sign: start from zero, then set the units digit (#1476).
// A type with no integer digits (radix == ndigits) cannot hold 1, and with Modulo arithmetic
// 1 wraps to 0, so there the unit is 0 and floor and ceil return the integer part, 0.
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
dfixpnt<ndigits, radix, encoding, arithmetic, bt> UnitOf(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>&) {
	dfixpnt<ndigits, radix, encoding, arithmetic, bt> one;
	one.setzero();
	if constexpr (radix < ndigits) one.setdigit(radix, 1);
	return one;
}

namespace dfixpnt_detail {
	// the integer part of v plus 1 is past the integer digits: they are all nines, or there are none
	template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
	bool integer_step_overflows(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& v) {
		for (unsigned i = radix; i < ndigits; ++i) if (v.digit(i) != 9) return false;
		return true;
	}
}

// floor: largest integer value not greater than v. In Saturate, when that integer is past the range
// the result is maxneg (USER decision on #2370): floor(dfixpnt<4,2,Saturate>(-99.5)) was -99.99, not
// an integer, and floor(dfixpnt<3,3,Saturate>(-0.5)) was 0, above -0.5. Modulo keeps the wrap.
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
dfixpnt<ndigits, radix, encoding, arithmetic, bt>
floor(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& v) {
	dfixpnt<ndigits, radix, encoding, arithmetic, bt> result(v);
	// zero out all fractional digits
	for (unsigned i = 0; i < radix; ++i) result.setdigit(i, 0);
	// if negative and had fractional part, subtract 1 from integer part
	if (v.sign()) {
		bool hasFraction = false;
		for (unsigned i = 0; i < radix; ++i) {
			if (v.digit(i) != 0) { hasFraction = true; break; }
		}
		if (hasFraction) {
			if constexpr (!arithmetic) {
				if (dfixpnt_detail::integer_step_overflows(v)) return result.maxneg();
			}
			result -= UnitOf(v);
		}
	}
	if (result.iszero()) result.setsign(false);
	return result;
}

// ceil: smallest integer value not less than v; maxpos in Saturate when that integer is past the range
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
dfixpnt<ndigits, radix, encoding, arithmetic, bt>
ceil(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& v) {
	dfixpnt<ndigits, radix, encoding, arithmetic, bt> result(v);
	for (unsigned i = 0; i < radix; ++i) result.setdigit(i, 0);
	if (!v.sign()) {
		bool hasFraction = false;
		for (unsigned i = 0; i < radix; ++i) {
			if (v.digit(i) != 0) { hasFraction = true; break; }
		}
		if (hasFraction) {
			// Saturate: an integer past the range is maxpos (USER decision on #2370), as floor's maxneg
			if constexpr (!arithmetic) {
				if (dfixpnt_detail::integer_step_overflows(v)) return result.maxpos();
			}
			result += UnitOf(v);
		}
	}
	// a magnitude that rounds to 0 is +0, dfixpnt's convention (#2076): ceil(-0.5) gave -0 (#2112)
	if (result.iszero()) result.setsign(false);
	return result;
}

// classification functions
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
bool isnan(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>&) { return false; }

template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
bool isinf(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>&) { return false; }

template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
bool isfinite(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>&) { return true; }

template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
bool isnormal(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& v) { return !v.iszero(); }

}} // namespace sw::universal
