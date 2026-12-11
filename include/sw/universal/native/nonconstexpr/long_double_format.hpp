#pragma once
// long_double_format.hpp: to_triple and to_base2_scientific for long double, for every format
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cmath>
#include <cstddef>   // std::size_t
#include <cstdint>
#include <ios>       // std::showpos
#include <limits>
#include <sstream>
#include <string>

#if !defined(_MSC_VER)   // MSVC's long double is double: msvc_long_double.hpp forwards to double's

namespace sw { namespace universal {

// These read the value, not the bits, so one definition serves x87 (64-bit significand), IEEE
// binary128 (113), IBM double-double (106) and a long double that is double (53). The
// per-compiler versions decoded the bits: on x87 they started at the always-zero top bit of the
// 63-bit fraction (1.5L printed as +1.0100...), on binary128 they skipped the upper fraction word,
// on POWER they read IBM double-double as binary128, and to_triple dropped fraction bit 62 and
// tested float's 0xFF for an all-ones exponent (#2203).
//
// Both print digits - 1 fraction bits. A normal value is 1.f * 2^scale; a subnormal one is
// 0.f * 2^(min_exponent - 1), the format's own denormal form, with no implicit 1. IBM
// double-double prints the leading 105 bits of its significand.

namespace internal {

	// the leading nbits bits of r, which is in [0, 1). Doubling and subtracting 1 are exact in
	// every binary format.
	inline std::string long_double_fraction_bits(long double r, int nbits) {
		std::string bits;
		bits.reserve(static_cast<std::size_t>(nbits));
		for (int i = 0; i < nbits; ++i) {
			r *= 2.0l;
			if (r >= 1.0l) { bits.push_back('1'); r -= 1.0l; }
			else bits.push_back('0');
		}
		return bits;
	}

	enum class long_double_class { zero, subnormal, normal, infinite, nan };

	// classify v, and give its scale and fraction bits in the form described above
	inline long_double_class long_double_parts(long double v, int& scale, std::string& fraction) {
		constexpr int fbits = std::numeric_limits<long double>::digits - 1;
		constexpr int emin  = std::numeric_limits<long double>::min_exponent - 1;
		if (v != v) {
			// a value-based reading has no payload: print the canonical quiet NaN, quiet bit set
			scale    = std::numeric_limits<long double>::max_exponent;
			fraction = "1" + std::string(static_cast<std::size_t>(fbits - 1), '0');
			return long_double_class::nan;
		}
		const long double a = std::fabs(v);
		if (std::isinf(a)) {
			scale    = std::numeric_limits<long double>::max_exponent;
			fraction = std::string(static_cast<std::size_t>(fbits), '0');
			return long_double_class::infinite;
		}
		if (a == 0.0l) {
			scale    = emin;
			fraction = std::string(static_cast<std::size_t>(fbits), '0');
			return long_double_class::zero;
		}
		if (a < std::numeric_limits<long double>::min()) {
			scale    = emin;
			fraction = long_double_fraction_bits(std::ldexp(a, -emin), fbits);
			return long_double_class::subnormal;
		}
		int e = 0;
		const long double f = std::frexp(a, &e);   // [0.5, 1)
		scale    = e - 1;
		fraction = long_double_fraction_bits(2.0l * f - 1.0l, fbits);
		return long_double_class::normal;
	}

}  // namespace internal

// return in triple form (sign, scale, fraction), as to_triple(double) does: zero and subnormals
// are marked exp=0 and carry min_exponent - 2 (the all-zeros exponent minus the bias), inf and NaN
// are marked exp=1 and carry max_exponent (the all-ones exponent minus the bias)
inline std::string to_triple(long double number) {
	int scale{ 0 };
	std::string fraction;
	const internal::long_double_class c = internal::long_double_parts(number, scale, fraction);
	std::stringstream s;
	s << '(' << (std::signbit(number) ? '-' : '+') << ',';
	if (c == internal::long_double_class::zero || c == internal::long_double_class::subnormal) { s << "exp=0,"; scale -= 1; }
	else if (c == internal::long_double_class::infinite || c == internal::long_double_class::nan) s << "exp=1, ";
	s << scale << ',' << fraction << ')';
	return s.str();
}

// +1.f e+scale for a normal value, +0.f e<emin> for a subnormal, +0.0...0e+0 for zero, and
// +inf / nan for the non-finite values
inline std::string to_base2_scientific(long double number) {
	int scale{ 0 };
	std::string fraction;
	const internal::long_double_class c = internal::long_double_parts(number, scale, fraction);
	std::stringstream s;
	if (c == internal::long_double_class::nan) return "nan";
	s << (std::signbit(number) ? '-' : '+');
	switch (c) {
	case internal::long_double_class::infinite:  s << "inf"; return s.str();
	case internal::long_double_class::zero:      s << "0." << fraction << "e+0"; return s.str();
	case internal::long_double_class::subnormal: s << "0."; break;
	default:                                     s << "1."; break;
	}
	s << fraction << 'e' << std::showpos << scale;
	return s.str();
}

}} // namespace sw::universal

#endif // !_MSC_VER
