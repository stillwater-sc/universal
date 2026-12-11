#pragma once
// set_fields.hpp: configure constexpr/nonconst manipulation functions for IEEE-754 native types using C++20 <bit>
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cstdint>
#include <cfloat>    // LDBL_MANT_DIG: the long double format, not the architecture (#1399)
#include <cmath>     // std::ldexp, for the value-built long double
#include <limits>
#include <universal/number/shared/nan_encoding.hpp>
#include <universal/number/shared/infinite_encoding.hpp>

namespace sw { namespace universal {

#if BIT_CAST_IS_CONSTEXPR
// sw::bit_cast is provided by <universal/utility/bit_cast.hpp>

	inline BIT_CAST_CONSTEXPR void setbit(float& v, unsigned index, bool b = true) {
		uint32_t raw = sw::bit_cast<uint32_t>(v);
		if (index >= 32u) return;           // no such bit: the shift would be UB (#2059)
		uint32_t mask = (1u << index);
		if (b) raw |= mask; else raw &= ~mask;
		v = sw::bit_cast<float>(raw);
	}

	inline BIT_CAST_CONSTEXPR void setbit(double& v, unsigned index, bool b = true) {
		if (index >= 64u) return;           // no such bit: the shift would be UB (#2059)
		uint64_t raw = sw::bit_cast<uint64_t>(v);
		uint64_t mask = (1ull << index);
		if (b) raw |= mask; else raw &= ~mask;
		v = sw::bit_cast<double>(raw);
	}

	////////////////////////////////////////////////////////////////////////
	// constexpr setFields on single precision floating-point

	inline void setFields(float& v, bool s, uint32_t rawExponentBits, uint32_t rawFractionBits) noexcept {
		uint32_t raw = (rawExponentBits & 0xFF) << 23;
		raw |= (rawFractionBits & 0x7FFFFF);
		uint32_t mask = 0x8000'0000;
		if (s) raw |= mask;
		v = sw::bit_cast<float>(raw);
	}

	////////////////////////////////////////////////////////////////////////
	// constexpr setFields on double precision floating-point

	inline void setFields(double& v, bool s, uint64_t rawExponentBits, uint64_t rawFractionBits) noexcept {
		uint64_t raw = (rawExponentBits & 0x7FF) << 52;
		raw |= (rawFractionBits & 0xF'FFFF'FFFF'FFFF);
		uint64_t mask = 0x8000'0000'0000'0000;
		if (s) raw |= mask;
		v = sw::bit_cast<double>(raw);
	}


#else // !BIT_CAST_IS_CONSTEXPR

	inline void setbit(float& v, unsigned index, bool b = true) {
		float_decoder decoder;
		decoder.f = v;
		if (index == 31) {
			decoder.parts.sign = b;
		}
		else if (index < 23) { // 22...0 are fraction bits
			uint32_t raw = decoder.parts.fraction;
			uint32_t mask = (1ull << index);
			if (b) raw |= mask; else raw &= ~mask;
			decoder.parts.fraction = raw;
		}
		else if (index < 32) {
			uint32_t raw = decoder.parts.exponent;
			uint32_t mask = (1ull << (index - 23));
			if (b) raw |= mask; else raw &= ~mask;
			decoder.parts.exponent = raw;
		}
		v = decoder.f;
	}

	inline void setbit(double& v, unsigned index, bool b = true) {
		double_decoder decoder;
		decoder.d = v;
		if (index == 63) {
			decoder.parts.sign = b;
		}
		else if (index < 52) { // 51...0 are fraction bits
			uint64_t raw = decoder.parts.fraction;
			uint64_t mask = (1ull << index);
			if (b) raw |= mask; else raw &= ~mask;
			decoder.parts.fraction = raw;
		}
		else if (index < 64) {
			uint64_t raw = decoder.parts.exponent;
			uint64_t mask = (1ull << (index - 52));
			if (b) raw |= mask; else raw &= ~mask;
			decoder.parts.exponent = raw;
		}
		v = decoder.d;
	}

////////////////////////////////////////////////////////////////////////
// nonconst setFields on single precision floating-point

	inline void setFields(float& value, bool s, uint32_t rawExponentBits, uint32_t rawFractionBits) noexcept {
		float_decoder decoder;
		decoder.parts.sign = s;
		decoder.parts.exponent = rawExponentBits & 0xFF;
		decoder.parts.fraction = rawFractionBits & 0x7FFFFF;
		value = decoder.f;
	}

////////////////////////////////////////////////////////////////////////
// nonconst setFields on double precision floating-point

	inline void setFields(double& value, bool s, uint64_t rawExponentBits, uint64_t rawFractionBits) noexcept {
		double_decoder decoder;
		decoder.parts.sign = s;
		decoder.parts.exponent = rawExponentBits & 0x7FF;
		decoder.parts.fraction = rawFractionBits & 0xF'FFFF'FFFF'FFFF;
		value = decoder.d;
	}

#endif // BIT_CAST_IS_CONSTEXPR

#if LONG_DOUBLE_SUPPORT
	// setFields(long double&) is the inverse of extractFields(long double): it takes the fields in
	// the shape ieee754_parameter<long double> describes. That shape is the format's own where the
	// format is x87 or double, and x87's elsewhere: extractFields() computes x87-shaped fields from
	// the value of an IEEE binary128 (aarch64, RISC-V) or IBM double-double (POWER) long double
	// (#1515). The binary128 and double-double paths used to write those fields into the format's
	// own bit layout, so on POWER setFields(extractFields(1.0L)) gave 0 and 1.5L gave 2 (#2203).
	// One definition serves the constexpr and the non-constexpr bit_cast builds; the second used
	// to go through double, which dropped 11 bits of every x87 value.
#if LDBL_MANT_DIG == 53
	// long double is double: the fields are double's
	inline void setFields(long double& value, bool s, uint64_t rawExponentBits, uint64_t rawFractionBits) noexcept {
		double dv{ 0.0 };
		setFields(dv, s, rawExponentBits, rawFractionBits);
		value = static_cast<long double>(dv);
	}
#elif (LDBL_MANT_DIG == 64) && defined(UNIVERSAL_ARCH_X86_64)
	inline void setFields(long double& value, bool s, uint64_t rawExponentBits, uint64_t rawFractionBits) noexcept {
		long_double_decoder decoder;
		decoder.parts.sign = s;
		// inline the 0x7FFF mask so the compiler sees the value fits the 15-bit exponent
		// field: assigning a masked expression is warning-free, whereas assigning a uint64_t
		// local is a narrowing to :15 (-Wconversion). (Regression from #1262's local, #1265.)
		decoder.parts.exponent = rawExponentBits & 0x7FFF;
		// x86 80-bit extended: `fraction` is a 63-bit field (bits 62-0) and the integer part of
		// the significand lives in an EXPLICIT `bit63` field that is 1 for every value with a
		// nonzero exponent (normals, inf, NaN) and 0 for zero/subnormals. The inputs carry only
		// the 63-bit fraction, so the integer bit is reconstructed here: without it every normal
		// value decoded to a NaN (#1262).
		decoder.parts.fraction = rawFractionBits & 0x7FFF'FFFF'FFFF'FFFF;
		decoder.parts.bit63 = ((rawExponentBits & 0x7FFF) != 0) ? 1u : 0u;
		value = decoder.ld;
	}
#else
	// binary128, double-double (and x87 off x86-64): build the value from the x87-shaped fields,
	// the inverse of extractLongDoubleFields(). The significand is at most 64 bits, which every
	// one of these formats holds exactly, so ldexp is exact unless the result leaves the format's
	// range: double-double's ends near 2^1024 and 2^-1074, where it rounds as ldexp does.
	inline void setFields(long double& value, bool s, uint64_t rawExponentBits, uint64_t rawFractionBits) noexcept {
		constexpr int           bias  = 16383;
		constexpr int           fbits = 63;
		constexpr std::uint64_t fmask = 0x7FFF'FFFF'FFFF'FFFFull;
		const int           e = static_cast<int>(rawExponentBits & 0x7FFF);
		const std::uint64_t f = rawFractionBits & fmask;
		long double magnitude{ 0.0l };
		if (e == 0x7FFF) {
			if (f == 0) magnitude = std::numeric_limits<long double>::infinity();
			else if (f & 0x4000'0000'0000'0000ull) magnitude = std::numeric_limits<long double>::quiet_NaN();
			else magnitude = std::numeric_limits<long double>::signaling_NaN();
		}
		else if (e == 0) {  // an x87 denormal: 0.f * 2^(1 - bias)
			magnitude = std::ldexp(static_cast<long double>(f), 1 - bias - fbits);
		}
		else {              // 1.f * 2^(e - bias)
			magnitude = std::ldexp(static_cast<long double>(f | 0x8000'0000'0000'0000ull), e - bias - fbits);
		}
		value = s ? -magnitude : magnitude;
	}
#endif // LDBL_MANT_DIG
#endif // LONG_DOUBLE_SUPPORT

}} // namespace sw::universal
