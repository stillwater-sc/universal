#pragma once
// bfloat16_impl.hpp: definition of the Google Brain Float number system
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

// Behavioural switches default HERE, beside the code they govern, rather than in the
// bfloat16.hpp umbrella: including core.hpp directly would otherwise leave them
// undefined, #if would evaluate them as 0, and the switch would silently flip on that
// path -- the trap #1390 hit with POSIT_ENABLE_LITERALS (#1334, #1436).
#if !defined(BFLOAT_ENABLE_LITERALS)
#define BFLOAT_ENABLE_LITERALS 1
#endif
#if !defined(BFLOAT_THROW_ARITHMETIC_EXCEPTION)
#define BFLOAT_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

#include <cmath>         // std::floor, used by isinteger()
#include <cstdint>
#include <cstdio>        // fprintf(stderr,...) for the diagnostics; keeps <iostream> out of the core
#include <limits>        // std::numeric_limits<float> in the round-to-odd narrowing
#include <string>
#include <type_traits>

#include <universal/utility/bit_cast.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>
#include <universal/number/shared/nan_encoding.hpp>
#include <universal/number/shared/infinite_encoding.hpp>
#include <universal/number/shared/integer_cast.hpp>
#include <universal/number/bfloat16/bfloat16_fwd.hpp>
#include <universal/number/bfloat16/exceptions.hpp>

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {

	// forward reference
	inline bfloat16 abs(bfloat16);

// bfloat16 is Google's Brain Float type
class bfloat16 {
		// HELPER methods
	// bfloat16 is the upper 16 bits of an IEEE-754 float; conversion is pure
	// bit-shuffle via sw::bit_cast (constexpr where __builtin_bit_cast is
	// constexpr - i.e. on gcc, clang, MSVC modern). This replaces the previous
	// std::memcpy-based punning, which was decorated constexpr but is not
	// actually constexpr until C++26.
	// An integer rounds once (#2106). It went through static_cast<float>, which rounds to
	// nearest, and bfloat16 then rounded again: bfloat16((1LL<<30) + (1LL<<22) + 1) was 0x4E80
	// instead of 0x4E81. The magnitude is narrowed to 24 bits with round-to-odd (a lost bit
	// sets the last kept one), which is exact in a float and leaves bfloat16's RNE the only
	// rounding: 24 bits are 16 more than bfloat16 keeps.
	static constexpr float odd_float_from_magnitude(std::uint64_t u) noexcept {
		if (u < (std::uint64_t(1) << 24)) return static_cast<float>(u);
		unsigned p = 63;
		while (((u >> p) & 1u) == 0u) --p;
		const unsigned shift = p - 23u;
		std::uint64_t kept = u >> shift;
		if ((u & ((std::uint64_t(1) << shift) - 1u)) != 0u) kept |= 1u;
		return static_cast<float>(kept) * static_cast<float>(std::uint64_t(1) << shift);   // both exact
	}
	template<typename SignedInt,
		typename = typename std::enable_if< std::is_integral<SignedInt>::value, SignedInt >::type>
	BIT_CAST_CONSTEXPR bfloat16& convert_signed(SignedInt v) noexcept {
		if (0 == v) {
			setzero();
			return *this;
		}
		const long long w = static_cast<long long>(v);
		const std::uint64_t u = (w < 0) ? (static_cast<std::uint64_t>(-(w + 1)) + 1u) : static_cast<std::uint64_t>(w);
		const float f = odd_float_from_magnitude(u);
		return convert_ieee754(w < 0 ? -f : f);
	}
	template<typename UnsignedInt,
		typename = typename std::enable_if< std::is_integral<UnsignedInt>::value, UnsignedInt >::type>
	BIT_CAST_CONSTEXPR bfloat16& convert_unsigned(UnsignedInt v) noexcept {
		if (0 == v) {
			setzero();
			return *this;
		}
		return convert_ieee754(odd_float_from_magnitude(static_cast<std::uint64_t>(v)));
	}
	// A double or long double rounds once (#2106): narrowed to float with round-to-odd, so
	// bfloat16's RNE below is the only rounding. bfloat16(1.0 + 2^-8 + 2^-40) was 0x3F80, the
	// float RNE having dropped the 2^-40 that breaks the tie, instead of 0x3F81.
	template<typename Real>
	static BIT_CAST_CONSTEXPR float odd_float(Real rhs) noexcept {
		float f = static_cast<float>(rhs);
		if (f != f || static_cast<Real>(f) == rhs) return f;              // NaN, or exact
		const float fmax = std::numeric_limits<float>::max();
		if (f > fmax || f < -fmax) return f;                               // past float: inf for bfloat16 too
		if (f == 0.0f) {                                                   // below half of float's denorm_min
			const float tiny = std::numeric_limits<float>::denorm_min();
			return (rhs < 0) ? -tiny : tiny;
		}
		uint32_t bits = sw::bit_cast<uint32_t>(f);
		if ((bits & 1u) == 0u) {
			// step the magnitude one float ulp toward rhs: the odd neighbour on rhs's side
			const bool away = (f < 0) ? (static_cast<Real>(f) > rhs) : (static_cast<Real>(f) < rhs);
			bits = away ? bits + 1u : bits - 1u;
			f = sw::bit_cast<float>(bits);
		}
		return f;
	}
	template<typename Real,
		typename = typename std::enable_if< std::is_floating_point<Real>::value, Real >::type>
	BIT_CAST_CONSTEXPR bfloat16& convert_ieee754(Real rhs) noexcept {
		// Down-cast wider floats to single precision first; bfloat16 is
		// defined relative to the 32-bit IEEE-754 layout. bfloat16 keeps the
		// top 16 bits (sign + 8 exponent + 7 fraction) and must round the
		// discarded low 16 bits to nearest, ties-to-even (RNE), matching the
		// hardware behavior of Google TPUs and Intel. See issue #1133.
		float f = 0.0f;
		if constexpr (sizeof(Real) > sizeof(float)) f = odd_float(rhs);
		else f = static_cast<float>(rhs);
		uint32_t bits = sw::bit_cast<uint32_t>(f);
		// A float NaN whose payload lives only in the low 16 bits would, after
		// truncation or rounding, collapse to +/-inf. Preserve NaN by forcing a
		// quiet-NaN fraction bit while keeping the sign and exponent.
		if ((bits & 0x7FFFFFFFu) > 0x7F800000u) {
			_bits = static_cast<uint16_t>((bits >> 16) | 0x0040u);
			return *this;
		}
		// RNE via magic rounding bias: adding (0x7FFF + lsb) rounds the retained
		// field up on more-than-half, leaves it on less-than-half, and on an
		// exact-half tie rounds toward the even significand (lsb == 0). A carry
		// out of the fraction propagates correctly into the exponent, and a
		// value within half a ulp of the range limit rounds to inf as expected.
		uint32_t lsb = (bits >> 16) & 1u;
		bits += 0x7FFFu + lsb;
		_bits = static_cast<uint16_t>(bits >> 16);
		return *this;
	}
	template<typename Real,
		typename = typename std::enable_if< std::is_floating_point<Real>::value, Real >::type>
	BIT_CAST_CONSTEXPR Real convert_to_ieee754() const noexcept {
		uint32_t bits = static_cast<uint32_t>(_bits) << 16;
		float f = sw::bit_cast<float>(bits);
		return static_cast<Real>(f);
	}
public:
	static constexpr unsigned nbits = 16;
	static constexpr unsigned es = 8;
	static constexpr unsigned fbits = nbits - 1u - es;   // 7 explicit fraction bits

	bfloat16() = default;

	constexpr bfloat16(const bfloat16&) = default;
	constexpr bfloat16(bfloat16&&) = default;

	constexpr bfloat16& operator=(const bfloat16&) = default;
	constexpr bfloat16& operator=(bfloat16&&) = default;

	// specific value constructor
	constexpr bfloat16(const SpecificValue code) noexcept : _bits{} {
		switch (code) {
		case SpecificValue::infpos:
			setinf(false);
			break;
		case SpecificValue::maxpos:
			maxpos();
			break;
		case SpecificValue::minpos:
			minpos();
			break;
		case SpecificValue::zero:
		default:
			zero();
			break;
		case SpecificValue::minneg:
			minneg();
			break;
		case SpecificValue::infneg:
			setinf(true);
			break;
		case SpecificValue::maxneg:
			maxneg();
			break;
		case SpecificValue::qnan:
		case SpecificValue::nar:
			setnan(NAN_TYPE_QUIET);
			break;
		case SpecificValue::snan:
			setnan(NAN_TYPE_SIGNALLING);
			break;
		}
	}

	// initializers for native types. Integer ctors are BIT_CAST_CONSTEXPR
	// because they route through convert_ieee754 (via convert_signed /
	// convert_unsigned), which is BIT_CAST_CONSTEXPR.
	BIT_CAST_CONSTEXPR bfloat16(signed char iv)                    noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(short iv)                          noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(int iv)                            noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(long iv)                           noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(long long iv)                      noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(char iv)                           noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(unsigned short iv)                 noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(unsigned int iv)                   noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(unsigned long iv)                  noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16(unsigned long long iv)             noexcept : _bits{} { *this = iv; }
	explicit BIT_CAST_CONSTEXPR bfloat16(float iv)                 noexcept : _bits{} { *this = iv; }
	// C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
	// carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
	template<stdfloat_type Real>
	explicit constexpr bfloat16(Real v) noexcept : bfloat16(static_cast<stdfloat_carrier_t<Real>>(v)) {}
	template<stdfloat_type Real>
	constexpr bfloat16& operator=(Real v) noexcept { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
	template<stdfloat_type Real> requires stdfloat_convertible<bfloat16, Real, true>
	explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
	explicit BIT_CAST_CONSTEXPR bfloat16(double iv)                noexcept : _bits{} { *this = iv; }

	// assignment operators for native types
	BIT_CAST_CONSTEXPR bfloat16& operator=(signed char rhs)        noexcept { return convert_signed(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(short rhs)              noexcept { return convert_signed(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(int rhs)                noexcept { return convert_signed(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(long rhs)               noexcept { return convert_signed(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(long long rhs)          noexcept { return convert_signed(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(char rhs)               noexcept {
		// Plain char is implementation-defined as either signed or unsigned;
		// dispatch on its signedness so negative values on signed-char
		// platforms (the common case) sign-extend correctly.
		if constexpr (std::is_signed_v<char>) {
			return convert_signed(rhs);
		}
		else {
			return convert_unsigned(static_cast<unsigned char>(rhs));
		}
	}
	BIT_CAST_CONSTEXPR bfloat16& operator=(unsigned short rhs)     noexcept { return convert_unsigned(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(unsigned int rhs)       noexcept { return convert_unsigned(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(unsigned long rhs)      noexcept { return convert_unsigned(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(unsigned long long rhs) noexcept { return convert_unsigned(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(float rhs)              noexcept { return convert_ieee754(rhs); }
	BIT_CAST_CONSTEXPR bfloat16& operator=(double rhs)             noexcept { return convert_ieee754(rhs); }

	// conversion operators (BIT_CAST_CONSTEXPR via convert_to_ieee754)
	// Integer casts follow the library's rule (shared/integer_cast.hpp, #2104): truncate toward
	// zero, saturate to +/-max() (an unsigned type to [0, max() - 1]), NaN gives the integer NaR
	// (min(), max() for an unsigned type). They cast the float, which is undefined behaviour for
	// NaN, inf and every value outside the target type (#2106).
	// defined ahead of the operators that call it: clang does not evaluate a member template
	// defined later in the class in a constant expression
	template<typename Integer>
	BIT_CAST_CONSTEXPR Integer to_integer() const noexcept { return integer_from_native<Integer>(convert_to_ieee754<float>()); }
	explicit BIT_CAST_CONSTEXPR operator signed char()        const noexcept { return to_integer<signed char>(); }
	explicit BIT_CAST_CONSTEXPR operator short()              const noexcept { return to_integer<short>(); }
	explicit BIT_CAST_CONSTEXPR operator int()                const noexcept { return to_integer<int>(); }
	explicit BIT_CAST_CONSTEXPR operator long()               const noexcept { return to_integer<long>(); }
	explicit BIT_CAST_CONSTEXPR operator long long()          const noexcept { return to_integer<long long>(); }
	explicit BIT_CAST_CONSTEXPR operator char()               const noexcept { return to_integer<char>(); }
	explicit BIT_CAST_CONSTEXPR operator unsigned short()     const noexcept { return to_integer<unsigned short>(); }
	explicit BIT_CAST_CONSTEXPR operator unsigned int()       const noexcept { return to_integer<unsigned int>(); }
	explicit BIT_CAST_CONSTEXPR operator unsigned long()      const noexcept { return to_integer<unsigned long>(); }
	explicit BIT_CAST_CONSTEXPR operator unsigned long long() const noexcept { return to_integer<unsigned long long>(); }
	explicit BIT_CAST_CONSTEXPR operator float()              const noexcept { return convert_to_ieee754<float>(); }
	explicit BIT_CAST_CONSTEXPR operator double()             const noexcept { return convert_to_ieee754<double>(); }

#if LONG_DOUBLE_SUPPORT
	explicit BIT_CAST_CONSTEXPR bfloat16(long double iv)           noexcept : _bits{} { *this = iv; }
	BIT_CAST_CONSTEXPR bfloat16& operator=(long double rhs)        noexcept { return convert_ieee754(rhs); }
	explicit BIT_CAST_CONSTEXPR operator long double()        const noexcept { return convert_to_ieee754<long double>(); }
#endif

	// prefix operators
	constexpr bfloat16 operator-() const noexcept {
		bfloat16 tmp;
		tmp.setbits(_bits ^ 0x8000u);
		return tmp;
	}

	// ++ and -- step to the next encoding up or down the value line. They stop at maxpos and
	// maxneg and leave inf and NaN where they are, the rule #2096 set for microfloat; -0 steps
	// to +minpos or -minneg like +0 (#2106). ++(-0) used to give 0x7FFF, a NaN, and --0xFFFF
	// wrapped to 0.
	constexpr bfloat16& operator++() noexcept {
		if (isnan() || isinf()) return *this;
		if (_bits == 0x8000u) { _bits = 0x0001u; return *this; }       // -0 -> minpos
		if (isneg()) {
			if (_bits == 0x8001u) _bits = 0;                             // minneg -> 0
			else --_bits;                                                // toward zero
		}
		else if (_bits != 0x7F7Fu) {                                     // maxpos stays
			++_bits;
		}
		return *this;
	}
	constexpr bfloat16 operator++(int) noexcept {
		bfloat16 tmp(*this);
		operator++();
		return tmp;
	}
	constexpr bfloat16& operator--() noexcept {
		if (isnan() || isinf()) return *this;
		if (sign()) {
			if (_bits != 0xFF7Fu) ++_bits;                               // maxneg stays; -0 -> minneg
		}
		else {
			if (_bits == 0) _bits = 0x8001u;                             // 0 -> minneg
			else --_bits;
		}
		return *this;
	}
	constexpr bfloat16 operator--(int) noexcept {
		bfloat16 tmp(*this);
		operator--();
		return tmp;
	}

	// arithmetic operators - cast to float, compute, cast back. Both legs use
	// BIT_CAST_CONSTEXPR conversions, and IEEE-754 float arithmetic itself is
	// constexpr in C++20, so the compound is BIT_CAST_CONSTEXPR overall.
	BIT_CAST_CONSTEXPR bfloat16& operator+=(const bfloat16& rhs) {
		*this = float(*this) + float(rhs);
		return *this;
	}
	BIT_CAST_CONSTEXPR bfloat16& operator-=(const bfloat16& rhs) {
		*this = float(*this) - float(rhs);
		return *this;
	}
	BIT_CAST_CONSTEXPR bfloat16& operator*=(const bfloat16& rhs) {
		*this = float(*this) * float(rhs);
		return *this;
	}
	BIT_CAST_CONSTEXPR bfloat16& operator/=(const bfloat16& rhs) {
		*this = float(*this) / float(rhs);
		return *this;
	}

	// modifiers
	constexpr void clear() noexcept { _bits = 0; }
	constexpr void setzero() noexcept { clear(); }
	// the NaN type is the fraction MSB, as isnan(NaNType) reads it and as cfloat does (#1896):
	// the quiet NaN is 0x7FC0, the upper half of float's canonical quiet NaN. It was 0x7F81,
	// which isnan(NAN_TYPE_QUIET) called signalling (#2106).
	constexpr void setnan(int NaNType = NAN_TYPE_SIGNALLING) noexcept {
		_bits = (NaNType == NAN_TYPE_SIGNALLING ? 0xFF81u : 0x7FC0u);
	}
	constexpr void setinf(bool sign = false) noexcept { 
		_bits = (sign ? 0xFF80u : 0x7F80u); 
	}
	constexpr void setbit(unsigned i, bool v = true) noexcept {
		unsigned short bit = (1u << i);
		if (v) {
			_bits |= bit;
		}
		else {
			_bits &= ~bit;
		}
	}
	constexpr void setbits(unsigned value) noexcept { _bits = (value & 0xFFFFu); }

	constexpr bfloat16& minpos() noexcept { _bits = 0x0001u; return *this; }
	constexpr bfloat16& maxpos() noexcept { _bits = 0x7F7Fu; return *this; }
	constexpr bfloat16& zero()   noexcept { _bits = 0x0000u; return *this; }
	constexpr bfloat16& minneg() noexcept { _bits = 0x8001u; return *this; }
	constexpr bfloat16& maxneg() noexcept { _bits = 0xFF7Fu; return *this; }

	/// <summary>
	/// assign an encoding given as a binary string
	/// </summary>
	/// <param name="str">"0b", then the sign, exponent and fraction bits with the three fields separated by '.';
	/// ' may separate digits. The bit count must match the type.</param>
	/// <returns>reference to this bfloat16; on a malformed string it is left at zero and the reason is printed to stderr</returns>
	/// Clang doesn't support constexpr yet on string manipulations, so we need to make it conditional
	bfloat16& assign(const std::string& str) noexcept {
		clear();
		unsigned nrChars = static_cast<unsigned>(str.size());
		unsigned nrBits = 0;
		unsigned nrDots = 0;
		std::string bits;
		if (nrChars > 2) {
			if (str[0] == '0' && str[1] == 'b') {
				for (unsigned i = 2; i < nrChars; ++i) {
					char c = str[i];
					switch (c) {
					case '0':
					case '1':
						++nrBits;
						bits += c;
						break;
					case '.':
						++nrDots;
						bits += c;
						break;
					case '\'':
						// consume this delimiting character
						break;
					default:
						std::fprintf(stderr, "string contained a non-standard character: %c\n", c);
						return *this;
					}
				}
			}
			else {
				std::fprintf(stderr, "string must start with 0b: instead input pattern was %s\n", str.c_str());
				return *this;
			}
		}
		else {
			std::fprintf(stderr, "string is too short\n");
			return *this;
		}

		if (nrBits != nbits) {
			std::fprintf(stderr, "number of bits in the string is %u and needs to be %u\n", nrBits, static_cast<unsigned>(nbits));
			return *this;
		}
		if (nrDots != 2) {
			std::fprintf(stderr, "number of segment delimiters in string is %u and needs to be 2 for a bfloat16\n", nrDots);
			return *this;
		}

		// the three fields must have the widths of the encoding: 1 sign bit, es exponent
		// bits and fbits fraction bits. nrDots == 2, so both delimiters exist.
		const std::size_t firstDot = bits.find('.');
		const std::size_t secondDot = bits.find('.', firstDot + 1);
		const unsigned signBits = static_cast<unsigned>(firstDot);
		const unsigned exponentBits = static_cast<unsigned>(secondDot - firstDot - 1);
		const unsigned fractionBits = static_cast<unsigned>(bits.size() - secondDot - 1);
		if (signBits != 1u || exponentBits != es || fractionBits != fbits) {
			std::fprintf(stderr, "provided binary string has field widths %u.%u.%u and needs to be 1.%u.%u for a %s: Reset to 0\n",
				signBits, exponentBits, fractionBits, static_cast<unsigned>(es), static_cast<unsigned>(fbits), "bfloat16");
			return *this;
		}

		// assign the bits, now that the string is known to be well formed
		unsigned bit = nrBits;
		for (char c : bits) {
			if (c != '.') setbit(--bit, c == '1');
		}
		return *this;
	}

	// selectors
	constexpr bool iszero()    const noexcept { return (_bits == 0x0000u) || (_bits == 0x8000u); }
	constexpr bool isone()     const noexcept { return (_bits == 0x3F80u); }
	constexpr bool isodd()     const noexcept { return (_bits & 0x0001u); }
	constexpr bool iseven()    const noexcept { return !isodd(); }
	// not constexpr because of std::floor()
	bool isinteger() const noexcept {
		if (isnan() || isinf()) return false;
		// this is sw::universal::floor(bfloat16) inlined -- that overload is
		// bfloat16(std::floor(float(x))) and lives in mathlib, which the core does not
		// include (#1334). bfloat16 -> float is exact, so the two agree bit for bit.
		float f = float(*this);
		return std::floor(f) == f;
	}
	constexpr bool ispos()     const noexcept { return !isneg(); }
	constexpr bool isneg()     const noexcept { return (_bits & 0x8000u); }
	/*
	* IEEE 754-2008 specifies the encoding of NaN and Infinity in the following way:
	 Sign | Exponent | Mantissa
	----- | -------- | -------- -
		x | 11111111 | 1000000   Quiet NaN(qNaN)
		x | 11111111 | 0xxxxxx   Signaling NaN(sNaN)
	*/
	constexpr bool isnan(int NaNType = NAN_TYPE_EITHER)  const noexcept { 
		// bool negative = isneg(); is not used to determine NaN
		bool isNaN    = ((_bits & 0x7F80u) == 0x7f80u) && ((_bits & 0x007Fu) != 0);
		bool isQuietNaN = isNaN && ((_bits & 0x0040u) != 0); // MSB of mantissa is 1
		bool isSignalNaN = isNaN && ((_bits & 0x0040u) == 0); // MSB of mantissa is 0	
		return (NaNType == NAN_TYPE_EITHER ? isNaN :
			(NaNType == NAN_TYPE_SIGNALLING ? isSignalNaN :
				(NaNType == NAN_TYPE_QUIET ? isQuietNaN : false)));
	}
	constexpr bool isinf(int InfType = INF_TYPE_EITHER)  const noexcept { 
		bool negative = isneg();
		bool isInf = ((_bits & 0x7F80u) == 0x7f80u) && ((_bits & 0x007fu) == 0u);  // all exponent bits set, no mantissa bits set
		bool isNegInf = isInf && negative;
		bool isPosInf = isInf && !negative;
		return (InfType == INF_TYPE_EITHER ? (isNegInf || isPosInf) :
			(InfType == INF_TYPE_NEGATIVE ? isNegInf :
				(InfType == INF_TYPE_POSITIVE ? isPosInf : false)));
	}
	constexpr bool sign()   const noexcept { return isneg(); }
	// scale(): the unbiased binary exponent, i.e. the e with |value| in [2^e, 2^(e+1)).
	// Subnormals carry a zero exponent field but are NOT all of scale -127: their
	// magnitude is set by the leading one of the 7-bit fraction, so the scale runs
	// from -127 (fraction MSB set) down to -133 (fraction == 1). Returning -127 for
	// every subnormal understated the exponent by up to 6 binades, which silently
	// corrupted any accounting built on scale() -- elreal's block combined exponent
	// among them (universal#1051).
	constexpr int  scale()  const noexcept {
		int biased = static_cast<int>((_bits & 0x7F80u) >> 7);
		if (biased != 0) return biased - 127;
		unsigned frac = _bits & 0x007Fu;
		if (frac == 0) return 0;                       // zero: scale is conventionally 0
		int b = 6;
		while (b > 0 && ((frac >> b) & 1u) == 0u) --b;
		return b - 133;                                // -126 + b - 7
	}
	constexpr unsigned short bits() const noexcept { return _bits; }

	constexpr bool test(unsigned bitIndex) const noexcept { return at(bitIndex); }
	constexpr bool at(unsigned bitIndex) const noexcept {
		if (bitIndex < nbits) {
			uint16_t word = _bits;
			uint16_t mask = uint16_t(1ull << bitIndex);
			return (word & mask);
		}
		return false;
	}
	constexpr uint8_t nibble(unsigned n) const noexcept {
		if (n < 4) {
			uint16_t word = _bits;
			int nibbleIndexInWord = int(n);
			uint16_t mask = uint16_t(0xF << (nibbleIndexInWord * 4));
			uint16_t nibblebits = uint16_t(mask & word);
			return uint8_t(nibblebits >> (nibbleIndexInWord * 4));
		}
		return 0;
	}
	constexpr uint8_t exponent() const noexcept {
		uint8_t e = static_cast<uint8_t>((_bits & 0x7f80) >> 7);
		return e;
	}
	constexpr uint8_t fraction() const noexcept {
		uint8_t f = static_cast<uint8_t>(_bits & 0x7f);
		return f;
	}

protected:
	unsigned short _bits;

private:

	// bfloat16 - bfloat16 logic comparisons
	friend constexpr bool operator==(bfloat16 lhs, bfloat16 rhs);

	// bfloat16 - literal logic comparisons (BIT_CAST_CONSTEXPR via bfloat16(float))
	friend BIT_CAST_CONSTEXPR bool operator==(bfloat16 lhs, float rhs);

	// literal - bfloat16 logic comparisons (BIT_CAST_CONSTEXPR via bfloat16(float))
	friend BIT_CAST_CONSTEXPR bool operator==(float lhs, bfloat16 rhs);
};

////////////////////////    functions   /////////////////////////////////


inline bfloat16 abs(bfloat16 a) {
	return (a.isneg() ? -a : a);
}


// parse(), operator<<, operator>>, to_binary() and to_native() moved out of the core
// in #1334: parse() and to_binary() build strings through a stringstream and live in
// manipulators.hpp; the stream operators live in iostream.hpp. bfloat16.hpp includes
// both, so callers that use them are unaffected.

//////////////////////////////////////////////////////////////////////////////////////////////////////
// bfloat16 - bfloat16 binary logic operators

// equal: precondition is that the storage is properly nulled in all arithmetic paths
constexpr inline bool operator==(bfloat16 lhs, bfloat16 rhs) {
	// NaN != NaN
	if (lhs.isnan() || rhs.isnan()) return false;
	// IEEE-754 signed zero: +0 and -0 compare equal even though their bit
	// patterns differ (0x0000 vs 0x8000). operator-(bfloat16(0)) produces
	// the 0x8000 pattern directly, so this case is observable in practice.
	if (lhs.iszero() && rhs.iszero()) return true;
	return lhs._bits == rhs._bits;
}

constexpr inline bool operator!=(bfloat16 lhs, bfloat16 rhs) {
	return !operator==(lhs, rhs);
}

// operator< is BIT_CAST_CONSTEXPR (depends on the float() conversion)
BIT_CAST_CONSTEXPR inline bool operator< (bfloat16 lhs, bfloat16 rhs) {
	return (float(lhs) - float(rhs)) < 0;
}

BIT_CAST_CONSTEXPR inline bool operator> (bfloat16 lhs, bfloat16 rhs) {
	return operator< (rhs, lhs);
}

BIT_CAST_CONSTEXPR inline bool operator<=(bfloat16 lhs, bfloat16 rhs) {
	return operator< (lhs, rhs) || operator==(lhs, rhs);
}

// not !(lhs < rhs): that is true when either operand is NaN (#2106)
BIT_CAST_CONSTEXPR inline bool operator>=(bfloat16 lhs, bfloat16 rhs) {
	return operator< (rhs, lhs) || operator==(lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// bfloat16 - literal binary logic operators
// All take bfloat16 by value to match the friend declarations and to enable
// BIT_CAST_CONSTEXPR (the bfloat16(float) ctor is BIT_CAST_CONSTEXPR).

BIT_CAST_CONSTEXPR inline bool operator==(bfloat16 lhs, float rhs) {
	return operator==(lhs, bfloat16(rhs));
}

BIT_CAST_CONSTEXPR inline bool operator!=(bfloat16 lhs, float rhs) {
	return !operator==(lhs, bfloat16(rhs));
}

BIT_CAST_CONSTEXPR inline bool operator< (bfloat16 lhs, float rhs) {
	return operator<(lhs, bfloat16(rhs));
}

BIT_CAST_CONSTEXPR inline bool operator> (bfloat16 lhs, float rhs) {
	return operator< (bfloat16(rhs), lhs);
}

BIT_CAST_CONSTEXPR inline bool operator<=(bfloat16 lhs, float rhs) {
	return operator< (lhs, bfloat16(rhs)) || operator==(lhs, bfloat16(rhs));
}

BIT_CAST_CONSTEXPR inline bool operator>=(bfloat16 lhs, float rhs) {
	return operator>=(lhs, bfloat16(rhs));
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - bfloat16 binary logic operators

BIT_CAST_CONSTEXPR inline bool operator==(float lhs, bfloat16 rhs) {
	return operator==(bfloat16(lhs), rhs);
}

BIT_CAST_CONSTEXPR inline bool operator!=(float lhs, bfloat16 rhs) {
	return !operator==(bfloat16(lhs), rhs);
}

BIT_CAST_CONSTEXPR inline bool operator< (float lhs, bfloat16 rhs) {
	return operator<(bfloat16(lhs), rhs);
}

BIT_CAST_CONSTEXPR inline bool operator> (float lhs, bfloat16 rhs) {
	return operator< (rhs, bfloat16(lhs));
}

BIT_CAST_CONSTEXPR inline bool operator<=(float lhs, bfloat16 rhs) {
	return operator< (bfloat16(lhs), rhs) || operator==(bfloat16(lhs), rhs);
}

BIT_CAST_CONSTEXPR inline bool operator>=(float lhs, bfloat16 rhs) {
	return operator>=(bfloat16(lhs), rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////////////////////////////
// bfloat16 - bfloat16 binary arithmetic operators
// BIT_CAST_CONSTEXPR via the compound-assignment operators (which are themselves
// BIT_CAST_CONSTEXPR via float()). This is the #725 public-API acceptance form:
// `constexpr auto c = a + b;` works once these are decorated.

BIT_CAST_CONSTEXPR inline bfloat16 operator+(bfloat16 lhs, bfloat16 rhs) {
	bfloat16 sum = lhs;
	sum += rhs;
	return sum;
}

BIT_CAST_CONSTEXPR inline bfloat16 operator-(bfloat16 lhs, bfloat16 rhs) {
	bfloat16 diff = lhs;
	diff -= rhs;
	return diff;
}

BIT_CAST_CONSTEXPR inline bfloat16 operator*(bfloat16 lhs, bfloat16 rhs) {
	bfloat16 mul = lhs;
	mul *= rhs;
	return mul;
}

BIT_CAST_CONSTEXPR inline bfloat16 operator/(bfloat16 lhs, bfloat16 rhs) {
	bfloat16 ratio = lhs;
	ratio /= rhs;
	return ratio;
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// bfloat16 - literal binary arithmetic operators

BIT_CAST_CONSTEXPR inline bfloat16 operator+(bfloat16 lhs, float rhs) {
	return operator+(lhs, bfloat16(rhs));
}

BIT_CAST_CONSTEXPR inline bfloat16 operator-(bfloat16 lhs, float rhs) {
	return operator-(lhs, bfloat16(rhs));
}

BIT_CAST_CONSTEXPR inline bfloat16 operator*(bfloat16 lhs, float rhs) {
	return operator*(lhs, bfloat16(rhs));
}

BIT_CAST_CONSTEXPR inline bfloat16 operator/(bfloat16 lhs, float rhs) {
	return operator/(lhs, bfloat16(rhs));
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - bfloat16 binary arithmetic operators

BIT_CAST_CONSTEXPR inline bfloat16 operator+(float lhs, bfloat16 rhs) {
	return operator+(bfloat16(lhs), rhs);
}

BIT_CAST_CONSTEXPR inline bfloat16 operator-(float lhs, bfloat16 rhs) {
	return operator-(bfloat16(lhs), rhs);
}

BIT_CAST_CONSTEXPR inline bfloat16 operator*(float lhs, bfloat16 rhs) {
	return operator*(bfloat16(lhs), rhs);
}

BIT_CAST_CONSTEXPR inline bfloat16 operator/(float lhs, bfloat16 rhs) {
	return operator/(bfloat16(lhs), rhs);
}

}} // namespace sw::universal
