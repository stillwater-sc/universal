#pragma once
// dfloat_impl.hpp: implementation of an IEEE 754-2008 decimal floating-point number system
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

// Behavioural switches default HERE, beside the code they govern, rather than in the
// dfloat.hpp umbrella: including core.hpp directly would otherwise leave them
// undefined, #if would evaluate them as 0, and the switch would silently flip on that
// path -- the trap #1390 hit with POSIT_ENABLE_LITERALS (#1334, #1436).
#if !defined(DFLOAT_ENABLE_LITERALS)
#define DFLOAT_ENABLE_LITERALS 1
#endif
#if !defined(DFLOAT_THROW_ARITHMETIC_EXCEPTION)
#define DFLOAT_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)
#if !defined(DFLOAT_EXCEPT)
#if DFLOAT_THROW_ARITHMETIC_EXCEPTION
#define DFLOAT_EXCEPT
#else
#define DFLOAT_EXCEPT noexcept
#endif
#endif

#include <universal/internal/blockbinary/to_decimal.hpp>   // to_decimal on the significand: str()
                                                           // and the wide double path need it, and
                                                           // it concatenates rather than streams,
                                                           // so the core can have it (#1334)
#include <cctype>        // std::isspace, std::tolower in assign() and parse()
#include <cstdint>
#include <cstdlib>       // std::strtod in the wide significand path
#include <cstring>
#include <cmath>
#include <limits>        // std::numeric_limits
#include <string>
#include <type_traits>   // std::is_constant_evaluated, std::enable_if
#include <algorithm>

// supporting types and functions
#include <universal/native/ieee754_core.hpp>   // the stream-free half of <universal/native/ieee754.hpp>
#include <universal/number/shared/nan_encoding.hpp>
#include <universal/number/shared/infinite_encoding.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>
// dfloat exception structure
#include <universal/number/dfloat/exceptions.hpp>
// DPD (Densely Packed Decimal) codec
#include <universal/number/dfloat/dpd_codec.hpp>
// blockbinary for encoding storage and significand arithmetic
#include <universal/internal/blockbinary/blockbinary.hpp>
// sw::bit_cast for constexpr -0.0 detection in convert_ieee754
#include <universal/utility/bit_cast.hpp>
#include <universal/utility/decimal_to_binary.hpp>   // convert_to_double: sig * 10^e, rounded once (#2105)
#include <universal/native/constexpr_ldexp.hpp>    // the exact power-of-two scaling of the rounded double
#include <string_view>

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {

///////////////////////////////////////////////////////////////////////////////
// Internal helpers for BID encoding
//
// IEEE 754-2008 decimal format layout:
//   [sign(1)] [combination(5)] [exponent_continuation(w)] [trailing_significand(t)]
//
// Total bits: nbits = 1 + 5 + w + t
// where w = es (exponent continuation bits)
//       t = nbits - 1 - 5 - w
//
// Combination field (5 bits: abcde):
//   ab != 11: exponent MSBs = ab, MSD (most significant digit) = 0cde (0-7)
//   ab == 11 && c != 1: exponent MSBs = cd, MSD = 100e (8 or 9)
//   11110: +/- infinity
//   11111: NaN (quiet or signaling based on trailing significand MSB)
//
// BID encoding: trailing significand stored as binary integer
// DPD encoding: trailing significand stored as densely packed decimal (10-bit declets)

// Compute number of bits needed for a decimal32/64/128 configuration
// decimal32:  ndigits=7,  es=6   -> nbits = 1 + 5 + 6  + 20  = 32
// decimal64:  ndigits=16, es=8   -> nbits = 1 + 5 + 8  + 50  = 64
// decimal128: ndigits=34, es=12  -> nbits = 1 + 5 + 12 + 110 = 128

///////////////////////////////////////////////////////////////////////////////
// power_of_10: constexpr power-of-10 helpers
static constexpr uint64_t _pow10_table[20] = {
	1ull,
	10ull,
	100ull,
	1000ull,
	10000ull,
	100000ull,
	1000000ull,
	10000000ull,
	100000000ull,
	1000000000ull,
	10000000000ull,
	100000000000ull,
	1000000000000ull,
	10000000000000ull,
	100000000000000ull,
	1000000000000000ull,
	10000000000000000ull,
	100000000000000000ull,
	1000000000000000000ull,
	10000000000000000000ull
};

static constexpr uint64_t pow10_64(unsigned n) {
	return _pow10_table[n]; // n >= 20 is undefined: array bounds enforced by compiler in constexpr
}

// count decimal digits of a uint64_t
static constexpr unsigned count_decimal_digits(uint64_t v) {
	if (v == 0) return 1;
	unsigned d = 0;
	while (v > 0) { v /= 10; ++d; }
	return d;
}


// constexpr ceil(log2(10^n)) - bits needed to represent 10^n in binary
// This is the number of trailing significand bits for BID encoding
static constexpr unsigned bid_trailing_bits(unsigned n) {
	// 10^n values and their bit widths
	// We compute ceil(log2(10^n)) = floor(log2(10^n - 1)) + 1
	// Using the identity: ceil(n * log2(10)) where log2(10) ~= 3.321928
	// Approximate with integer arithmetic: ceil(n * 3322 / 1000)
	if (n == 0) return 0;
	return static_cast<unsigned>((static_cast<uint64_t>(n) * 3322u + 999u) / 1000u);
}

// DPD trailing bits: (ndigits-1)/3 declets of 10 bits + remainder
static constexpr unsigned dpd_trailing_bits(unsigned ndigits_minus_1) {
	unsigned full_declets = ndigits_minus_1 / 3;
	unsigned remainder = ndigits_minus_1 % 3;
	unsigned bits = full_declets * 10;
	if (remainder == 1) bits += 4;
	else if (remainder == 2) bits += 7;
	return bits;
}

///////////////////////////////////////////////////////////////////////////////
// dfloat: IEEE 754-2008 decimal floating-point number
//
// Template parameters:
//   ndigits  - number of decimal precision digits (p)
//   es       - exponent continuation bits (w)
//   Encoding - BID or DPD
//   bt       - block type for storage
//
template<unsigned _ndigits, unsigned _es, DecimalEncoding _Encoding = DecimalEncoding::BID, typename bt = std::uint32_t>
class dfloat {
public:
	static constexpr unsigned ndigits  = _ndigits;             // precision in decimal digits (p)
	static constexpr unsigned es       = _es;                  // exponent continuation bits (w)
	static constexpr DecimalEncoding encoding = _Encoding;
	static constexpr unsigned combBits = 5u;                   // combination field bits
	static constexpr unsigned t        = (encoding == DecimalEncoding::BID)
		? bid_trailing_bits(ndigits - 1)
		: dpd_trailing_bits(ndigits - 1);
	static constexpr unsigned nbits    = 1u + combBits + es + t;
	static constexpr int      bias     = (3 << (es - 1)) + static_cast<int>(ndigits) - 2;
	static constexpr int      emax     = (3 << es) - 1 - bias;   // max biased exponent
	static constexpr int      emin     = -bias;                    // min biased exponent

	// Significand arithmetic type: blockbinary with enough bits for any ndigits
	// Signed is required because blockbinary::longdivision() requires it.
	// The sign bit is unused headroom since significands are always >= 0.
	static constexpr unsigned sig_bits = 4 * ndigits + 8;
	using significand_t = blockbinary<sig_bits, bt, BinaryNumberType::Signed>;

	// Wide significand for overflow-free multiplication
	using wide_significand_t = blockbinary<2 * sig_bits, bt, BinaryNumberType::Signed>;

	// Helper: power of 10 returning significand_t
	static constexpr significand_t pow10_s(unsigned n) {
		significand_t result(1);
		significand_t ten(10);
		for (unsigned i = 0; i < n; ++i) result *= ten;
		return result;
	}

	// Helper: count decimal digits of a significand_t
	static constexpr unsigned count_digits_s(const significand_t& v) {
		if (v.iszero()) return 1;
		unsigned count = 0;
		significand_t tmp(v);
		significand_t ten(10);
		while (!tmp.iszero()) { tmp /= ten; ++count; }
		return count;
	}

	// Helper: significand_t to string
	static std::string sig_to_string(const significand_t& v) {
		return to_decimal(v);
	}

	typedef bt BlockType;

	// Encoding storage type: blockbinary with Unsigned encoding
	using encoding_t = blockbinary<nbits, bt, BinaryNumberType::Unsigned>;

	/// trivial constructor
	dfloat() = default;

	dfloat(const dfloat&) = default;
	dfloat(dfloat&&) = default;

	dfloat& operator=(const dfloat&) = default;
	dfloat& operator=(dfloat&&) = default;

	// converting constructors
	constexpr dfloat(const std::string& stringRep) { clear(); assign(stringRep); }

	// specific value constructor
	constexpr dfloat(const SpecificValue code) noexcept {
		clear();
		switch (code) {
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
		case SpecificValue::maxneg:
			maxneg();
			break;
		case SpecificValue::infpos:
			setinf(false);
			break;
		case SpecificValue::infneg:
			setinf(true);
			break;
		case SpecificValue::nar:
		case SpecificValue::qnan:
			setnan(NAN_TYPE_QUIET);
			break;
		case SpecificValue::snan:
			setnan(NAN_TYPE_SIGNALLING);
			break;
		}
	}

	// initializers for native types
	constexpr explicit dfloat(signed char iv)        noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(short iv)              noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(int iv)                noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(long iv)               noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(long long iv)          noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(char iv)               noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(unsigned short iv)     noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(unsigned int iv)       noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(unsigned long iv)      noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(unsigned long long iv) noexcept { clear(); *this = iv; }
	constexpr explicit dfloat(float iv)              noexcept { clear(); *this = iv; }
	// C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
	// carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
	template<stdfloat_type Real>
	explicit constexpr dfloat(Real v) noexcept : dfloat(static_cast<stdfloat_carrier_t<Real>>(v)) {}
	template<stdfloat_type Real>
	constexpr dfloat& operator=(Real v) noexcept { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
	template<stdfloat_type Real> requires stdfloat_convertible<dfloat, Real, false>
	explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
	constexpr explicit dfloat(double iv)             noexcept { clear(); *this = iv; }

	// assignment operators for native types
	constexpr dfloat& operator=(signed char rhs)        noexcept { return convert_signed(rhs); }
	constexpr dfloat& operator=(short rhs)              noexcept { return convert_signed(rhs); }
	constexpr dfloat& operator=(int rhs)                noexcept { return convert_signed(rhs); }
	constexpr dfloat& operator=(long rhs)               noexcept { return convert_signed(rhs); }
	constexpr dfloat& operator=(long long rhs)          noexcept { return convert_signed(rhs); }
	// Plain `char` may be signed or unsigned per platform; route through the
	// signed conversion via integer promotion so dfloat(char(-1)) on signed-char
	// targets yields -1, not UCHAR_MAX.
	constexpr dfloat& operator=(char rhs)               noexcept { return convert_signed(static_cast<int>(rhs)); }
	constexpr dfloat& operator=(unsigned short rhs)     noexcept { return convert_unsigned(rhs); }
	constexpr dfloat& operator=(unsigned int rhs)       noexcept { return convert_unsigned(rhs); }
	constexpr dfloat& operator=(unsigned long rhs)      noexcept { return convert_unsigned(rhs); }
	constexpr dfloat& operator=(unsigned long long rhs) noexcept { return convert_unsigned(rhs); }
	constexpr dfloat& operator=(float rhs)              noexcept { return convert_ieee754(rhs); }
	constexpr dfloat& operator=(double rhs)             noexcept { return convert_ieee754(rhs); }

	// conversion operators
	constexpr explicit operator float()           const noexcept { return float(convert_to_double()); }
	constexpr explicit operator double()          const noexcept { return convert_to_double(); }

#if LONG_DOUBLE_SUPPORT
	constexpr explicit dfloat(long double iv)           noexcept { clear(); *this = iv; }
	constexpr dfloat& operator=(long double rhs)        noexcept { return convert_ieee754(double(rhs)); }
	constexpr explicit operator long double()     const noexcept { return (long double)convert_to_double(); }
#endif

	// prefix operators
	constexpr dfloat operator-() const {
		// IEEE 754 negate flips the sign of every value, zeros included: -(+0) is -0 (#1491)
		dfloat negated(*this);
		negated.setsign(!negated.sign());
		return negated;
	}

	// arithmetic operators
	constexpr dfloat& operator+=(const dfloat& rhs) {
		// unpack both operands
		bool lhs_sign, rhs_sign;
		int lhs_exp, rhs_exp;
		significand_t lhs_sig, rhs_sig;
		unpack(lhs_sign, lhs_exp, lhs_sig);
		rhs.unpack(rhs_sign, rhs_exp, rhs_sig);

		// handle special values
		if (isnan() || rhs.isnan()) { setnan(NAN_TYPE_QUIET); return *this; }
		if (isinf() && rhs.isinf()) {
			if (lhs_sign != rhs_sign) { setnan(NAN_TYPE_QUIET); return *this; } // inf + (-inf) = NaN
			return *this; // same sign inf
		}
		if (isinf()) return *this;
		if (rhs.isinf()) { *this = rhs; return *this; }
		// x + 0 = x; the sum of two zeros is -0 only when both are -0 (IEEE 754 under
		// roundTiesToEven; -0 + +0 used to keep the left operand's -0, #1491)
		if (rhs.iszero()) {
			if (iszero()) setsign(lhs_sign && rhs_sign);
			return *this;
		}
		if (iszero()) { *this = rhs; return *this; }

		// align exponents by scaling the higher-exponent significand UP
		// result exponent = min(lhs_exp, rhs_exp)
		int shift = lhs_exp - rhs_exp;

		// When the smaller operand cannot change the rounded result, return the larger one
		// unchanged -- short-circuit. Unpacked significands are not normalized to ndigits
		// (parse strips trailing zeros into the exponent), so the exponent gap alone does
		// not say that: 51e6 has exponent 6 but only 2 digits, and -88925e0 still changes
		// its sum. The gap between the leading digits decides (#1484). A smaller operand
		// more than ndigits + 1 digits below the larger one is under a tenth of a unit in
		// its last place, and under half a unit of the result's last place even when a
		// subtraction takes the result below a power of ten, so the nearest value is the
		// larger operand, with either sign. Anything closer, such as decimal64 1e16 - 6 =
		// 9999999999999994, goes through the exact sum.
		const int lhs_top = lhs_exp + static_cast<int>(count_digits_s(lhs_sig)) - 1;
		const int rhs_top = rhs_exp + static_cast<int>(count_digits_s(rhs_sig)) - 1;
		const int top_gap = (lhs_top >= rhs_top) ? lhs_top - rhs_top : rhs_top - lhs_top;
		const int n = static_cast<int>(ndigits);
		const int abs_shift = (shift >= 0) ? shift : -shift;
		if (abs_shift >= n && top_gap >= n + 2) {
			if (shift > 0) return *this;       // lhs dominates
			*this = rhs; return *this;         // rhs dominates
		}

		wide_significand_t ten(10);

		int result_exp;
		bool result_sign;
		wide_significand_t abs_sig;

		// Align in the double-width significand: past the shortcut the scaled operand
		// needs up to 2*ndigits + 1 digits and the sum one more, while significand_t
		// holds only about 1.2*ndigits + 2 (#1484: the overflow returned garbage, e.g.
		// decimal64 3.812837151747335e16 - 4304.704077704107 = -1298121021.55). The
		// double width holds about 2.4*ndigits + 4.
		wide_significand_t aligned_lhs, aligned_rhs;
		aligned_lhs.assign(lhs_sig);
		aligned_rhs.assign(rhs_sig);

		if (shift >= 0) {
			result_exp = rhs_exp;
			for (int i = 0; i < shift; ++i) aligned_lhs *= ten;
		}
		else {
			result_exp = lhs_exp;
			for (int i = 0; i < -shift; ++i) aligned_rhs *= ten;
		}

		if (lhs_sign == rhs_sign) {
			abs_sig = aligned_lhs + aligned_rhs;
			result_sign = lhs_sign;
		}
		else {
			if (aligned_lhs >= aligned_rhs) {
				abs_sig = aligned_lhs - aligned_rhs;
				result_sign = lhs_sign;
			}
			else {
				abs_sig = aligned_rhs - aligned_lhs;
				result_sign = rhs_sign;
			}
			// an exact zero sum of opposite signs is +0 under roundTiesToEven (-2 + 2 gave -0, #1491)
			if (abs_sig.iszero()) result_sign = false;
		}

		// reduce to ndigits precision
		normalize_wide_and_pack(result_sign, result_exp, abs_sig);
		return *this;
	}
	constexpr dfloat& operator-=(const dfloat& rhs) {
		// negate rhs including a zero, so -0 - -0 = -0 + +0 = +0 (#1491)
		dfloat neg(rhs);
		neg.setsign(!neg.sign());
		return operator+=(neg);
	}
	constexpr dfloat& operator*=(const dfloat& rhs) {
		bool lhs_sign, rhs_sign;
		int lhs_exp, rhs_exp;
		significand_t lhs_sig, rhs_sig;
		unpack(lhs_sign, lhs_exp, lhs_sig);
		rhs.unpack(rhs_sign, rhs_exp, rhs_sig);

		// handle special values
		if (isnan() || rhs.isnan()) { setnan(NAN_TYPE_QUIET); return *this; }
		if (isinf() || rhs.isinf()) {
			if (iszero() || rhs.iszero()) { setnan(NAN_TYPE_QUIET); return *this; } // 0 * inf = NaN
			setinf(lhs_sign != rhs_sign);
			return *this;
		}
		// a zero product takes the sign of the product (-0 * 2 is -0; this gave +0, #1491)
		if (iszero() || rhs.iszero()) { setzero(); setsign(lhs_sign != rhs_sign); return *this; }

		bool result_sign = (lhs_sign != rhs_sign);
		int result_exp = lhs_exp + rhs_exp;

		// Wide multiplication: urmul returns blockbinary<2*sig_bits>, which holds the
		// exact product; round it to ndigits
		wide_significand_t wide = urmul(lhs_sig, rhs_sig);
		normalize_wide_and_pack(result_sign, result_exp, wide);
		return *this;
	}
	constexpr dfloat& operator/=(const dfloat& rhs) {
		bool lhs_sign, rhs_sign;
		int lhs_exp, rhs_exp;
		significand_t lhs_sig, rhs_sig;
		unpack(lhs_sign, lhs_exp, lhs_sig);
		rhs.unpack(rhs_sign, rhs_exp, rhs_sig);

		// handle special values
		if (isnan() || rhs.isnan()) { setnan(NAN_TYPE_QUIET); return *this; }
		if (isinf() && rhs.isinf()) { setnan(NAN_TYPE_QUIET); return *this; }
		if (rhs.iszero()) {
#if DFLOAT_THROW_ARITHMETIC_EXCEPTION
			// Throw is ill-formed in a constant expression; gate so callers
			// using DFLOAT_THROW_ARITHMETIC_EXCEPTION=0 can still divide
			// inside constexpr (returns NaN/+/-inf as IEEE 754-2008 mandates).
			if (!std::is_constant_evaluated()) {
				throw dfloat_divide_by_zero();
			}
			if (iszero()) { setnan(NAN_TYPE_QUIET); return *this; } // 0/0
			setinf(lhs_sign != rhs_sign);
			return *this;
#else
			if (iszero()) { setnan(NAN_TYPE_QUIET); return *this; } // 0/0
			setinf(lhs_sign != rhs_sign);
			return *this;
#endif
		}
		// a zero quotient takes the sign of the quotient (0 / -2 is -0; this gave +0, #1491)
		if (iszero()) { setzero(); setsign(lhs_sign != rhs_sign); return *this; }
		if (isinf()) { setsign(lhs_sign != rhs_sign); return *this; }

		bool result_sign = (lhs_sign != rhs_sign);
		int result_exp = lhs_exp - rhs_exp;

		// Long division, one quotient digit per step, in the double-width significand.
		// ndigits steps accumulate about lhs_sig * 10^ndigits / rhs_sig, up to
		// 2*ndigits digits, which overflowed significand_t for a short divisor
		// (#1484: decimal32 1234567 / 1 gave 8664.995).
		wide_significand_t remainder, divisor, quotient(0), ten(10);
		remainder.assign(lhs_sig);
		divisor.assign(rhs_sig);
		for (unsigned i = 0; i < ndigits; ++i) {
			remainder *= ten;
			quotient = quotient * ten + remainder / divisor;
			remainder = remainder % divisor;
		}
		result_exp -= static_cast<int>(ndigits);

		// When the dividend's significand is the smaller one, those steps leave fewer
		// than ndigits digits (#1484: decimal32 1 / 1234567 gave 8e-7, not 8.100005e-7).
		// An inexact quotient continues to ndigits + 1 digits, a guard digit for the
		// rounding, and the remainder is the sticky part; an exact one keeps the digits
		// it has, as before.
		unsigned qdigits = 0;
		{
			wide_significand_t tmp(quotient);
			while (!tmp.iszero()) { tmp /= ten; ++qdigits; }
		}
		while (qdigits < ndigits + 1 && !remainder.iszero()) {
			remainder *= ten;
			quotient = quotient * ten + remainder / divisor;
			remainder = remainder % divisor;
			--result_exp;
			++qdigits;
		}

		normalize_wide_and_pack(result_sign, result_exp, quotient, !remainder.iszero());
		return *this;
	}

	// unary operators: advance to next/previous representable value
	constexpr dfloat& operator++() {
		if (isnan() || isinf()) return *this;
		if (iszero()) { *this = dfloat(SpecificValue::minpos); return *this; }
		bool s; int exp; significand_t sig;
		unpack(s, exp, sig);
		// Normalize significand to exactly ndigits decimal digits
		// so that incrementing by 1 gives the true next representable value.
		significand_t lo_bound = pow10_s(ndigits - 1);
		significand_t hi_bound = pow10_s(ndigits);
		while (sig < lo_bound && exp > emin) {
			sig *= significand_t(10);
			--exp;
		}
		if (s) {
			// Negative: next = closer to zero = decrement magnitude; -minpos steps to -0
			sig -= significand_t(1);
			if (sig.iszero()) { setzero(); setsign(true); return *this; }
			// below lo_bound borrow a decade, except at emin, where the subnormal coefficient stays
			if (sig < lo_bound && exp > emin) {
				sig = hi_bound - significand_t(1);
				--exp;
				if (exp < emin) { setzero(); return *this; }
			}
		} else {
			// Positive: next = increment significand
			sig += significand_t(1);
			if (sig >= hi_bound) {
				sig = lo_bound;
				++exp;
				if (exp > emax) { setinf(false); return *this; }
			}
		}
		pack(s, exp, sig);
		return *this;
	}
	constexpr dfloat operator++(int) {
		dfloat tmp(*this);
		operator++();
		return tmp;
	}
	constexpr dfloat& operator--() {
		if (isnan() || isinf()) return *this;
		if (iszero()) { *this = dfloat(SpecificValue::minneg); return *this; }
		bool s; int exp; significand_t sig;
		unpack(s, exp, sig);
		// Normalize significand to exactly ndigits decimal digits
		significand_t lo_bound = pow10_s(ndigits - 1);
		significand_t hi_bound = pow10_s(ndigits);
		while (sig < lo_bound && exp > emin) {
			sig *= significand_t(10);
			--exp;
		}
		if (s) {
			// Negative: previous = farther from zero = increment magnitude
			sig += significand_t(1);
			if (sig >= hi_bound) {
				sig = lo_bound;
				++exp;
				if (exp > emax) { setinf(true); return *this; }
			}
		} else {
			// Positive: previous = decrement significand
			sig -= significand_t(1);
			if (sig.iszero()) { setzero(); return *this; }
			// below lo_bound borrow a decade, except at emin, where the subnormal coefficient stays
			if (sig < lo_bound && exp > emin) {
				sig = hi_bound - significand_t(1);
				--exp;
				if (exp < emin) { setzero(); return *this; }
			}
		}
		pack(s, exp, sig);
		return *this;
	}
	constexpr dfloat operator--(int) {
		dfloat tmp(*this);
		operator--();
		return tmp;
	}

	// modifiers
	constexpr void clear() noexcept {
		_encoding.clear();
	}
	constexpr void setzero() noexcept { clear(); }

	constexpr void setinf(bool negative = true) noexcept {
		clear();
		// combination field = 11110 -> bits: sign | 11110 | 0...0
		// set sign
		setbit(nbits - 1, negative);
		// set combination field bits to 11110
		unsigned combStart = nbits - 2; // MSB of combination
		setbit(combStart,     true);   // a = 1
		setbit(combStart - 1, true);   // b = 1
		setbit(combStart - 2, true);   // c = 1
		setbit(combStart - 3, true);   // d = 1
		setbit(combStart - 4, false);  // e = 0
	}

	constexpr void setnan(int NaNType = NAN_TYPE_SIGNALLING) noexcept {
		clear();
		// combination field = 11111
		unsigned combStart = nbits - 2;
		setbit(combStart,     true);
		setbit(combStart - 1, true);
		setbit(combStart - 2, true);
		setbit(combStart - 3, true);
		setbit(combStart - 4, true);
		if (NaNType == NAN_TYPE_QUIET) {
			// set MSB of trailing significand for quiet NaN
			if (t > 0) setbit(t - 1, true);
		}
	}

	constexpr void setsign(bool negative = true) noexcept {
		setbit(nbits - 1, negative);
	}

	// use un-interpreted raw bits to set the value of the dfloat
	constexpr void setbits(uint64_t value) noexcept {
		_encoding.setbits(value);
	}

	// create specific number system values of interest
	constexpr dfloat& maxpos() noexcept {
		clear();
		significand_t max_sig = pow10_s(ndigits) - significand_t(1);
		pack(false, emax, max_sig);
		return *this;
	}
	constexpr dfloat& minpos() noexcept {
		clear();
		pack(false, emin, significand_t(1));
		return *this;
	}
	constexpr dfloat& zero() noexcept {
		clear();
		return *this;
	}
	constexpr dfloat& minneg() noexcept {
		clear();
		pack(true, emin, significand_t(1));
		return *this;
	}
	constexpr dfloat& maxneg() noexcept {
		clear();
		significand_t max_sig = pow10_s(ndigits) - significand_t(1);
		pack(true, emax, max_sig);
		return *this;
	}

	// sig * 10^exponent, rounded once to ndigits (numeric_limits builds epsilon() and min() with it)
	constexpr dfloat& assign_decimal(bool negative, uint64_t sig, int exponent) noexcept {
		clear();
		if (sig == 0) { if (negative) setsign(true); return *this; }
		int_significand_t s;
		s.setbits(sig);
		round_and_pack(negative, exponent, s, false);
		strip_trailing_zeros();
		return *this;
	}

	dfloat& assign(const std::string& txt) {
		clear();
		if (txt.empty()) return *this;

		// Skip leading whitespace
		size_t pos = 0;
		while (pos < txt.size() && std::isspace(static_cast<unsigned char>(txt[pos]))) ++pos;
		if (pos >= txt.size()) return *this;

		// Check for sign
		bool negative = false;
		if (txt[pos] == '-') { negative = true; ++pos; }
		else if (txt[pos] == '+') { ++pos; }

		// Check for special values (case-insensitive)
		std::string rest = txt.substr(pos);
		if (rest.size() >= 3) {
			char c0 = static_cast<char>(std::tolower(static_cast<unsigned char>(rest[0])));
			char c1 = static_cast<char>(std::tolower(static_cast<unsigned char>(rest[1])));
			char c2 = static_cast<char>(std::tolower(static_cast<unsigned char>(rest[2])));
			if (c0 == 'i' && c1 == 'n' && c2 == 'f') { setinf(negative); return *this; }
			if (c0 == 'n' && c1 == 'a' && c2 == 'n') { setnan(NAN_TYPE_QUIET); return *this; }
		}

		// Parse decimal digits, collecting significand and tracking decimal point
		// Input forms: "123", "123.456", ".456", "123.", "123.456e-78", "123e5"
		significand_t sig(0);
		significand_t ten(10);
		unsigned digit_count = 0;
		int decimal_exponent = 0;
		bool seen_dot = false;
		int frac_digits = 0;

		// Parse integer and fractional parts, keeping value = sig * 10^(decimal_exponent -
		// frac_digits), where frac_digits counts the fraction digits appended to sig.
		// Leading zeros are not significant: they take no digit of precision, and after
		// the point they only set the scale. Both used to be counted wrong (#1485):
		// leading zeros filled the ndigits slots ("0000000123" read as 0 in decimal32,
		// and "0.0001234567" as 1.23e-8), and dropped fraction digits still moved the
		// exponent ("1.23456789" read as 0.01234567).
		// sig keeps one guard digit past the precision and any nonzero digit after it sets
		// sticky, so the value rounds to nearest, ties to even (#1487). A digit dropped
		// from the integer part scales the value up; one dropped from the fraction does not.
		bool sticky = false;
		while (pos < txt.size()) {
			char ch = txt[pos];
			if (ch == '.') {
				if (seen_dot) break; // second dot ends parsing
				seen_dot = true;
				++pos;
				continue;
			}
			if (ch >= '0' && ch <= '9') {
				const bool leading_zero = (ch == '0' && digit_count == 0);
				if (leading_zero) {
					if (seen_dot) frac_digits++;
				}
				else if (digit_count < ndigits + 1) {
					sig = sig * ten + significand_t(static_cast<long long>(ch - '0'));
					digit_count++;
					if (seen_dot) frac_digits++;
				}
				else {
					if (ch != '0') sticky = true;
					if (!seen_dot) decimal_exponent++;
				}
				++pos;
				continue;
			}
			break; // non-digit, non-dot ends the mantissa
		}

		// The significand represents: sig * 10^(-frac_digits)
		// So the base exponent before any explicit exponent is -frac_digits
		decimal_exponent -= frac_digits;

		// Parse optional exponent: e/E followed by optional sign and digits
		if (pos < txt.size() && (txt[pos] == 'e' || txt[pos] == 'E')) {
			++pos;
			bool exp_neg = false;
			if (pos < txt.size() && txt[pos] == '-') { exp_neg = true; ++pos; }
			else if (pos < txt.size() && txt[pos] == '+') { ++pos; }

			// The accumulation stops past this type's whole exponent span plus every digit the
			// mantissa can shift, so it never overflows (undefined behaviour). A fixed 10^8 cap
			// (#1489) lay inside dfloat<7,27>'s range, emax 201326586: "1e150000000" read as
			// 1e100000000 (#2204)
			const long long exp_cap = static_cast<long long>(emax) - emin + ndigits + static_cast<long long>(txt.size()) + 2;
			long long exp_val = 0;
			while (pos < txt.size() && txt[pos] >= '0' && txt[pos] <= '9') {
				if (exp_val <= exp_cap) exp_val = exp_val * 10 + (txt[pos] - '0');
				++pos;
			}
			// clamped to a scale past both ends of the range, so a value out of range stays out of
			// range: emax and emin are the scales of the last digit, so 10^(emax + ndigits) is above
			// maxpos whatever the significand, and sig 10^e < 10^(e + digit_count) is below half the
			// smallest subnormal, 10^emin, from e = emin - digit_count - 1; normalize_and_pack takes
			// the scale in int
			long long e = static_cast<long long>(decimal_exponent) + (exp_neg ? -exp_val : exp_val);
			const long long hi = static_cast<long long>(emax) + ndigits;
			const long long lo = static_cast<long long>(emin) - static_cast<long long>(digit_count) - 2;
			if (e > hi) e = hi;
			if (e < lo) e = lo;
			decimal_exponent = static_cast<int>(e);
		}

		// Remove trailing zeros from significand (normalize). Stripping the guard digit
		// when it is 0 is safe even with sticky set: the dropped part is then under half a
		// unit, and rounds down.
		while (!sig.iszero() && digit_count > 1) {
			significand_t remainder = sig % ten;
			if (!remainder.iszero()) break;
			sig /= ten;
			decimal_exponent++;
			digit_count--;
		}

		if (sig.iszero()) {
			setzero();
			if (negative) setsign(true);
			return *this;
		}

		normalize_and_pack(negative, decimal_exponent, sig, sticky);
		return *this;
	}

	// selectors
	constexpr bool sign() const noexcept {
		return getbit(nbits - 1);
	}

	constexpr bool iszero() const noexcept {
		bool s;
		int exponent;
		significand_t significand;
		unpack(s, exponent, significand);
		return !isinf() && !isnan() && significand.iszero();
	}

	constexpr bool isone() const noexcept {
		bool s; int e; significand_t sig;
		unpack(s, e, sig);
		return !s && (sig == significand_t(1)) && (e == 0);
	}

	constexpr bool ispos() const noexcept { return !sign(); }
	constexpr bool isneg() const noexcept { return sign(); }

	constexpr bool isinf() const noexcept {
		// combination field == 11110
		unsigned combStart = nbits - 2;
		return getbit(combStart) && getbit(combStart - 1) &&
		       getbit(combStart - 2) && getbit(combStart - 3) &&
		       !getbit(combStart - 4);
	}

	constexpr bool isnan() const noexcept {
		// combination field == 11111
		unsigned combStart = nbits - 2;
		return getbit(combStart) && getbit(combStart - 1) &&
		       getbit(combStart - 2) && getbit(combStart - 3) &&
		       getbit(combStart - 4);
	}

	constexpr bool isnan(int NaNType) const noexcept {
		if (!isnan()) return false;
		if (NaNType == NAN_TYPE_QUIET) {
			return (t > 0) ? getbit(t - 1) : true;
		}
		else {
			return (t > 0) ? !getbit(t - 1) : true;
		}
	}

	constexpr int scale() const noexcept {
		if (iszero() || isinf() || isnan()) return 0;
		bool s; int e; significand_t sig;
		unpack(s, e, sig);
		// scale in powers of 10
		return e + static_cast<int>(count_digits_s(sig)) - 1;
	}

	// Format modes for str()
	enum class FmtMode { automatic, fixed, scientific };

	// convert to string
	// precision: number of significant digits (0 = ndigits)
	// mode: automatic (default), fixed, or scientific
	std::string str(size_t precision = 0, FmtMode mode = FmtMode::automatic) const {
		if (isnan()) return std::string("nan");
		if (isinf()) return sign() ? std::string("-inf") : std::string("inf");
		if (iszero()) return sign() ? std::string("-0") : std::string("0");

		bool s; int e; significand_t sig;
		unpack(s, e, sig);

		// value = (-1)^s * sig * 10^e
		std::string digits = sig_to_string(sig);
		int num_digits = static_cast<int>(digits.size());
		int decimal_pos = num_digits + e; // position of decimal point from left

		// Determine effective precision (number of significant digits to show)
		size_t prec = (precision > 0) ? precision : static_cast<size_t>(ndigits);
		// Round to the requested precision, to nearest with ties to even (#1487: this
		// truncated, so std::scientific with std::setprecision(3) printed 2/3 as 6.66e-1)
		if (digits.size() > prec) {
			const char round_digit = digits[prec];
			const bool sticky = digits.find_first_not_of('0', prec + 1) != std::string::npos;
			digits.resize(prec);
			const bool odd = ((digits.back() - '0') & 1) != 0;
			if (round_digit > '5' || (round_digit == '5' && (sticky || odd))) {
				size_t i = prec;
				while (i > 0 && digits[i - 1] == '9') { digits[i - 1] = '0'; --i; }
				if (i > 0) {
					++digits[i - 1];
				}
				else {
					// 99...9 rounds up to 100...0: one more integer digit
					digits.insert(digits.begin(), '1');
					digits.pop_back();
					++decimal_pos;
				}
			}
		}
		num_digits = static_cast<int>(digits.size());

		// Determine format mode
		// automatic: use scientific when the exponent would produce more than
		//            ndigits leading/trailing zeros, otherwise use fixed
		if (mode == FmtMode::automatic) {
			if (decimal_pos > static_cast<int>(ndigits) || decimal_pos < -static_cast<int>(ndigits / 2)) {
				mode = FmtMode::scientific;
			}
			else {
				mode = FmtMode::fixed;
			}
		}

		std::string result;
		if (s) result = "-";

		if (mode == FmtMode::scientific) {
			// Scientific notation: d.ddd...e+/-NNN
			result += digits[0];
			if (num_digits > 1) {
				result += '.';
				result += digits.substr(1);
			}
			// exponent = decimal_pos - 1 (since we placed decimal after first digit)
			int sci_exp = decimal_pos - 1;
			result += 'e';
			if (sci_exp >= 0) {
				result += '+';
			}
			result += std::to_string(sci_exp);
		}
		else {
			// Fixed notation
			if (decimal_pos <= 0) {
				// value < 1: 0.000...digits
				result += "0.";
				for (int i = 0; i < -decimal_pos; ++i) result += '0';
				result += digits;
			}
			else if (decimal_pos >= num_digits) {
				// integer value
				result += digits;
				for (int i = 0; i < decimal_pos - num_digits; ++i) result += '0';
				result += ".0";
			}
			else {
				// mixed: some digits before and after decimal
				result += digits.substr(0, static_cast<size_t>(decimal_pos));
				result += '.';
				result += digits.substr(static_cast<size_t>(decimal_pos));
			}
		}

		return result;
	}

	///////////////////////////////////////////////////////////////////
	// Bit access (public for free functions like to_binary, color_print)
	constexpr bool getbit(unsigned pos) const noexcept {
		if (pos >= nbits) return false;
		return _encoding.at(pos);
	}

	///////////////////////////////////////////////////////////////////
	// Unpacking / Packing helpers (public for testing)

	// Unpack the dfloat into sign, unbiased exponent, and significand integer
	constexpr void unpack(bool& s, int& exponent, significand_t& significand) const noexcept {
		s = sign();
		if (isinf() || isnan()) { exponent = 0; significand = 0; return; }

		// Extract combination field (5 bits)
		unsigned combStart = nbits - 2;
		bool a = getbit(combStart);
		bool b = getbit(combStart - 1);
		bool c = getbit(combStart - 2);
		bool d = getbit(combStart - 3);
		bool e_bit = getbit(combStart - 4);

		unsigned exp_msbs;
		unsigned msd; // most significant digit

		if (!(a && b)) {
			// ab != 11: exp MSBs = ab, MSD = 0cde
			exp_msbs = (a ? 2u : 0u) + (b ? 1u : 0u);
			msd = (c ? 4u : 0u) + (d ? 2u : 0u) + (e_bit ? 1u : 0u);
		}
		else {
			// ab == 11, c determines large digit vs special
			// cd are exp MSBs, MSD = 100e (digit 8 or 9)
			exp_msbs = (c ? 2u : 0u) + (d ? 1u : 0u);
			msd = 8u + (e_bit ? 1u : 0u);
		}

		// Extract exponent continuation (es bits after combination field)
		unsigned exp_cont = 0;
		unsigned bitpos = nbits - 1 - 1 - combBits; // first bit of exponent continuation
		for (unsigned i = 0; i < es; ++i) {
			if (getbit(bitpos - i)) {
				exp_cont |= (1u << (es - 1 - i));
			}
		}

		unsigned biased_exp = (exp_msbs << es) | exp_cont;
		exponent = static_cast<int>(biased_exp) - bias;

		// Extract trailing significand (t bits) using blockbinary
		if constexpr (encoding == DecimalEncoding::BID) {
			// Read trailing bits directly from encoding into a significand_t
			significand_t trailing(0);
			for (unsigned i = 0; i < t; ++i) {
				if (getbit(i)) trailing.setbit(i, true);
			}
			significand = significand_t(static_cast<long long>(msd)) * pow10_s(ndigits - 1) + trailing;
		}
		else {
			// DPD: decode declets from trailing bits
			significand = dpd_decode_trailing_wide(msd);
		}
		if (significand.iszero()) exponent = 0;
	}

	// The correctly rounded square root of a finite value > 0 (#1725; the special values are
	// settled by sqrt() in math/functions/sqrt.hpp).  The value is S 10^q; scaled by 10^t with
	// t >= 0 and q - t even, sqrt(S 10^(q - t)) = sqrt(S 10^t) 10^((q - t)/2), and t is chosen so
	// that S 10^t has at least 2 ndigits + 1 digits: its floor root F then has ndigits + 1
	// or more, a guard digit for the rounding.  F comes from the restoring integer square root,
	// exact, and the remainder S 10^t - F^2 is the sticky part, so round_and_pack rounds the
	// true root once, to nearest, ties to even.  S 10^t has at most 2 ndigits + 2 digits,
	// within the 8 ndigits + 15 value bits of wide_significand_t.  An exact root is given the
	// preferred exponent floor(q/2) of IEEE 754-2008.
	constexpr dfloat square_root() const noexcept {
		bool s{ false };
		int q{ 0 };
		significand_t S;
		unpack(s, q, S);
		if (S.iszero()) return *this;                            // a zero-valued encoding (a DPD non-canonical declet)
		const wide_significand_t ten(10);
		wide_significand_t M;
		M.assign(S);
		int digits = 0;
		{
			wide_significand_t tmp(M);
			while (!tmp.iszero()) { tmp /= ten; ++digits; }
		}
		int t = 0;
		while (digits + t < static_cast<int>(2 * ndigits + 1) || ((q - t) & 1)) { M *= ten; ++t; }
		// restoring square root: two bits of M per step
		wide_significand_t F(0), bit(0), rem(M);
		int top = static_cast<int>(2 * sig_bits) - 2;            // the sign bit stays clear
		while (top >= 0 && !rem.test(static_cast<unsigned>(top))) --top;
		bit.setbit(static_cast<unsigned>(top) & ~1u);
		while (!bit.iszero()) {
			const wide_significand_t trial = F + bit;
			if (rem >= trial) {
				rem -= trial;
				F >>= 1;
				F += bit;
			}
			else {
				F >>= 1;
			}
			bit >>= 2;
		}
		int e = (q - t) / 2;
		if (rem.iszero()) {
			// an exact root takes the preferred exponent of IEEE 754-2008, floor(q/2): the
			// trailing zeros the scaling introduced come off, so sqrt(144) is 12, not 12.00000
			const int preferred = (q >= 0) ? q / 2 : -((1 - q) / 2);
			while (e < preferred && (F % ten).iszero()) { F /= ten; ++e; }
		}
		dfloat r;
		r.normalize_wide_and_pack(false, e, F, !rem.iszero());
		return r;
	}

	// Round s * significand * 10^exponent to ndigits, to nearest, ties to even, and take that
	// value; sticky says the exact value exceeds significand * 10^exponent by a nonzero amount
	// below its last digit.  For the math library's decimal kernels (#2166), which keep a guard
	// digit past ndigits, so the digit that decides the rounding is among the dropped ones.
	constexpr dfloat& round_to_nearest(bool s, int exponent, const wide_significand_t& significand, bool sticky) noexcept {
		round_and_pack(s, exponent, significand, sticky);
		return *this;
	}

protected:
	encoding_t _encoding;

	///////////////////////////////////////////////////////////////////
	// Bit manipulation helpers
	constexpr void setbit(unsigned pos, bool value) noexcept {
		if (pos >= nbits) return;
		_encoding.setbit(pos, value);
	}

	///////////////////////////////////////////////////////////////////
	// Pack sign, unbiased exponent, and significand into the dfloat encoding
	constexpr void pack(bool s, int exponent, const significand_t& significand) noexcept {
		clear();
		if (significand.iszero()) return; // zero

		// Determine MSD and trailing
		significand_t msd_val = significand / pow10_s(ndigits - 1);
		unsigned msd = static_cast<unsigned>(static_cast<long long>(msd_val));

		unsigned biased_exp = static_cast<unsigned>(exponent + bias);

		// Encode sign
		setbit(nbits - 1, s);

		// Encode combination field
		unsigned exp_msbs = (biased_exp >> es) & 0x3u;
		unsigned combStart = nbits - 2;

		if (msd < 8) {
			setbit(combStart,     (exp_msbs >> 1) & 1);
			setbit(combStart - 1, exp_msbs & 1);
			setbit(combStart - 2, (msd >> 2) & 1);
			setbit(combStart - 3, (msd >> 1) & 1);
			setbit(combStart - 4, msd & 1);
		}
		else {
			setbit(combStart,     true);
			setbit(combStart - 1, true);
			setbit(combStart - 2, (exp_msbs >> 1) & 1);
			setbit(combStart - 3, exp_msbs & 1);
			setbit(combStart - 4, msd & 1);
		}

		// Encode exponent continuation (es bits)
		unsigned exp_cont = biased_exp & ((1u << es) - 1u);
		unsigned bitpos = nbits - 1 - 1 - combBits;
		for (unsigned i = 0; i < es; ++i) {
			setbit(bitpos - i, (exp_cont >> (es - 1 - i)) & 1);
		}

		// Encode trailing significand (t bits)
		if constexpr (encoding == DecimalEncoding::BID) {
			significand_t trailing = significand % pow10_s(ndigits - 1);
			// Extract bits from blockbinary significand_t and write into encoding
			for (unsigned i = 0; i < t; ++i) {
				setbit(i, trailing.at(i));
			}
		}
		else {
			// DPD encoding: encode and write declets directly into bits
			dpd_encode_trailing_wide(significand);
		}
	}

	///////////////////////////////////////////////////////////////////
	// Round a significand to ndigits, to nearest with ties to even, and pack it. This is
	// IEEE 754 roundTiesToEven, the round_to_nearest that numeric_limits declares (#1487;
	// the arithmetic used to truncate), with IEEE's treatment of the range limits:
	// - underflow is gradual: a value below 10^emin keeps the digits it has at exponent
	//   emin, rounded there, and becomes 0 only when it rounds to 0 (15e-102 is 2e-101
	//   in decimal32; it used to flush to 0);
	// - a value above emax is folded down: a short significand takes trailing zeros
	//   while it has room (decimal32 1e91 is 10e90), and only what still does not fit
	//   saturates to inf (1e91 used to be inf).
	// The digits dropped for precision and for underflow go in one rounding step, so
	// nothing is rounded twice. sticky says the exact value exceeds
	// significand * 10^exponent by a nonzero amount below its last digit; callers that
	// can lose information keep at least one guard digit past ndigits, so the digit that
	// decides the rounding is always among the dropped ones.
	template<typename Sig>
	constexpr void round_and_pack(bool s, int exponent, Sig significand, bool sticky) noexcept {
		if (significand.iszero()) { setzero(); if (s) setsign(true); return; }
		const Sig ten(10);
		auto count_digits = [&ten](const Sig& v) {
			unsigned d = 0;
			Sig tmp(v);
			while (!tmp.iszero()) { tmp /= ten; ++d; }
			return d;
		};
		unsigned digits = count_digits(significand);

		// digits to drop: those past ndigits, or more if the exponent would fall below emin
		long long drop = (digits > ndigits) ? static_cast<long long>(digits - ndigits) : 0;
		if (static_cast<long long>(exponent) + drop < emin) drop = static_cast<long long>(emin) - exponent;
		if (drop > static_cast<long long>(digits)) {
			// the whole value is below a tenth of a unit at emin: it rounds to 0
			setzero();
			if (s) setsign(true);
			return;
		}
		if (drop > 0) {
			unsigned round_digit = 0;   // the most significant dropped digit
			for (long long i = 0; i < drop; ++i) {
				sticky = sticky || (round_digit != 0);
				round_digit = static_cast<unsigned>(static_cast<long long>(significand % ten));
				significand /= ten;
			}
			exponent += static_cast<int>(drop);
			const bool odd = significand.at(0);
			if (round_digit > 5 || (round_digit == 5 && (sticky || odd))) {
				significand += Sig(1);
				// 99...9 + 1 can carry past ndigits; the digit that drops is then a 0
				if (count_digits(significand) > ndigits) { significand /= ten; ++exponent; }
			}
			if (significand.iszero()) { setzero(); if (s) setsign(true); return; }
		}

		// fold down: trailing zeros bring the exponent back to emax while there is room
		if (exponent > emax) {
			unsigned d = count_digits(significand);
			while (exponent > emax && d < ndigits) { significand *= ten; --exponent; ++d; }
			if (exponent > emax) { setinf(s); return; }
		}

		significand_t narrow;
		narrow.assign(significand);
		pack(s, exponent, narrow);
	}

	// Round significand to ndigits and pack
	constexpr void normalize_and_pack(bool s, int exponent, significand_t significand, bool sticky = false) noexcept {
		round_and_pack(s, exponent, significand, sticky);
	}

	// Round a double-width significand to ndigits, then pack it
	constexpr void normalize_wide_and_pack(bool s, int exponent, wide_significand_t significand,
	                                       bool sticky = false) noexcept {
		round_and_pack(s, exponent, significand, sticky);
	}

	///////////////////////////////////////////////////////////////////
	// DPD encode/decode helpers (unified for all widths)

	// DPD decode: read declets directly from encoding bits
	constexpr significand_t dpd_decode_trailing_wide(unsigned msd) const noexcept {
		significand_t result(0);
		significand_t multiplier(1);
		significand_t thousand(1000);
		unsigned remaining = ndigits - 1;
		unsigned bit_offset = 0;

		while (remaining >= 3) {
			// Read 10-bit declet from bit_offset
			uint16_t declet = 0;
			for (unsigned b = 0; b < 10; ++b) {
				if (getbit(bit_offset + b)) declet |= static_cast<uint16_t>(1u << b);
			}
			unsigned value = dpd_decode(declet);
			result += significand_t(static_cast<long long>(value)) * multiplier;
			multiplier *= thousand;
			bit_offset += 10;
			remaining -= 3;
		}

		// One or two digits are left when (ndigits - 1) % 3 != 0; dpd_trailing_bits()
		// gives them the top 4 or 7 trailing bits (#1482: they were never read or written)
		if (remaining > 0) {
			const unsigned width = (remaining == 1) ? 4u : 7u;
			uint16_t bits = 0;
			for (unsigned b = 0; b < width; ++b) {
				if (getbit(bit_offset + b)) bits |= static_cast<uint16_t>(1u << b);
			}
			const unsigned value = (remaining == 1) ? dpd_decode(bits) % 10 : dpd_decode_2digits(bits);
			result += significand_t(static_cast<long long>(value)) * multiplier;
		}

		return significand_t(static_cast<long long>(msd)) * pow10_s(ndigits - 1) + result;
	}

	// DPD encode: write declets directly into encoding bits
	constexpr void dpd_encode_trailing_wide(const significand_t& significand) noexcept {
		significand_t msd_factor = pow10_s(ndigits - 1);
		significand_t trailing_val = significand % msd_factor;
		significand_t thousand(1000);
		unsigned remaining = ndigits - 1;
		unsigned bit_offset = 0;

		while (remaining >= 3) {
			significand_t group_bb = trailing_val % thousand;
			unsigned group = static_cast<unsigned>(static_cast<long long>(group_bb));
			trailing_val /= thousand;
			uint16_t declet = dpd_encode(group);
			for (unsigned b = 0; b < 10; ++b) {
				setbit(bit_offset + b, (declet >> b) & 1);
			}
			bit_offset += 10;
			remaining -= 3;
		}

		// the one or two leftover digits: a lone digit in 4 bits (DPD and BCD coincide
		// there), a pair as a 7-bit DPD group
		if (remaining > 0) {
			const unsigned value = static_cast<unsigned>(static_cast<long long>(trailing_val));
			const unsigned width = (remaining == 1) ? 4u : 7u;
			const uint16_t bits = (remaining == 1) ? dpd_encode(value % 10) : dpd_encode_2digits(value);
			for (unsigned b = 0; b < width; ++b) {
				setbit(bit_offset + b, (bits >> b) & 1);
			}
		}
	}

	///////////////////////////////////////////////////////////////////
	// Conversion helpers

	// Convert native IEEE-754 double to dfloat, rounded once (#2105)
	//
	// A finite double is m * 2^E exactly. Its decimal value is the integer m * 2^E (E >= 0) or
	// m * 5^-E * 10^E (E < 0), formed exactly in a blockbinary wide enough for that E, cut to
	// ndigits + 3 digits with the rest folded into a sticky bit, and rounded once to nearest,
	// ties to even, by round_and_pack. It used to scale the double by repeated / 10 and * 10,
	// which added rounding error and cost up to ~324 iterations: decimal128(1e-5) printed
	// 0.000010000000000000002, and only the leading 17 digits were ever formed.
	// NaN, inf and -0.0 keep their meaning. Constexpr-safe: the fields of the double come from
	// sw::bit_cast, or from exact power-of-two scaling where bit_cast is not constexpr.
	constexpr dfloat& convert_ieee754(double rhs) noexcept {
		// NaN: only value where x != x
		if (rhs != rhs) {
			setnan(NAN_TYPE_QUIET);
			return *this;
		}
		constexpr double dbl_max = std::numeric_limits<double>::max();
		if (rhs > dbl_max) { setinf(false); return *this; }
		if (rhs < -dbl_max) { setinf(true); return *this; }
		if (rhs == 0.0) {
			setzero();
			// -0.0 keeps its sign; without a constexpr bit_cast a constant-evaluated call cannot see it
			if constexpr (sw::is_bit_cast_constexpr_v) {
				if ((sw::bit_cast<uint64_t>(rhs) >> 63) != 0u) setsign(true);
			}
			else {
				if (!std::is_constant_evaluated()) {
					if (std::signbit(rhs)) setsign(true);
				}
			}
			return *this;
		}

		const bool negative = (rhs < 0);
		const double abs_val = negative ? -rhs : rhs;
		uint64_t m = 0;
		int E = 0;
		if (std::is_constant_evaluated() && !sw::is_bit_cast_constexpr_v) {
			// exact: every step multiplies an integer-valued or dyadic double by 2 or 1/2
			double v = abs_val;
			constexpr double two52 = 4503599627370496.0, two53 = 9007199254740992.0;
			while (v >= two53) { v *= 0.5; ++E; }
			while (v < two52 && E > -1074) { v *= 2.0; --E; }
			m = static_cast<uint64_t>(v);
		}
		else {
			const uint64_t bits = sw::bit_cast<uint64_t>(abs_val);
			const uint64_t rawExp  = (bits >> 52) & 0x7FFu;
			const uint64_t rawFrac = bits & ((uint64_t(1) << 52) - 1u);
			m = (rawExp == 0) ? rawFrac : ((uint64_t(1) << 52) | rawFrac);
			E = (rawExp == 0) ? -1074 : static_cast<int>(rawExp) - 1075;
		}
		// the narrowest register that holds m * 2^E or m * 5^-E, with a sign bit to spare
		if (E >= -80 && E <= 190)      assign_binary_exact<256>(negative, m, E);
		else if (E >= -410 && E <= 960) assign_binary_exact<1024>(negative, m, E);
		else                            assign_binary_exact<2624>(negative, m, E);
		return *this;
	}

	// m * 2^E, rounded once to ndigits
	template<unsigned B>
	constexpr void assign_binary_exact(bool negative, uint64_t m, int E) noexcept {
		using Big = blockbinary<B, bt, BinaryNumberType::Signed>;
		auto power = [](unsigned base_value, unsigned k) {
			Big p(1), base(static_cast<long long>(base_value));
			while (k != 0) {
				if (k & 1u) p *= base;
				k >>= 1;
				if (k != 0) base *= base;
			}
			return p;
		};
		Big N;
		N.setbits(m);
		int dexp = 0;
		if (E > 0) N <<= E;
		else if (E < 0) {
			N *= power(5u, static_cast<unsigned>(-E));
			dexp = E;
		}
		// keep ndigits + 3 digits; the dropped ones only decide the sticky bit
		bool sticky = false;
		const int lower = (N.msb() * 30102) / 100000 + 1;     // N has at least this many digits
		const int cut = lower - static_cast<int>(ndigits) - 3;
		if (cut > 0) {
			const Big p10 = power(10u, static_cast<unsigned>(cut));
			const Big q = N / p10;
			sticky = !(q * p10 == N);
			N = q;
			dexp += cut;
		}
		wide_significand_t w;
		w.assign(N);
		round_and_pack(negative, dexp, w, sticky);
		strip_trailing_zeros();
	}

	// the canonical cohort member: no trailing zeros while the exponent has room, as the
	// conversions have always produced
	constexpr void strip_trailing_zeros() noexcept {
		if (isnan() || isinf() || iszero()) return;
		bool s; int e; significand_t sig;
		unpack(s, e, sig);
		const significand_t ten(10);
		bool changed = false;
		while (e < emax) {
			const significand_t q = sig / ten;
			if (!(q * ten == sig)) break;
			sig = q;
			++e;
			changed = true;
		}
		if (changed) pack(s, e, sig);
	}

	// Convert dfloat to native IEEE-754 double, rounded once to nearest, ties to even (#2105)
	//
	// The decimal digits of the significand go to decimal_to_binary, which forms
	// sig * 10^e exactly and returns 64 bits with a guard and a sticky bit; those are rounded
	// to the 53 bits of a normal double, or to the fewer bits a subnormal one has. It used
	// to multiply or divide a double by a double power of ten, rounding twice or more:
	// double(decimal64("1e100")) was 1.0000000000000006e100, and double(decimal64("1e-310"))
	// was 0. Constexpr-safe at every width (decimal128 included).
	constexpr double convert_to_double() const noexcept {
		if (isnan()) return std::numeric_limits<double>::quiet_NaN();
		if (isinf()) return sign() ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity();
		if (iszero()) return sign() ? -0.0 : 0.0;

		bool s; int e; significand_t sig;
		unpack(s, e, sig);
		if (sig.iszero()) return s ? -0.0 : 0.0;

		// the digits, most significant first: every one of them, as many as sig_bits can hold
		constexpr unsigned max_digits = (sig_bits * 30103u) / 100000u + 2u;
		char rev[max_digits]{};
		unsigned n = 0;
		{
			significand_t v(sig);
			const significand_t ten(10);
			while (!v.iszero() && n < max_digits) {
				const significand_t q = v / ten;
				const significand_t r = v - q * ten;
				rev[n++] = static_cast<char>('0' + static_cast<unsigned>(static_cast<unsigned long long>(r)));
				v = q;
			}
		}
		char digits[max_digits]{};
		for (unsigned i = 0; i < n; ++i) digits[i] = rev[n - 1u - i];
		const double inf = std::numeric_limits<double>::infinity();
		const int top = static_cast<int>(n) + e;          // 10^(top-1) <= |value| < 10^top
		if (top - 1 >= 309) return s ? -inf : inf;          // past 1e309: beyond max()
		if (top <= -324) return s ? -0.0 : 0.0;             // below 1e-324: under half of denorm_min

		::sw::universal::string_parse::decimal_float_scan scan{ true, false, std::string_view(digits, n), std::string_view(), static_cast<std::int32_t>(e) };
		const auto d = ::sw::universal::decimal_to_binary::convert(scan, 64u);
		if (!d.valid || d.is_zero) return s ? -0.0 : 0.0;
		uint64_t M = 0;                                     // the MSB at bit 63
		for (unsigned i = 0; i < 64u; ++i) {
			if (d.mantissa.at(i)) M |= (uint64_t(1) << i);
		}
		const long long bs = static_cast<long long>(d.binary_scale);   // 2^bs <= |value| < 2^(bs+1)
		if (bs > 1023) return s ? -inf : inf;
		// the bits the double keeps: 53 for a normal, fewer below 2^-1022
		const long long p = (bs >= -1022) ? 53 : 53 - (-1022 - bs);
		if (p < 0) return s ? -0.0 : 0.0;
		uint64_t kept = 0;
		bool round_bit = false, rest = d.guard_bit || d.sticky_bit;
		if (p == 0) {
			round_bit = true;                               // M's top bit
			rest = rest || ((M << 1) != 0);
		}
		else {
			const unsigned drop = static_cast<unsigned>(64 - p);    // 11 .. 63
			kept = M >> drop;
			round_bit = ((M >> (drop - 1u)) & 1u) != 0;
			rest = rest || ((M & ((uint64_t(1) << (drop - 1u)) - 1u)) != 0);
		}
		if (round_bit && (rest || (kept & 1u) != 0)) ++kept;
		const double result = sw::universal::constexpr_ldexp(static_cast<double>(kept), static_cast<int>(bs - p + 1));
		return s ? -result : result;
	}

	// Integers keep every digit until the one rounding: decimal32's significand is 36 bits,
	// and loading a uint64_t into it cut the high bits off (decimal32(ULLONG_MAX) was 1048575).
	using int_significand_t = blockbinary<(sig_bits > 72u ? sig_bits : 72u), bt, BinaryNumberType::Signed>;

	constexpr dfloat& convert_signed(int64_t v) noexcept {
		if (0 == v) {
			setzero();
			return *this;
		}
		const bool negative = (v < 0);
		// |INT64_MIN| = -(v + 1) + 1, each step stays in range
		const uint64_t abs_v = negative ? (static_cast<uint64_t>(-(v + 1)) + 1ull) : static_cast<uint64_t>(v);
		int_significand_t sig;
		sig.setbits(abs_v);
		round_and_pack(negative, 0, sig, false);
		strip_trailing_zeros();
		return *this;
	}

	constexpr dfloat& convert_unsigned(uint64_t v) noexcept {
		if (0 == v) {
			setzero();
			return *this;
		}
		int_significand_t sig;
		sig.setbits(v);
		round_and_pack(false, 0, sig, false);
		strip_trailing_zeros();
		return *this;
	}

private:

	// dfloat - dfloat logic comparisons
	template<unsigned N, unsigned E, DecimalEncoding Enc, typename B>
	friend constexpr bool operator==(const dfloat<N, E, Enc, B>& lhs, const dfloat<N, E, Enc, B>& rhs);

	// dfloat - literal logic comparisons
	template<unsigned N, unsigned E, DecimalEncoding Enc, typename B>
	friend constexpr bool operator==(const dfloat<N, E, Enc, B>& lhs, const double rhs);

	// literal - dfloat logic comparisons
	template<unsigned N, unsigned E, DecimalEncoding Enc, typename B>
	friend constexpr bool operator==(const double lhs, const dfloat<N, E, Enc, B>& rhs);
};


////////////////////////    helper functions   /////////////////////////////////

// divide dfloat a and b and return result argument
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
void divide(const dfloat<ndigits, es, Encoding, BlockType>& a, const dfloat<ndigits, es, Encoding, BlockType>& b, dfloat<ndigits, es, Encoding, BlockType>& quotient) {
	quotient = a;
	quotient /= b;
}

// to_binary() and to_native() moved to manipulators.hpp in #1334: both format through a
// std::stringstream, which is what keeps them out of the core. str(), sig_to_string()
// and parse() stay here -- they concatenate strings and open no stream.

////////////////////////    DFLOAT functions   /////////////////////////////////

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> abs(const dfloat<ndigits, es, Encoding, BlockType>& a) {
	dfloat<ndigits, es, Encoding, BlockType> result(a);
	result.setsign(false);
	return result;
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> fabs(dfloat<ndigits, es, Encoding, BlockType> a) {
	a.setsign(false);
	return a;
}


// operator<< and operator>> moved to iostream.hpp in #1334. dfloat.hpp includes it, so
// callers that stream a dfloat are unaffected.

////////////////// string operators

// read a dfloat ASCII format and make a dfloat out of it
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
bool parse(const std::string& number, dfloat<ndigits, es, Encoding, BlockType>& value) {
	if (number.empty()) return false;
	// Pre-validate: the input must match the dfloat grammar. Without this
	// guard, assign() silently accepts garbage and produces zero, so the
	// operator>> path would never set failbit on inputs like "not-a-number"
	// or "1.5abc".
	{
		std::size_t pos = 0;
		while (pos < number.size() && std::isspace(static_cast<unsigned char>(number[pos]))) ++pos;
		if (pos >= number.size()) return false;
		if (number[pos] == '+' || number[pos] == '-') ++pos;
		if (pos >= number.size()) return false;

		// Branch on first character (after sign): special-value token or
		// a decimal floating-point literal.
		const char c0 = number[pos];
		if (c0 == 'i' || c0 == 'I' || c0 == 'n' || c0 == 'N') {
			// Expect "inf" / "infinity" / "nan" (case-insensitive). assign()
			// only inspects the first 3 letters; we tolerate trailing letters
			// only when they spell "infinity" or are absent.
			auto lc = [&number](std::size_t i) {
				return static_cast<char>(std::tolower(static_cast<unsigned char>(number[i])));
			};
			if (pos + 3 > number.size()) return false;
			const char a = lc(pos), b = lc(pos + 1), c = lc(pos + 2);
			const bool is_inf = (a == 'i' && b == 'n' && c == 'f');
			const bool is_nan = (a == 'n' && b == 'a' && c == 'n');
			if (!is_inf && !is_nan) return false;
			// After the 3 letters, allow nothing (nan/inf), or the rest of "infinity".
			std::size_t after = pos + 3;
			if (after < number.size()) {
				if (is_inf
				 && after + 5 == number.size()
				 && lc(after) == 'i' && lc(after + 1) == 'n' && lc(after + 2) == 'i'
				 && lc(after + 3) == 't' && lc(after + 4) == 'y') {
					// "infinity" -- ok
				}
				else {
					return false;
				}
			}
		}
		else if ((c0 >= '0' && c0 <= '9') || c0 == '.') {
			// Decimal floating-point literal: digits . digits [eE [+-] digits]
			bool seen_digit = false;
			bool seen_dot   = false;
			while (pos < number.size()) {
				char ch = number[pos];
				if (ch >= '0' && ch <= '9') { seen_digit = true; ++pos; continue; }
				if (ch == '.') {
					if (seen_dot) return false;
					seen_dot = true;
					++pos;
					continue;
				}
				break;
			}
			if (!seen_digit) return false;
			if (pos < number.size() && (number[pos] == 'e' || number[pos] == 'E')) {
				++pos;
				if (pos < number.size() && (number[pos] == '+' || number[pos] == '-')) ++pos;
				bool seen_exp_digit = false;
				while (pos < number.size() && number[pos] >= '0' && number[pos] <= '9') {
					seen_exp_digit = true;
					++pos;
				}
				if (!seen_exp_digit) return false;
			}
			if (pos != number.size()) return false;  // trailing junk
		}
		else {
			return false;
		}
	}
	value.assign(number);
	return true;
}


//////////////////////////////////////////////////////////////////////////////////////////////////////
// dfloat - dfloat binary logic operators

// three-way comparison of the values of two non-NaN dfloats: -1, 0 or +1 (#1734).  A decimal
// value has a cohort of encodings S 10^q that differ only in q (250e-2 and 25e-1), and IEEE 754 compares values, never representations, so the significands are
// aligned to a common exponent before they are compared.  Every encoding with a zero
// significand is zero, whatever its exponent, and +0 == -0.  The alignment is done in
// wide_significand_t: a significand has at most ndigits + 1 digits (a non-canonical BID
// significand is taken at its value, as the arithmetic takes it), so the scaled one has at
// most 2 ndigits + 1, within the 8 ndigits + 15 value bits.
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr int dfloat_compare_values(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	using Dfloat = dfloat<ndigits, es, Encoding, BlockType>;
	using Wide = typename Dfloat::wide_significand_t;
	// the infinities
	if (lhs.isinf() || rhs.isinf()) {
		const int l = lhs.isinf() ? (lhs.sign() ? -1 : 1) : 0;
		const int r = rhs.isinf() ? (rhs.sign() ? -1 : 1) : 0;
		if (lhs.isinf() && rhs.isinf()) return (l > r) - (l < r);
		return lhs.isinf() ? l : -r;
	}
	bool ls, rs; int le, re;
	typename Dfloat::significand_t lsig, rsig;
	lhs.unpack(ls, le, lsig);
	rhs.unpack(rs, re, rsig);
	const bool lzero = lsig.iszero(), rzero = rsig.iszero();
	if (lzero && rzero) return 0;
	if (lzero) return rs ? 1 : -1;
	if (rzero) return ls ? -1 : 1;
	if (ls != rs) return ls ? -1 : 1;
	const int sign = ls ? -1 : 1;
	// the position of the leading digit orders the magnitudes, unless it is the same
	const int l_scale = le + static_cast<int>(Dfloat::count_digits_s(lsig)) - 1;
	const int r_scale = re + static_cast<int>(Dfloat::count_digits_s(rsig)) - 1;
	if (l_scale != r_scale) return (l_scale > r_scale) ? sign : -sign;
	// same leading digit position: the exponents differ by at most ndigits
	Wide l, r;
	l.assign(lsig);
	r.assign(rsig);
	const Wide ten(10);
	for (int i = le; i > re; --i) l *= ten;
	for (int i = re; i > le; --i) r *= ten;
	if (l == r) return 0;
	return (l > r) ? sign : -sign;
}

// equal: the values are equal, so the members of a cohort compare equal (#1734); NaN equals nothing
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator==(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	if (lhs.isnan() || rhs.isnan()) return false;
	return dfloat_compare_values(lhs, rhs) == 0;
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator!=(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return !operator==(lhs, rhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator< (const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	// NaN is unordered
	if (lhs.isnan() || rhs.isnan()) return false;
	return dfloat_compare_values(lhs, rhs) < 0;
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator> (const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator< (rhs, lhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator<=(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator< (lhs, rhs) || operator==(lhs, rhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator>=(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	// NaN-safe pattern: avoid !operator< (which is true for NaN comparisons).
	return operator>(lhs, rhs) || operator==(lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// dfloat - literal binary logic operators
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator==(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator==(lhs, dfloat<ndigits, es, Encoding, BlockType>(rhs));
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator!=(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return !operator==(lhs, rhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator< (const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator<(lhs, dfloat<ndigits, es, Encoding, BlockType>(rhs));
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator> (const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator< (dfloat<ndigits, es, Encoding, BlockType>(rhs), lhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator<=(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator< (lhs, rhs) || operator==(lhs, rhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator>=(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator>(lhs, rhs) || operator==(lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - dfloat binary logic operators
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator==(const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator==(dfloat<ndigits, es, Encoding, BlockType>(lhs), rhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator!=(const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return !operator==(lhs, rhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator< (const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator<(dfloat<ndigits, es, Encoding, BlockType>(lhs), rhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator> (const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator< (rhs, lhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator<=(const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator< (lhs, rhs) || operator==(lhs, rhs);
}

template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr bool operator>=(const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator>(lhs, rhs) || operator==(lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// dfloat - dfloat binary arithmetic operators
// BINARY ADDITION
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator+(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	dfloat<ndigits, es, Encoding, BlockType> sum(lhs);
	sum += rhs;
	return sum;
}
// BINARY SUBTRACTION
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator-(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	dfloat<ndigits, es, Encoding, BlockType> diff(lhs);
	diff -= rhs;
	return diff;
}
// BINARY MULTIPLICATION
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator*(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	dfloat<ndigits, es, Encoding, BlockType> mul(lhs);
	mul *= rhs;
	return mul;
}
// BINARY DIVISION
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator/(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	dfloat<ndigits, es, Encoding, BlockType> ratio(lhs);
	ratio /= rhs;
	return ratio;
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// dfloat - literal binary arithmetic operators
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator+(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator+(lhs, dfloat<ndigits, es, Encoding, BlockType>(rhs));
}
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator-(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator-(lhs, dfloat<ndigits, es, Encoding, BlockType>(rhs));
}
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator*(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator*(lhs, dfloat<ndigits, es, Encoding, BlockType>(rhs));
}
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator/(const dfloat<ndigits, es, Encoding, BlockType>& lhs, const double rhs) {
	return operator/(lhs, dfloat<ndigits, es, Encoding, BlockType>(rhs));
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - dfloat binary arithmetic operators
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator+(const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator+(dfloat<ndigits, es, Encoding, BlockType>(lhs), rhs);
}
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator-(const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator-(dfloat<ndigits, es, Encoding, BlockType>(lhs), rhs);
}
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator*(const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator*(dfloat<ndigits, es, Encoding, BlockType>(lhs), rhs);
}
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename BlockType>
constexpr dfloat<ndigits, es, Encoding, BlockType> operator/(const double lhs, const dfloat<ndigits, es, Encoding, BlockType>& rhs) {
	return operator/(dfloat<ndigits, es, Encoding, BlockType>(lhs), rhs);
}

}} // namespace sw::universal
