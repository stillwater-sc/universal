#pragma once
// quire_traits.hpp: compile-time traits for sizing and configuring quire accumulators
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The quire (Kulisch super-accumulator) is a fixed-point accumulator sized to hold
// the full dynamic range of products for a given number system. Each number type has
// a different dynamic range formula, captured here as compile-time traits.
//
// Usage:
//   using Traits = quire_traits<posit<32,2>>;
//   constexpr unsigned qbits = Traits::qbits;  // total accumulator bits (default capacity)
//   constexpr unsigned custom = Traits::range + 50;  // custom capacity
//
// Relates to #345, #545

#include <cstddef>
#include <cstdint>
#include <type_traits>

#include <universal/number/quire/quire_fwd.hpp>

// Forward declarations for all number types that have quire_traits specializations.
// These ensure the traits header can be included independently of the number type headers.
#include <universal/number/posit/posit_fwd.hpp>
#include <universal/number/bposit/bposit_fwd.hpp>
#include <universal/number/cfloat/cfloat_fwd.hpp>
#include <universal/number/fixpnt/fixpnt_fwd.hpp>
#include <universal/number/lns/lns_fwd.hpp>
#include <universal/number/dbns/dbns_fwd.hpp>
#include <universal/number/takum/takum_fwd.hpp>
#include <universal/number/takum/takum_codec.hpp>   // the takum field geometry; constexpr, no I/O
#include <universal/number/integer/integer_fwd.hpp>

namespace sw { namespace universal {

// Primary template: unspecialized produces a compile error
// to ensure every number type that wants quire support provides a specialization
template<typename NumberType>
struct quire_traits {
	static_assert(sizeof(NumberType) == 0,
		"quire_traits<T> is not specialized for this number type. "
		"Provide a specialization to enable quire/FDP support.");
};

// ============================================================================
// posit<nbits, es, bt> specialization
//
// The posit standard defines the quire size based on the posit's tapered
// floating-point dynamic range:
//   escale     = 2^es
//   range      = escale * (4*nbits - 8)   // full dynamic range of products
//   half_range = range / 2                // radix point position
//   upper_range= half_range + 1           // maxpos^2 needs one extra bit
//   qbits      = range + capacity
//   total bits = qbits + 1   // the sign bit is not part of qbits
//
// For posit<32,2>: escale=4, range=480, qbits=511, total bits=512 (with default capacity=31)
// ============================================================================
template<unsigned nbits, unsigned es, typename bt>
struct quire_traits<posit<nbits, es, bt>> {
	static constexpr unsigned escale      = (1u << es);
	static constexpr unsigned range       = escale * (4u * nbits - 8u);
	static constexpr unsigned half_range  = range >> 1;
	static constexpr unsigned radix_point = half_range;
	static constexpr unsigned upper_range = half_range + 1u;

	// capacity is a carry guard: no overflow for fewer than 2^capacity worst-case (maxpos^2) products.
	// It sits outside the dynamic range. 31 is the carry-guard width of the 2022 posit
	// standard. For es = 2 it makes the total width 1 (sign) + 31 + range = 16n bits.
	// It is not "the capacity that yields 16n" for other es: posit<16,1> gets 144 bits.
	static constexpr unsigned standard_capacity = 31u;
	static constexpr unsigned capacity    = standard_capacity;

	// fraction bits of the posit (used for quire_mul product width)
	static constexpr unsigned fbits       = nbits - 3u - es;
	// product fraction bits: 2 * (fbits + 1) for full-width unrounded multiply
	static constexpr unsigned product_fbits = 2u * (fbits + 1u);

	// total quire bits (excluding sign) with default capacity
	static constexpr unsigned qbits       = range + capacity;
};

// ============================================================================
// bposit<nbits, rs, es, bt>: the bounded posit (Gustafson's b-posit)
//
// Same layout rule as cfloat: the smallest product BIT lands on bit 0, and maxpos^2
// fits below the upper end.  A b-posit's smallest value still carries F_min fraction
// bits, so the smallest product bit is not minpos^2's scale but
//   2 * (minscale - F_min) = -2 * (rs 2^es + F_min)
// -- sizing from the smallest value instead would drop 2 F_min bits of exact dot
// products of tiny operands, the trap #1202 fixed for cfloat.
//   radix_point = 2 (rs 2^es + F_min)       smallest product bit at bit 0
//   upper_range = 2 rs 2^es                 maxpos^2 < 2^(2 maxscale + 2)
//   range       = 4 rs 2^es + 2 F_min
//
// So the exact quire depends on n even when rs and es are fixed.  For the standard
// <n, 6, 5>: range = 768 + 2 (n - 12) -- 776 for n = 16 (800 with a 23-bit carry guard
// and the sign, the "800 bits" quoted for b-posits), 808 for n = 32, 872 for n = 64.
// A fixed 800-bit quire would be exact only up to n = 16.
//
// half_range is the larger half, so quire::operator+= accepts every product scale,
// [-2 rs 2^es, 2 rs 2^es - 1].
// ============================================================================
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
struct quire_traits<bposit<nbits, rs, es, bt>> {
	static constexpr unsigned regime_scale  = rs << es;                 // -minscale, and maxscale + 1
	static constexpr unsigned fbits         = nbits - 3u - es;          // most fraction bits
	static constexpr unsigned fbitsmin      = nbits - 1u - rs - es;     // fraction bits at the extremes
	static constexpr unsigned radix_point   = 2u * (regime_scale + fbitsmin);
	static constexpr unsigned upper_range   = 2u * regime_scale;
	static constexpr unsigned range         = radix_point + upper_range;
	static constexpr unsigned half_range    = (radix_point > upper_range) ? radix_point : upper_range;
	static constexpr unsigned capacity      = 30u;
	static constexpr unsigned product_fbits = 2u * (fbits + 1u);
	static constexpr unsigned qbits         = range + capacity;
};

// ============================================================================
// takum<nbits, rbits, bt>: the LINEAR takum
//
// The same layout rule as bposit: the smallest product BIT lands on bit 0, and maxpos^2
// fits below the upper end.  A takum with regime value r has p = nbits - 5 - r fraction bits
// (rbits = 3), so in the lowest binade, c = -255 and r = 7, a value still carries nbits - 12
// of them: its last bit is 2^-(nbits + 243), and the last bit of minpos^2 is twice as far down.
//   radix_point = 2 nbits + 486             smallest product bit at bit 0
//   upper_range = 510                       maxpos < 2^255, so maxpos^2 < 2^510
//   range       = 2 nbits + 996
//   total       = 1 (sign) + 27 + range = 2 nbits + 1024
//
// The closed forms hold for nbits >= 13 and rbits = 3: 1056 bits for takum<16>, 1088 for
// takum<32>, 1152 for takum<64>.  At nbits <= 12 the lowest binade has no fraction bits, and
// below 12 it does not store every characteristic bit either.  So the geometry is read from
// the codec, which also makes it right for other rbits.
//
// The lowest bit is that of minpos, pattern 1.  From one pattern to the next c - p, the scale
// of the last bit, never falls: p rises only on entering a new regime, by 1, and c rises too.
//
// capacity is 27 and not the 30 of cfloat and bposit: it makes the total 2 nbits + 1024, a
// whole number of 64-bit limbs for 32 and 64 bits.  2^27 = 134,217,728 worst-case (maxpos^2)
// products cannot overflow; pass quire<takum<nbits>, 30> for a wider guard.
//
// The LOGARITHMIC takum, takum_log, has no specialization, on purpose: its products are powers
// of sqrt(e), irrational, and no fixed-point accumulator of any width holds them exactly.
// ============================================================================
template<unsigned nbits, unsigned rbits, typename bt>
struct quire_traits<takum<nbits, rbits, bt>> {
	static_assert(rbits <= 4, "quire<takum>: rbits = 5 spans 2^33 bits, more than an accumulator can index");
	using Codec = takum_codec<nbits, rbits>;
	static constexpr typename Codec::decoded minpos = Codec::decode(1u);
	static constexpr typename Codec::decoded maxpos = Codec::decode(Codec::magnitude_mask());
	static constexpr std::int64_t min_lsb_scale = minpos.c - static_cast<std::int64_t>(minpos.p);

	static constexpr unsigned radix_point   = static_cast<unsigned>(-2 * min_lsb_scale);
	static constexpr unsigned upper_range   = static_cast<unsigned>(2 * maxpos.c + 2);
	static constexpr unsigned range         = radix_point + upper_range;
	static constexpr unsigned half_range    = (radix_point > upper_range) ? radix_point : upper_range;
	static constexpr unsigned capacity      = 27u;
	static constexpr unsigned fbits         = Codec::maxCharBits;               // most fraction bits
	static constexpr unsigned product_fbits = 2u * (fbits + 1u);
	static constexpr unsigned qbits         = range + capacity;
};

// ============================================================================
// cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>
//
// The quire must place minpos^2 on the LSB (bit 0) and maxpos^2 on the MSB
// of the upper half. The range is generally asymmetric for cfloat because
// subnormals extend the negative exponent range far beyond the positive range.
//
// Scale bounds for individual values:
//   bias         = 2^(es-1) - 1
//   max_scale    = bias     (or bias+1 if hasMaxExpValues)     [scale of maxpos]
//   min_lsb_scale = 1 - bias - fbits                           [scale of the LSB of the
//                                                               smallest representable value]
//
// The smallest representable magnitude's LSB sits at scale (1 - bias - fbits) in BOTH
// subnormal modes: without subnormals the smallest normal 2^(1-bias) still carries fbits
// fraction bits down to 2^(1-bias-fbits); with subnormals the smallest subnormal IS exactly
// 2^(1-bias-fbits). So radix_point does NOT depend on hasSubnormals. (#1202: the old
// no-subnormals branch used |min_scale| of the value (bias-1) instead of |min_lsb_scale|,
// dropping 2*fbits fraction bits and truncating exact dot products of small normal operands.)
//
// Product scale bounds:
//   max_product_scale = 2*max_scale + 1     (maxpos^2 significand in [2,4))
//   min_product_lsb   = 2*min_lsb_scale     (smallest product bit)
//
// Quire layout:
//   radix_point = |min_product_lsb| = 2*(bias + fbits - 1)  -> smallest product bit at bit 0
//   upper_range = max_product_scale + 1   -> maxpos^2 MSB lands on bit range-1
//   range       = radix_point + upper_range
//
// For cfloat<8,3>:  bias=3, range=20, radix_point=12, qbits=50
// For cfloat<32,8>: bias=127, range=554, radix_point=298, qbits=584
// ============================================================================
template<unsigned nbits, unsigned es, typename bt,
         bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
struct quire_traits<cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>> {
	static constexpr unsigned mbits       = nbits - es;  // mantissa bits (including hidden bit)
	static constexpr unsigned fbits       = mbits - 1u;   // fraction bits (mantissa minus hidden bit)

	// IEEE-754 exponent bias
	static constexpr unsigned bias        = (1u << (es - 1u)) - 1u;

	// Maximum scale of a representable value
	static constexpr unsigned max_scale   = hasMaxExpValues ? (bias + 1u) : bias;

	// |scale of the LSB of the smallest representable value| = bias + fbits - 1, in BOTH
	// subnormal modes (see the note above; #1202). Matches the native float/double
	// specializations below, which use bias + fbits - 1 unconditionally. The guard covers
	// the degenerate bias + fbits == 0 case (e.g. cfloat<2,1>).
	static constexpr unsigned abs_min_scale = (bias + fbits >= 1u) ? (bias + fbits - 1u) : 0u;

	// Quire geometry derived from product scale bounds
	static constexpr unsigned radix_point = 2u * abs_min_scale;   // smallest product bit at bit 0
	static constexpr unsigned upper_range = 2u * max_scale + 2u;  // maxpos^2 MSB at bit range-1
	static constexpr unsigned range       = radix_point + upper_range;

	// half_range is used for symmetric bounds checking in quire::operator=;
	// for cfloat the range is asymmetric, so use the larger of the two halves
	static constexpr unsigned half_range  = (radix_point > upper_range) ? radix_point : upper_range;

	static constexpr unsigned capacity    = 30u;

	// product fraction bits: full-width unrounded multiply
	static constexpr unsigned product_fbits = 2u * mbits;

	static constexpr unsigned qbits       = range + capacity;
};

// ============================================================================
// fixpnt<nbits, rbits, arithmetic, bt>
//
// Fixed-point products have a fully static range. The product of two n-bit
// fixed-point numbers with r fractional bits each is a (2n)-bit number with
// 2r fractional bits.
//   range      = 2 * nbits
//   half_range = nbits (= number of integer + fractional bits)
//
// For fixpnt<16,8>: range = 32, qbits = 62
// ============================================================================
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
struct quire_traits<fixpnt<nbits, rbits, arithmetic, bt>> {
	static constexpr unsigned range       = 2u * nbits;
	static constexpr unsigned radix_point = 2u * rbits;  // product has 2*rbits fractional bits
	static constexpr unsigned upper_range = range - radix_point;

	// half_range is used for symmetric bounds checking in quire::operator+=;
	// for fixpnt the range can be asymmetric when rbits != nbits/2,
	// so use the larger of the two halves (same pattern as cfloat)
	static constexpr unsigned half_range  = (radix_point > upper_range) ? radix_point : upper_range;
	static constexpr unsigned capacity    = 30u;

	// fraction bits of the blocktriple an operand is placed through by quire +=, -= and =: every
	// significant bit of the operand, nbits - 1 below its leading one. rbits kept only rbits + 1
	// bits, so quire<fixpnt<16,8>> += 100.00390625 added 100 (#2202)
	static constexpr unsigned fbits       = (nbits > 1u) ? (nbits - 1u) : 1u;
	// product bits: full width
	static constexpr unsigned product_fbits = 2u * nbits;

	static constexpr unsigned qbits       = range + capacity;
};

// ============================================================================
// lns<nbits, rbits, bt, xtra...>
//
// Logarithmic number system: value = (-1)^sign * 2^(integer.fraction)
// The integer part of the exponent field determines the dynamic range.
// Multiplication in LNS is addition of exponents, but for quire accumulation
// we need to materialize linear-domain values.
//
// The exponent integer field has (nbits - 1 - rbits) bits (sign bit excluded).
// Product exponent range: 2 * (2^(integer_bits) - 1)
//   range = 2 * (2^(nbits - 1 - rbits))
//
// For lns<16,8>: integer_bits=7, range=2*128=256, qbits=286
//
// NOTE: This is a provisional sizing. LNS quire support (issue #549) may
// reveal that a different formula or approach is needed.
//
// ACCURACY: unlike quire<posit> / quire<cfloat>, quire<lns> is NOT an exact
// accumulator. An lns product is 2^(k + m/2^rbits), irrational for m != 0, so it is
// not a dyadic rational and cannot be represented exactly in any linear fixed-point
// quire at any width. quire_mul(lns,lns) rounds each product (see number/lns/fdp.hpp),
// so the quire-dot error is bounded by the product-representation error, not by the
// accumulation -- for narrow lns it can be worse than a promoted-double accumulator.
// For accurate lns dot products, promote to double. (#1203)
// ============================================================================
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
struct quire_traits<lns<nbits, rbits, bt, xtra...>> {
	static constexpr unsigned sign_bits    = 1u;
	static constexpr unsigned integer_bits = nbits - sign_bits - rbits;
	static constexpr unsigned max_exponent = (1u << integer_bits);
	static constexpr unsigned range        = 2u * max_exponent;
	static constexpr unsigned half_range   = max_exponent;
	static constexpr unsigned radix_point  = half_range;
	static constexpr unsigned upper_range  = half_range + 1u;
	static constexpr unsigned capacity     = 30u;

	// LNS doesn't have traditional fraction bits; rbits is the fractional
	// part of the exponent. For quire product width we use the full range.
	static constexpr unsigned fbits        = rbits;
	static constexpr unsigned product_fbits = 2u * rbits;

	static constexpr unsigned qbits        = range + capacity;
};

// ============================================================================
// dbns<nbits, fbbits, bt, xtra...>
//
// Double-base number system: value = (-1)^sign * 2^a * 3^b
// The dynamic range depends on the ranges of both base-2 and base-3 exponents.
// For quire sizing we conservatively use the full bit width minus sign.
//
// NOTE: This is a placeholder sizing. DBNS quire support (issue #549) may
// reveal that a fundamentally different accumulation strategy is needed.
// ============================================================================
template<unsigned nbits, unsigned fbbits, typename bt, auto... xtra>
struct quire_traits<dbns<nbits, fbbits, bt, xtra...>> {
	// The exact products quire_mul forms (#2151) span 2^-(2 MAX_A) .. 3^(2 MAX_B) < 2^(2 MAX_B log2(3) + 1):
	// the radix point sits 2 MAX_A + 2 bits up and the upper range covers 2 MAX_B log2(3) + 2 bits, for the
	// layouts quire_mul supports (fbbits <= 11, sbbits <= 8). A product below the old fixed radix point of
	// 2^min(nbits - 1, 10) was dropped, or threw operand_too_small_for_quire. Other layouts keep that
	// estimate; quire_mul rejects them at compile time.
	static constexpr unsigned exponent_bits = nbits - 1u;  // excluding sign
	static constexpr unsigned sbbits        = nbits - fbbits - 1u;
	static constexpr bool     exact_layout  = (fbbits <= 11u && sbbits <= 8u);
	static constexpr unsigned estimate      = 1u << (exponent_bits > 10u ? 10u : exponent_bits);
	static constexpr unsigned radix_point   = exact_layout ? 2u * ((1u << (exact_layout ? fbbits : 0u)) - 1u) + 2u : estimate;
	static constexpr unsigned upper_range   = exact_layout
		? static_cast<unsigned>(2.0 * static_cast<double>((1u << (exact_layout ? sbbits : 0u)) - 1u) * 1.5849625007211562) + 2u
		: estimate + 1u;
	static constexpr unsigned half_range    = radix_point;
	static constexpr unsigned range         = radix_point + upper_range;
	static constexpr unsigned capacity      = 30u;

	static constexpr unsigned fbits         = fbbits;
	// quire_mul's exact product: 3^(2 MAX_B) has floor(2 MAX_B log2(3)) + 1 bits, all but one fraction
	// bits (dbns/fdp.hpp dbns_product_fbits, #2151)
	// computed only for the layouts quire_mul supports (sbbits <= 9); a wider one keeps 2 fbbits
	static constexpr unsigned product_fbits = (nbits - fbbits - 1u <= 9u)
		? static_cast<unsigned>(2.0 * static_cast<double>((1ull << ((nbits - fbbits - 1u <= 9u) ? (nbits - fbbits - 1u) : 0u)) - 1ull) * 1.5849625007211562)
		: 2u * fbbits;

	static constexpr unsigned qbits         = range + capacity;
};

// ============================================================================
// integer<nbits, BlockType, NumberType>
//
// Integers have no fractional bits. The dynamic range of a product of two
// n-bit integers is 2*n bits. For quire accumulation we treat the full
// magnitude (nbits-1 bits, excluding sign) as the significand.
//
// For integer<32>: range = 64, fbits = 31, qbits = 94
// ============================================================================
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
struct quire_traits<integer<nbits, BlockType, NumberType>> {
	static constexpr unsigned range         = 2u * nbits;
	static constexpr unsigned half_range    = nbits;
	static constexpr unsigned radix_point   = 0u;
	static constexpr unsigned upper_range   = range;
	static constexpr unsigned capacity      = 30u;

	// all magnitude bits (sign excluded) form the significand
	static constexpr unsigned fbits         = nbits - 1u;
	static constexpr unsigned product_fbits = 2u * nbits;

	static constexpr unsigned qbits         = range + capacity;
};


// ============================================================================
// Native IEEE-754 float specialization
//
// float has 23 fraction bits, bias=127, and subnormals.
// This follows the same asymmetric sizing formula as cfloat with hasSubnormals.
//
// For float: bias=127, fbits=23, range=554, radix_point=298, qbits=584
// ============================================================================
template<>
struct quire_traits<float> {
	static constexpr unsigned fbits       = 23u;   // mantissa bits (excluding hidden bit)
	static constexpr unsigned bias        = 127u;

	static constexpr unsigned max_scale   = bias;   // float has no maxExpValues mode
	static constexpr unsigned abs_min_scale = bias + fbits - 1u;  // subnormals: 127 + 23 - 1 = 149

	static constexpr unsigned radix_point = 2u * abs_min_scale;   // 298
	static constexpr unsigned upper_range = 2u * max_scale + 2u;  // 256
	static constexpr unsigned range       = radix_point + upper_range;  // 554

	static constexpr unsigned half_range  = (radix_point > upper_range) ? radix_point : upper_range;
	static constexpr unsigned capacity    = 30u;

	static constexpr unsigned product_fbits = 2u * (fbits + 1u);  // 48
	static constexpr unsigned qbits       = range + capacity;      // 584
};

// ============================================================================
// Native IEEE-754 double specialization
//
// double has 52 fraction bits, bias=1023, and subnormals.
//
// For double: bias=1023, fbits=52, range=4196, radix_point=2148, qbits=4226
//
// NOTE: A double quire is ~4226 bits (~528 bytes). This is large but
// blockbinary handles it. BitWalk tests will be slow due to the wide range.
// ============================================================================
template<>
struct quire_traits<double> {
	static constexpr unsigned fbits       = 52u;
	static constexpr unsigned bias        = 1023u;

	static constexpr unsigned max_scale   = bias;
	static constexpr unsigned abs_min_scale = bias + fbits - 1u;  // 1023 + 52 - 1 = 1074

	static constexpr unsigned radix_point = 2u * abs_min_scale;   // 2148
	static constexpr unsigned upper_range = 2u * max_scale + 2u;  // 2048
	static constexpr unsigned range       = radix_point + upper_range;  // 4196

	static constexpr unsigned half_range  = (radix_point > upper_range) ? radix_point : upper_range;
	static constexpr unsigned capacity    = 30u;

	static constexpr unsigned product_fbits = 2u * (fbits + 1u);  // 106
	static constexpr unsigned qbits       = range + capacity;      // 4226
};

// define a trait for the generalize quire types
template<typename _Ty>
struct is_quire_trait
	: std::false_type
{
};
template<typename NumberType, unsigned capacity, typename LimbType>
struct is_quire_trait< sw::universal::quire<NumberType, capacity, LimbType> >
	: std::true_type
{
};

template<typename _Ty>
constexpr bool is_quire = is_quire_trait<_Ty>::value;

template<typename _Ty, typename Type = _Ty>
using enable_if_quire = std::enable_if_t<is_quire<_Ty>, Type>;

}} // namespace sw::universal
