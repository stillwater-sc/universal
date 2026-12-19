#pragma once
// CFLOAT_TRACE_ENABLED: the trace statements below print, so they need <iostream>.
// They are compiled only when tracing is actually switched on -- a preprocessor guard
// rather than `if constexpr`, because a discarded `if constexpr` branch still requires
// std::cout to be DECLARED, which would keep <iostream> in the include graph of every
// translation unit. Same treatment posit got in #1390. See #1334.
#if defined(ALGORITHM_VERBOSE_OUTPUT) || defined(ALGORITHM_TRACE_ALL) \
 || defined(ALGORITHM_TRACE_CONVERSION) || defined(TRACE_CONVERSION) \
 || defined(ALGORITHM_TRACE_ROUNDING) || defined(ALGORITHM_TRACE_ADD) \
 || defined(ALGORITHM_TRACE_SUB)      || defined(ALGORITHM_TRACE_MUL) \
 || defined(ALGORITHM_TRACE_DIV)      || defined(ALGORITHM_TRACE_SQRT)
#define CFLOAT_TRACE_ENABLED 1
#include <iostream>
#include <iomanip>
#else
#define CFLOAT_TRACE_ENABLED 0
#endif

// Behavioural switches default HERE, beside the #if blocks that test them, rather than
// in the cfloat.hpp umbrella: including core.hpp directly would otherwise leave them
// undefined, #if would evaluate them as 0, and the literal operators would silently
// disappear from that path -- the trap #1390 hit with POSIT_ENABLE_LITERALS (#1334).
#if !defined(CFLOAT_ENABLE_LITERALS)
#define CFLOAT_ENABLE_LITERALS 1
#endif
#if !defined(CFLOAT_THROW_ARITHMETIC_EXCEPTION)
#define CFLOAT_THROW_ARITHMETIC_EXCEPTION 0
#endif
#if !defined(CFLOAT_EXCEPT)
#if CFLOAT_THROW_ARITHMETIC_EXCEPTION
#define CFLOAT_EXCEPT
#else
#define CFLOAT_EXCEPT noexcept
#endif
#endif

#include <iosfwd>        // std::ostream/std::istream in the friend declarations. UNCONDITIONAL:
                         // the declarations exist whether or not tracing is on, so this must not
                         // sit inside the CFLOAT_TRACE_ENABLED guard above.
#include <cstdint>       // the fixed-width integer types
#include <cstdio>        // fprintf(stderr,...) for the diagnostics; keeps <iostream> out of the core
#include <cmath>         // the <cmath> functions used below
#include <utility>       // std::pair
#include <string>
#include <universal/utility/icf_array_bounds.hpp>
// cfloat_impl.hpp: implementation of an arbitrary configuration fixed-size 'classic' floating-point representation
// cfloat<> can emulate IEEE-754 floats and the new Deep Learning types, such as 
// IEEE-754 half-precision floats
// Google bfloat16
// NVIDIA TensorFloat 
// AMD FP16 and FP32
// Microsoft FP8 and FP9
// Tesla CFP8, CFP16
// 
// cfloat<> can also emulate more precise configurations, such as
// 80bit IEEE-754 extended precision floats
// true 128bit quad precision floats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

// compiler specific environment has been delegated to be handled by the
// number system include file <universal/number/cfloat/cfloat.hpp>
// 
// supporting types and functions
#include <cctype>
#include <limits>
#include <string_view>
#include <type_traits>
#include <universal/native/ieee754_core.hpp>   // bit manipulation only; the text layer is not needed here (#1334)
#include <universal/native/subnormal.hpp>
#include <universal/native/constexpr_ldexp.hpp>  // to_native(): x * 2^e in the target type
#include <universal/utility/find_msb.hpp>
#include <universal/utility/decimal_to_binary.hpp>
#include <universal/number/shared/nan_encoding.hpp>
#include <universal/number/shared/infinite_encoding.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>
#include <universal/number/shared/integer_cast.hpp>
// arithmetic tracing options
#include <universal/number/algorithm/trace_constants.hpp>
// cfloat exception structure
#include <universal/number/cfloat/exceptions.hpp>
// composition types used by cfloat
#include <universal/internal/blockbinary/blockbinary.hpp>
#include <universal/internal/blocktriple/blocktriple.hpp>

#ifndef CFLOAT_THROW_ARITHMETIC_EXCEPTION
#define CFLOAT_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

#ifndef TRACE_CONVERSION
#define TRACE_CONVERSION 0
#endif

#include <universal/internal/bit_manipulation.hpp>

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {

/*
 * classic floating-point cfloat offers subnormals, max-exponent values, and
 * saturation. The default configuration turns off subnormals, max-exponent
 * values, and projects values outside of their dynamic range to +-inf
 *
 * Behavior flags
 *   hasSubnormals   : gradual underflow: use all fraction encodings when exponent is all 0's
 *   hasMaxExpValues  : reclaim max-exponent encodings as numeric values instead of
 *                      reserving the entire all-1s exponent binade for inf/NaN;
 *                      only 4 encodings are reserved for +-inf and quiet/signalling NaN
 *
 * Special encodings: inf is the encoding right after maxpos, and every NaN sits above it.
 *   without hasMaxExpValues : IEEE-754, inf = s.11..11.00..00, NaN = s.11..11.(non-zero)
 *   with hasMaxExpValues    : inf = s.11..11.11..10, NaN = s.11..11.11..11
 *   with both hasMaxExpValues and isSaturating there is no inf: s.11..11.11..10 is maxpos/maxneg
 * Quiet and signalling NaN are told apart by the sign (positive is quiet) (#1780)
 *   isSaturating     : saturate to maxneg or maxpos when value is out of dynamic range
 */

/// <summary>
/// decode an cfloat value into its constituent parts
/// </summary>
/// <typeparam name="bt">block type</typeparam>
/// <param name="v">cfloat value to decode (input: const ref)</param>
/// <param name="s">sign (output: bool ref)</param>
/// <param name="e">exponent (output: blockbinary ref)</param>
/// <param name="f">fraction (output: blockbinary ref)</param>
template<unsigned nbits, unsigned es, unsigned fbitsPlus1, typename bt,
	bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
void decode(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& v, bool& s, blockbinary<es, bt>& e, blockbinary<fbitsPlus1, bt>& f) {
	v.sign(s);
	v.exponent(e);
	v.fraction(f);
}

/// <summary>
/// return the binary scale of the given number
/// </summary>
/// <typeparam name="bt">Block type used for storage: derived through ADL</typeparam>
/// <param name="v">the cfloat number for which we seek to know the binary scale</param>
/// <returns>binary scale, i.e. 2^scale, of the value of the cfloat</returns>
template<unsigned nbits, unsigned es, typename bt,
	bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
int scale(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& v) {
	return v.scale();
}

/// <summary>
/// convert a blocktriple to a cfloat. blocktriples come out of the arithmetic
/// engine in the form ii.ff...ff and a scale. The conversion must take this
/// denormalized form into account during conversion.
/// 
/// The blocktriple must be in this form to round correctly, as all the bits
/// after an arithmetic operation must be taken into account.
/// 
/// Transformation:
///    ii.ff...ff  transform to    s.eee.fffff
/// All number systems that depend on blocktriple will need to have
/// the rounding decision answered, so that functionality can be
/// reused if we locate it inside blocktriple.
/// 
/// if (srcbits > fbits) // we need to round
///     if (ii.00..00 > 1) 
///         mask is at srcbits - fbits + 1
///     else 
///		    mask is at srcbits - fbits
/// }
/// else {               // no need to round
/// }
/// </summary>
/// <typeparam name="bt">type of the block used for cfloat storage</typeparam>
/// <param name="src">the blocktriple to be converted</param>
/// <param name="tgt">the resulting cfloat</param>
template<unsigned srcbits, BlockTripleOperator op, unsigned nbits, unsigned es, typename bt,
	bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline void convert(const blocktriple<srcbits, op, bt>& src, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& tgt) {
	using btType = blocktriple<srcbits, op, bt>;
	using cfloatType = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	// test special cases
	if (src.isnan()) {
		tgt.setnan(src.sign() ? NAN_TYPE_SIGNALLING : NAN_TYPE_QUIET); // a blocktriple carries the NaN type in its sign
	}
	else	if (src.isinf()) {
		tgt.setinf(src.sign());
	}
	else 	if (src.iszero()) {
		tgt.setzero();
		tgt.setsign(src.sign()); // preserve sign
	}
	else {
		int significandScale = src.significandscale();
		int exponent = src.scale() + significandScale;
		// blocktriple keeps arithmetic results intentionally unnormalized. scale() tracks the source binade,
		// while significandScale() reports whether the exact result spilled into the integer headroom above
		// the radix. cfloat conversion has to combine both before it can classify the value as normal,
		// subnormal, or overflowing.
		// special case of underflow
		if constexpr (hasSubnormals) {
//			std::cout << "exponent = " << exponent << " bias = " << cfloatType::EXP_BIAS << " exp subnormal = " << cfloatType::MIN_EXP_SUBNORMAL << '\n';
			// why must exponent be less than (minExpSubnormal - 1) to be rounded to zero? 
			// because the half-way value that would round up to minpos is at exp = (minExpSubnormal - 1)
			if (exponent < cfloatType::MIN_EXP_SUBNORMAL) {
				tgt.setzero();
				if (exponent == (cfloatType::MIN_EXP_SUBNORMAL - 1)) {
					// -exponent because we are right shifting and exponent in this range is negative
					int adjustment = -(exponent + subnormal_reciprocal_shift[es]);
					std::pair<bool, unsigned> alignment = src.roundingDecision(adjustment);
					if (alignment.first) ++tgt; // we are minpos
				}
				tgt.setsign(src.sign());
				return;
			}
		}
		else {
			if (exponent + cfloatType::EXP_BIAS <= 0) {  // value is in the subnormal range, which maps to 0
				tgt.setzero();
				tgt.setsign(src.sign());
				return;
			}
		}
		// special case of overflow
		if constexpr (hasMaxExpValues) {
			if constexpr (isSaturating) {
				if (exponent > cfloatType::MAX_EXP) {
					if (src.sign()) tgt.maxneg(); else tgt.maxpos();
					return;
				}
			}
			else {
				if (exponent > cfloatType::MAX_EXP) {
					tgt.setinf(src.sign());
					return;
				}
			}
		}
		else {  // no max-exponent values: will saturate at a different encoding: TODO can we hide it all in maxpos?
			if constexpr (isSaturating) {
				if (exponent > cfloatType::MAX_EXP) {
					if (src.sign()) tgt.maxneg(); else tgt.maxpos();
					return;
				}
			}
			else {
				if (exponent > cfloatType::MAX_EXP) {
					tgt.setinf(src.sign());
					return;
				}
			}
		}

		// our value needs to go through rounding to be correctly interpreted
		// 
		// tgt.clear();  // no need as all bits are going to be set by the code below

		// exponent construction
		int adjustment{ 0 };
		// construct exponent
		uint64_t biasedExponent = static_cast<uint64_t>(static_cast<long long>(exponent) + static_cast<long long>(cfloatType::EXP_BIAS)); // this is guaranteed to be positive if exponent in encoding range
//			std::cout << "exponent         " << to_binary(biasedExponent) << '\n';	
		if constexpr (hasSubnormals) {
			//if (exponent >= cfloatType::MIN_EXP_SUBNORMAL && exponent < cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>::MIN_EXP_NORMAL) {
			if (exponent < cfloatType::MIN_EXP_NORMAL) {
				// the value is in the subnormal range of the cfloat
				biasedExponent = 0;
				// -exponent because we are right shifting and exponent in this range is negative
				adjustment = -(exponent + subnormal_reciprocal_shift[es]);
				// this is the right shift adjustment required for subnormal representation due 
				// to the scale of the input number, i.e. the exponent of 2^-adjustment
			}
			else {
				// the value is in the normal range of the cfloat
				biasedExponent = static_cast<uint64_t>(static_cast<long long>(exponent) + static_cast<long long>(cfloatType::EXP_BIAS)); // this is guaranteed to be positive
			}
		}
		else {
			if (exponent < cfloatType::MIN_EXP_NORMAL) biasedExponent = 1ull; // fixup biasedExponent if we are in the subnormal region
		}


		// get the rounding direction and the LSB right shift: 
		std::pair<bool, unsigned> alignment = src.roundingDecision(adjustment);
		unsigned rightShift = alignment.second;  // this is the shift to get the LSB of the src to the LSB of the tgt
		// rightShift is also the normalization step: it lines the blocktriple hidden bit up with the cfloat
		// hidden-bit position, while the bool tells us whether the discarded tail rounds the retained payload up.
		//std::cout << "rightShift       " << rightShift << '\n';

		// the uint64_t path packs sign, exponent and fraction into one word, so it needs the cfloat to
		// fit one too.  It used to test only the blocktriple's width: a cfloat wider than 64 bits with
		// a narrow fraction -- cfloat<66,11>, <72,11>, <80,19> -- lost its top exponent bits, and
		// 2 + 2 on cfloat<66,11> was 2^-1022 (#2087).
		if constexpr (btType::bfbits < 65 && nbits <= 64) {
			bool roundup = alignment.first;
			//std::cout << "round-up?        " << (roundup ? "yes" : "no") << '\n';
			// we can use a uint64_t to construct the cfloat
			uint64_t raw = (src.sign() ? 1ull : 0ull); // process sign
			//std::cout << "raw bits (sign)  " << to_binary(raw) << '\n';
			// construct the fraction bits
			uint64_t fracbits = src.significand_ull(); // get all the bits, including the integer bits
			//std::cout << "fracbits         " << to_binary(fracbits) << '\n';
			fracbits >>= rightShift;
			//std::cout << "fracbits shifted " << to_binary(fracbits) << '\n';
			fracbits &= cfloatType::ALL_ONES_FR; // remove the hidden bit
			//std::cout << "fracbits masked  " << to_binary(fracbits) << '\n';
			if (roundup) ++fracbits;
			// Rounding can turn 1.111... into 10.000..., so the carry has to be reinterpreted as an exponent bump.
			// This is the last place where the unrounded blocktriple state can still change the target binade.
			if (fracbits == (1ull << cfloatType::fbits)) { // check for overflow
				if (biasedExponent == cfloatType::ALL_ONES_ES) {
					fracbits = cfloatType::INF_ENCODING; // project to INF
				}
				else {
					++biasedExponent;
					fracbits = 0;
				}
			}

			raw <<= es; // shift sign to make room for the exponent bits
			raw |= biasedExponent;
			//std::cout << "raw bits (exp)   " << to_binary(raw) << '\n';
			raw <<= cfloatType::fbits; // make room for the fraction bits
			//std::cout << "raw bits (s+exp) " << to_binary(raw) << '\n';
			raw |= fracbits;
			//std::cout << "raw bits (final) " << to_binary(raw) << '\n';
			tgt.setbits(raw);
//			std::cout << "raw bits (all)   " << to_binary(raw) << '\n';
			if constexpr (isSaturating) {
				// The source is finite here -- NaN, inf and zero returned above -- so an
				// infinite result is as much an overflow artifact as a NaN one. Rounding at
				// the all-ones exponent can land on either encoding depending on the
				// fraction bits: a saturating cfloat<8,4> gave 16*20 = 240 but 16*28 = inf.
				if (tgt.isnan() || tgt.isinf()) {
					if (src.sign()) {
						tgt.maxneg();	// map back to maxneg
					}
					else {
						tgt.maxpos();	// map back to maxpos
					}
				}
			}
			else {
				// when you get too far, map it back to +-inf: 
				// TBD: this doesn't appear to be the right algorithm to catch all overflow patterns
				if (tgt.isnan()) tgt.setinf(src.sign());	// map back to +-inf
			}
		}
		else {
			// compose the segments
			bool roundup = alignment.first;
			auto fracbits = src.significand();
			fracbits >>= static_cast<int>(rightShift);
			fracbits.setbit(cfloatType::fbits, false); // remove the hidden bit (matches narrow path: fracbits &= ALL_ONES_FR)

			// apply rounding (matches the bfbits < 65 path above)
			if (roundup) fracbits.increment();

			// check for rounding overflow: if the fraction carried into
			// the hidden-bit position, clear the fraction and bump the exponent
			if (fracbits.test(cfloatType::fbits)) {
				fracbits.clear();
				if (biasedExponent == cfloatType::ALL_ONES_ES) {
					// rounding overflowed beyond the maximum binade:
					// handle explicitly because the isnan() remap below
					// does not catch all configurations (e.g. hasMaxExpValues
					// with zero fraction is a valid finite encoding, not NaN)
					if constexpr (isSaturating) {
						if (src.sign()) tgt.maxneg(); else tgt.maxpos();
					}
					else {
						tgt.setinf(src.sign());
					}
					return;
				}
				else {
					++biasedExponent;
					++exponent;
				}
			}

			// copy the blocks that contain fraction bits
			tgt.clear();
			for (unsigned b = 0; b < btType::nrBlocks; ++b) {
				tgt.setblock(b, fracbits.block(b));
			}
			tgt.setsign(src.sign());
			// The exponent field comes from biasedExponent, which is 0 for a subnormal result. It
			// used to be setexponent(exponent), which cannot encode a scale below MIN_EXP_NORMAL:
			// only 2^(MIN_EXP_NORMAL - 1) happened to land on field 0, and deeper subnormals got a
			// garbage field -- cfloat<128,15> min normal * 2^-60 came out near 2^16000 (#1517).
			if (biasedExponent != 0 && !tgt.setexponent(static_cast<int>(biasedExponent) - cfloatType::EXP_BIAS)) {
				// std::cerr is not constexpr-callable; gate the diagnostic on
				// runtime context only. The constant-evaluator silently drops
				// the diagnostic but the enclosing branch is rare in practice
				// (only triggered when blocktriple bfbits >= 65 and the
				// computed exponent doesn't fit the cfloat config).
				if (!std::is_constant_evaluated()) {
					std::fprintf(stderr, "exponent value is out of range: %d\n", static_cast<int>(exponent));
				}
			}

			// saturation / overflow-to-inf handling (matches the bfbits < 65 path)
			if constexpr (isSaturating) {
				if (tgt.isnan() || tgt.isinf()) {
					if (src.sign()) {
						tgt.maxneg();
					}
					else {
						tgt.maxpos();
					}
				}
			}
			else {
				if (tgt.isnan()) tgt.setinf(src.sign());
			}
		}
	}
}


/// <summary>
/// An arbitrary, fixed-size floating-point number with configurable gradual under/overflow and saturation/non-saturation arithmetic.
/// Default configuration offers normal encoding and non-saturating arithmetic.
/// /// </summary>
/// <typeparam name="nbits">number of bits in the encoding</typeparam>
/// <typeparam name="es">number of exponent bits in the encoding</typeparam>
/// <typeparam name="bt">the type to use as storage class: one of [uint8_t|uint16_t|uint32_t|uint64_t]</typeparam>
/// <typeparam name="hasSubnormals">configure gradual underflow (==subnormals)</typeparam>
/// <typeparam name="hasMaxExpValues">reclaim max-exponent encodings as numeric values</typeparam>
/// <typeparam name="isSaturating">configure saturation arithmetic</typeparam>
template<unsigned _nbits, unsigned _es, typename bt = uint8_t,
	bool _hasSubnormals = false, bool _hasMaxExpValues = false, bool _isSaturating = false>
class cfloat {
public:
	static_assert(_nbits > _es + 1ull, "nbits is too small to accomodate the requested number of exponent bits");
	static_assert(_es < 21ull, "my God that is a big number, are you trying to break the Interweb?");
	static_assert(_es > 0, "number of exponent bits must be bigger than 0 to be a classic floating point number");
	// how do you assert on the condition that if es == 1 then subnormals and max-exponent values must be true?
	static constexpr bool     subsuper = (_hasSubnormals && _hasMaxExpValues);
	static constexpr bool     special = (subsuper ? true : (_es > 1));
	static_assert(special, "when es == 1, cfloat must have both subnormals and max-exponent values");
	static constexpr unsigned bitsInByte = 8u;
	static constexpr unsigned bitsInBlock = sizeof(bt) * bitsInByte;
	static_assert(bitsInBlock <= 64, "storage unit for block arithmetic needs to be <= uint64_t"); // TODO: carry propagation on uint64_t requires assembly code

	static constexpr unsigned nbits = _nbits;
	static constexpr unsigned es = _es;
	static constexpr unsigned fbits  = nbits - 1u - es;    // number of fraction bits excluding the hidden bit
	static constexpr unsigned fhbits = nbits - es;           // number of fraction bits including the hidden bit

	static constexpr uint64_t  storageMask = (0xFFFFFFFFFFFFFFFFull >> (64ull - bitsInBlock));
	static constexpr bt       BLOCK_MASK = bt(~0);
	static constexpr bt       ALL_ONES = bt(~0); // block type specific all 1's value
	static constexpr uint32_t ALL_ONES_ES = (0xFFFF'FFFFul >> (32 - es));
	static constexpr uint64_t topfbits = fbits % 64;
	static constexpr uint64_t FR_SHIFT = (topfbits > 0 ? (64 - topfbits) : 0);
	static constexpr uint64_t ALL_ONES_FR = (topfbits > 0 ? (0xFFFF'FFFF'FFFF'FFFFull >> FR_SHIFT) : 0ull); // special case for nbits <= 64
	// fraction bits of +-inf. Without max-exponent values the all-ones exponent binade holds no values
	// and inf is IEEE-754's: fraction 0, the encoding right after maxpos, every other pattern a NaN.
	// With max-exponent values the binade holds values, and inf is the pattern after maxpos at the top
	// of it, 0b...11...10, below the NaN 0b...11...11 (#1780)
	static constexpr uint64_t INF_ENCODING = (_hasMaxExpValues ? (ALL_ONES_FR & ~1ull) : 0ull);
	// NaN typing (#1896): without max-exponent values the whole all-ones-exponent binade except inf is NaN,
	// and the fraction MSB tells quiet (1) from signalling (0) as in IEEE-754. That needs fbits >= 2 so a
	// signalling NaN has a nonzero payload. Otherwise (max-exponent values, or fbits == 1) there are only
	// two NaN patterns, s.11..11.11..11, and the sign is the type: quiet = positive, signalling = negative.
	static constexpr bool ieeeNanTyping = !_hasMaxExpValues && (fbits >= 2u);

	static constexpr unsigned nrBlocks = 1u + ((nbits - 1ull) / bitsInBlock);
	static constexpr unsigned MSU = nrBlocks - 1u; // MSU == Most Significant Unit, as MSB is already taken
	static constexpr bt       MSU_MASK = (ALL_ONES >> (nrBlocks * bitsInBlock - nbits));
	static constexpr unsigned bitsInMSU = bitsInBlock - (nrBlocks * bitsInBlock - nbits);
	static constexpr unsigned fBlocks = 1ull + ((fbits - 1ull) / bitsInBlock); // nr of blocks with fraction bits
	static constexpr unsigned FSU = fBlocks - 1u;  // FSU = Fraction Significant Unit: the index of the block that contains the most significant fraction bits
	static constexpr bt       FSU_MASK = (ALL_ONES >> (fBlocks * bitsInBlock - fbits));
	static constexpr unsigned bitsInFSU = bitsInBlock - (fBlocks * bitsInBlock - fbits);

	static constexpr bt       SIGN_BIT_MASK = bt(bt(1ull) << ((nbits - 1ull) % bitsInBlock));
	static constexpr bt       LSB_BIT_MASK = bt(1ull);
	static constexpr bool     MSU_CAPTURES_EXP = (1ull + es) <= bitsInMSU;
	static constexpr unsigned EXP_SHIFT = (MSU_CAPTURES_EXP ? (1 == nrBlocks ? (nbits - 1ull - es) : (bitsInMSU - 1ull - es)) : 0);
	static constexpr bt       MSU_EXP_MASK = ((ALL_ONES << EXP_SHIFT) & ~SIGN_BIT_MASK) & MSU_MASK;
	static constexpr int      EXP_BIAS = ((1 << (es - 1u)) - 1l);
	static constexpr int      MAX_EXP = (es == 1) ? 1 : ((1 << es) - EXP_BIAS - 1);
	static constexpr int      MIN_EXP_NORMAL = 1 - EXP_BIAS;
	static constexpr int      MIN_EXP_SUBNORMAL = 1 - EXP_BIAS - int(fbits); // the scale of smallest ULP

	static constexpr bool     hasSubnormals   = _hasSubnormals;
	static constexpr bool     hasMaxExpValues = _hasMaxExpValues;
	static constexpr bool     isSaturating    = _isSaturating;
	typedef bt BlockType;

	// constructors
	cfloat() = default;
	cfloat(const cfloat&) = default;
	cfloat& operator=(const cfloat&) = default;

	// construct a cfloat from another
	template<unsigned nnbits, unsigned ees, typename bbt, bool ssub, bool ssup, bool ssat>
	cfloat(const cfloat<nnbits, ees, bbt, ssub, ssup, ssat>& rhs) noexcept : _block{} {
		if (rhs.isnan()) {
			setnan(rhs.isnan(NAN_TYPE_SIGNALLING) ? NAN_TYPE_SIGNALLING : NAN_TYPE_QUIET);
		}
		else if (rhs.isinf()) {
			setinf(rhs.sign());
		}
		else if (rhs.iszero()) {
			setzero();
			setsign(rhs.sign()); // a conversion keeps the sign of zero (#1901)
		}
		else {
			{
				// Full-precision path: create a blocktriple sized for the TARGET's
				// fraction width, pre-align the source fraction bits into it (with
				// proper rounding-bit collection), then let convert() handle
				// rounding and encoding.  The source is read through fraction_ull()
				// and at(), which do not depend on its block type, so this path serves
				// a source of any block type.  A different block type used to go
				// through double, which lost range and precision (#2087).
				constexpr unsigned srcFbits = nnbits - 1u - ees;
				using TgtBT = blocktriple<fbits, BlockTripleOperator::ADD, bt>;
				constexpr unsigned addRbits = TgtBT::rbits;
				TgtBT value;

				bool srcSign = rhs.sign();
				int srcScale = rhs.scale();

				if constexpr (srcFbits < 64 && (fbits + addRbits) < 64) {
					// Fast path: fits in uint64_t
					// Guard requires (fbits + addRbits) < 64 to prevent UB from
					// left-shift of amount (fbits + addRbits - srcFbits) >= 64.
					uint64_t srcRaw = rhs.fraction_ull();
					if (rhs.isnormal() || rhs.ismaxexpvalue()) {
						// Normal and max-exponent values both have a hidden bit
						srcRaw |= (1ull << srcFbits);
					}
					else {
						// Normalize subnormal: find leading 1, shift to hidden-bit position
						using SrcCfloat = cfloat<nnbits, ees, bbt, ssub, ssup, ssat>;
						srcScale = SrcCfloat::MIN_EXP_NORMAL;
						for (int i = static_cast<int>(srcFbits) - 1; i >= 0; --i) {
							if (srcRaw & (1ull << i)) {
								unsigned shift = srcFbits - static_cast<unsigned>(i);
								srcScale -= static_cast<int>(shift);
								srcRaw <<= shift;
								break;
							}
						}
					}
					// Align source hidden bit (at srcFbits) to target position (fbits + addRbits)
					uint64_t tgtRaw;
					if constexpr (srcFbits >= fbits + addRbits) {
						constexpr unsigned rshift = srcFbits - fbits - addRbits;
						if constexpr (rshift > 0) {
							uint64_t stickyMask = (1ull << rshift) - 1;
							bool sticky = (srcRaw & stickyMask) != 0;
							tgtRaw = srcRaw >> rshift;
							if (sticky) tgtRaw |= 1; // fold discarded bits into sticky
						}
						else {
							tgtRaw = srcRaw;
						}
					}
					else {
						constexpr unsigned lshift = fbits + addRbits - srcFbits;
						tgtRaw = srcRaw << lshift;
					}
					value.setsign(srcSign);
					value.setscale(srcScale);
					value.setbits(tgtRaw);
				}
				else {
					// Wide path: bit-by-bit copy with alignment.  A subnormal source is normalized
					// on the way: its leading 1 lands on the hidden-bit position and the scale
					// drops by the same shift, as in the fast path above.  Copying it unshifted
					// with scale MIN_EXP_NORMAL left the blocktriple unnormalized, and convert()
					// read the leading 1 as the hidden bit: every subnormal converted into a
					// format of 64 or more fraction bits came out wrong (#1725).
					const bool hidden = rhs.isnormal() || rhs.ismaxexpvalue();   // both carry a hidden bit
					int shift = 0;
					if (!hidden) {
						using SrcCfloat = cfloat<nnbits, ees, bbt, ssub, ssup, ssat>;
						int lead = static_cast<int>(srcFbits) - 1;
						while (lead >= 0 && !rhs.at(static_cast<unsigned>(lead))) --lead;
						shift = static_cast<int>(srcFbits) - lead;              // lead >= 0: rhs is nonzero
						srcScale = SrcCfloat::MIN_EXP_NORMAL - shift;
					}
					int offset = static_cast<int>(fbits + addRbits) - static_cast<int>(srcFbits) + shift;
					// Initialize radix via setbits, then overwrite significand
					value.setbits(0);
					bool sticky = false;
					for (unsigned i = 0; i < srcFbits; ++i) {
						bool v = rhs.at(i);
						if (!v) continue;
						int tgtBit = static_cast<int>(i) + offset;
						if (tgtBit >= 0 && tgtBit < static_cast<int>(TgtBT::bfbits)) {
							value.setbit(static_cast<unsigned>(tgtBit), true);
						}
						else if (tgtBit < 0) {
							sticky = true;
						}
					}
					if (sticky) value.setbit(0, true);
					if (hidden) value.setbit(static_cast<unsigned>(fbits + addRbits), true);
					value.setnormal(); // clear _zero flag set by setbits(0)
					value.setsign(srcSign);
					value.setscale(srcScale);
				}
				convert(value, *this);
			}
		}
	}

	// converting constructors
	constexpr cfloat(const std::string& stringRep) : _block{} { assign(stringRep); }
	// specific value constructor
	constexpr cfloat(const SpecificValue code) noexcept : _block{} {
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
		case SpecificValue::nar: // approximation as cfloats don't have a NaR
		case SpecificValue::qnan:
			setnan(NAN_TYPE_QUIET);
			break;
		case SpecificValue::snan:
			setnan(NAN_TYPE_SIGNALLING);
			break;
		}
	}

	constexpr cfloat(signed char iv)                    noexcept : _block{} { *this = iv; }
	constexpr cfloat(short iv)                          noexcept : _block{} { *this = iv; }
	constexpr cfloat(int iv)                            noexcept : _block{} { *this = iv; }
	constexpr cfloat(long iv)                           noexcept : _block{} { *this = iv; }
	constexpr cfloat(long long iv)                      noexcept : _block{} { *this = iv; }
	constexpr cfloat(char iv)                           noexcept : _block{} { *this = iv; }
	constexpr cfloat(unsigned short iv)                 noexcept : _block{} { *this = iv; }
	constexpr cfloat(unsigned int iv)                   noexcept : _block{} { *this = iv; }
	constexpr cfloat(unsigned long iv)                  noexcept : _block{} { *this = iv; }
	constexpr cfloat(unsigned long long iv)             noexcept : _block{} { *this = iv; }
	CONSTEXPRESSION cfloat(float iv)                    noexcept : _block{} { *this = iv; }
	// C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
	// carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
	template<stdfloat_type Real>
	constexpr cfloat(Real v) noexcept : cfloat(static_cast<stdfloat_carrier_t<Real>>(v)) {}
	template<stdfloat_type Real>
	constexpr cfloat& operator=(Real v) noexcept { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
	template<stdfloat_type Real> requires stdfloat_convertible<cfloat, Real, true>
	explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
	CONSTEXPRESSION cfloat(double iv)                   noexcept : _block{} { *this = iv; }

	// assignment operators
	constexpr cfloat& operator=(signed char rhs)        noexcept { return convert_signed_integer(rhs); }
	constexpr cfloat& operator=(short rhs)              noexcept { return convert_signed_integer(rhs); }
	constexpr cfloat& operator=(int rhs)                noexcept { return convert_signed_integer(rhs); }
	constexpr cfloat& operator=(long rhs)               noexcept { return convert_signed_integer(rhs); }
	constexpr cfloat& operator=(long long rhs)          noexcept { return convert_signed_integer(rhs); }

	// plain char is signed or unsigned by platform: convert it as what it is (#2087)
	constexpr cfloat& operator=(char rhs)               noexcept {
		if constexpr (std::is_signed_v<char>) return convert_signed_integer(static_cast<signed char>(rhs));
		else return convert_unsigned_integer(static_cast<unsigned char>(rhs));
	}
	constexpr cfloat& operator=(unsigned short rhs)     noexcept { return convert_unsigned_integer(rhs); }
	constexpr cfloat& operator=(unsigned int rhs)       noexcept { return convert_unsigned_integer(rhs); }
	constexpr cfloat& operator=(unsigned long rhs)      noexcept { return convert_unsigned_integer(rhs); }
	constexpr cfloat& operator=(unsigned long long rhs) noexcept { return convert_unsigned_integer(rhs); }

	BIT_CAST_CONSTEXPR cfloat& operator=(float rhs)     noexcept { return convert_ieee754(rhs); }
	BIT_CAST_CONSTEXPR cfloat& operator=(double rhs)    noexcept { return convert_ieee754(rhs); }

	// make conversions to native types explicit
	explicit constexpr operator int()                       const noexcept { return to_int(); }
	explicit constexpr operator long()                      const noexcept { return to_long(); }
	explicit constexpr operator long long()                 const noexcept { return to_long_long(); }
	explicit constexpr operator float()                     const noexcept { return to_native<float>(); }
	explicit constexpr operator double()                    const noexcept { return to_native<double>(); }

	// guard long double support to enable ARM and RISC-V embedded environments
#if LONG_DOUBLE_SUPPORT
	explicit constexpr operator long double()               const noexcept { return to_native<long double>(); }
	BIT_CAST_CONSTEXPR cfloat(long double iv)           noexcept : _block{} { *this = iv; }
	BIT_CAST_CONSTEXPR cfloat& operator=(long double rhs)  noexcept { return convert_ieee754(rhs); }
#endif

	// arithmetic operators
	// prefix operator
	constexpr inline cfloat operator-() const {
		cfloat tmp(*this);
		tmp._block[MSU] ^= SIGN_BIT_MASK;
		return tmp;
	}

	constexpr cfloat& operator+=(const cfloat& rhs) CFLOAT_EXCEPT {
#if CFLOAT_TRACE_ENABLED
		if constexpr (_trace_add) std::cout << "---------------------- ADD -------------------" << std::endl;
#endif
		// special case handling of the inputs
#if CFLOAT_THROW_ARITHMETIC_EXCEPTION
		if (isnan(NAN_TYPE_SIGNALLING) || rhs.isnan(NAN_TYPE_SIGNALLING)) {
			throw cfloat_operand_is_nan{};
		}
#endif
		// a NaN operand delivers a quiet NaN: a signalling one is an invalid operation (IEEE-754 6.2,
		// #1899) that throws above when exceptions are on; the significand path below has no NaN
		if (isnan() || rhs.isnan()) {
			setnan(NAN_TYPE_QUIET);
			return *this;
		}
		// normal + inf  = inf
		// normal + -inf = -inf
		// inf + normal = inf
		// inf + inf    = inf
		// inf + -inf    = qnan
		// -inf + normal = -inf
		// -inf + -inf   = -inf
		// -inf + inf    = qnan
		if (isinf()) {
			if (rhs.isinf()) {
				if (sign() != rhs.sign()) {
					setnan(NAN_TYPE_QUIET); // an invalid operation delivers a quiet NaN (IEEE-754 7.2, #1896)
				}
				return *this;
			}
			else {
				return *this;
			}
		}
		else {
			if (rhs.isinf()) {
				*this = rhs;
				return *this;
			}
		}

		if (iszero()) {
			if (rhs.iszero()) {
				// IEEE 754-2019 6.3: an exact zero sum of opposite-signed zeros is +0 under
				// round to nearest; the sum of two same-signed zeros keeps that sign
				bool negative = sign() && rhs.sign();
				setzero();
				setsign(negative);
				return *this;
			}
			*this = rhs;
			return *this;
		}
		if (rhs.iszero()) return *this;

		// arithmetic operation
		blocktriple<fbits, BlockTripleOperator::ADD, bt> a, b, sum;

		// transform the inputs into (sign,scale,significant) 
		normalizeAddition(a); 
		rhs.normalizeAddition(b);
		sum.add(a, b);

		convert(sum, *this);

		return *this;
	}
	constexpr cfloat& operator+=(double rhs) CFLOAT_EXCEPT {
		return *this += cfloat(rhs);
	}
	constexpr cfloat& operator-=(const cfloat& rhs) CFLOAT_EXCEPT {
#if CFLOAT_TRACE_ENABLED
		if constexpr (_trace_sub) std::cout << "---------------------- SUB -------------------" << std::endl;
#endif
		if (rhs.isnan()) 
			return *this += rhs;
		else 
			return *this += -rhs;
	}
	constexpr cfloat& operator-=(double rhs) CFLOAT_EXCEPT {
		return *this -= cfloat(rhs);
	}
	constexpr cfloat& operator*=(const cfloat& rhs) CFLOAT_EXCEPT {
#if CFLOAT_TRACE_ENABLED
		if constexpr (_trace_mul) std::cout << "---------------------- MUL -------------------\n";
#endif
		// special case handling of the inputs
#if CFLOAT_THROW_ARITHMETIC_EXCEPTION
		if (isnan(NAN_TYPE_SIGNALLING) || rhs.isnan(NAN_TYPE_SIGNALLING)) {
			throw cfloat_operand_is_nan{};
		}
#endif
		// a NaN operand delivers a quiet NaN: a signalling one is an invalid operation (IEEE-754 6.2,
		// #1899) that throws above when exceptions are on; the significand path below has no NaN
		if (isnan() || rhs.isnan()) {
			setnan(NAN_TYPE_QUIET);
			return *this;
		}
		//  inf * inf = inf
		//  inf * -inf = -inf
		// -inf * inf = -inf
		// -inf * -inf = inf
		//	0 * inf = -nan(ind)
		//	inf * 0 = -nan(ind)
		bool resultSign = sign() != rhs.sign();
		if (isinf()) {
			if (rhs.iszero()) {
				setnan(NAN_TYPE_QUIET);
			}
			else {
				setsign(resultSign);
			}
			return *this;
		}
		if (rhs.isinf()) {
			if (iszero()) {
				setnan(NAN_TYPE_QUIET);
			}
			else {
				setinf(resultSign);
			}
			return *this;
		}

		if (iszero() || rhs.iszero()) {			
			setzero();
			setsign(resultSign); // deal with negative 0
			return *this;
		}

		// arithmetic operation
		blocktriple<fbits, BlockTripleOperator::MUL, bt> a, b, product;

		// transform the inputs into (sign,scale,significant) 
		// triples of the correct width
		normalizeMultiplication(a);
		rhs.normalizeMultiplication(b);
		product.mul(a, b);
		convert(product, *this);
#if CFLOAT_TRACE_ENABLED

		if constexpr (_trace_mul) std::cout << to_binary(a) << " : " << a << " *\n" << to_binary(b) << " : " << b << " =\n" << to_binary(product) << " : " << product << '\n';
#endif
		return *this;
	}
	constexpr cfloat& operator*=(double rhs) CFLOAT_EXCEPT {
		return *this *= cfloat(rhs);
	}
	constexpr cfloat& operator/=(const cfloat& rhs) CFLOAT_EXCEPT {
#if CFLOAT_TRACE_ENABLED
		if constexpr (_trace_div) std::cout << "---------------------- DIV -------------------" << std::endl;
#endif
		// special case handling of the inputs
		// any NaN operand, quiet or signalling, delivers a quiet NaN (IEEE-754 6.2, #1899)
#if CFLOAT_THROW_ARITHMETIC_EXCEPTION
		// signalling NaNs throw, quiet NaNs propagate, and only then is a zero divisor an exception
		if (rhs.isnan(NAN_TYPE_SIGNALLING)) throw cfloat_divide_by_nan();
		if (isnan(NAN_TYPE_SIGNALLING)) throw cfloat_operand_is_nan();
		if (isnan(NAN_TYPE_QUIET) || rhs.isnan(NAN_TYPE_QUIET)) {
			setnan(NAN_TYPE_QUIET);
			return *this;
		}
		if (rhs.iszero()) throw cfloat_divide_by_zero();
#else
		// a NaN operand delivers a quiet NaN, a signalling one included (IEEE-754 6.2, #1899)
		if (isnan() || rhs.isnan()) {
			setnan(NAN_TYPE_QUIET);
			return *this;
		}
		if (rhs.iszero()) {
			if (iszero()) {
				// zero divide by zero yields quiet NaN (in MSVC it is labeled -nan(ind) for indeterminate)
				setnan(NAN_TYPE_QUIET);
			}
			else {
				// non-zero divide by zero yields INF
				bool resultSign = sign() != rhs.sign();
				setinf(resultSign);
			}
			return *this;
		}
#endif
		//  inf /  inf = -nan(ind)
		//  inf / -inf = -nan(ind)
		// -inf /  inf = -nan(ind)
		// -inf / -inf = -nan(ind)
		//	1.0 /  inf = 0
		bool resultSign = sign() != rhs.sign();
		if (isinf()) {
			if (rhs.isinf()) {
				// inf divide by inf yields quiet NaN (in MSVC it is labeled -nan(ind) for indeterminate)
				setnan(NAN_TYPE_QUIET);
				return *this;
			}
			else {
				// we stay an infinite but may change sign
				setsign(resultSign);
				return *this;
			}
		}
		else {
			if (rhs.isinf()) {
				setzero();
				setsign(resultSign);
				return *this;
			}
		}

		if (iszero()) {
			setzero();
			setsign(resultSign); // deal with negative 0
			return *this;
		}

		// arithmetic operation
		using BlockTriple = blocktriple<fbits, BlockTripleOperator::DIV, bt>;
		BlockTriple a, b, quotient;

		// transform the inputs into (sign,scale,significant) 
		// triples of the correct width
		normalizeDivision(a);
		rhs.normalizeDivision(b);
		quotient.div(a, b);
		quotient.setradix(BlockTriple::radix);
		convert(quotient, *this);
#if CFLOAT_TRACE_ENABLED

		if constexpr (_trace_div) std::cout << to_binary(a) << " : " << a << " /\n" << to_binary(b) << " : " << b << " =\n" << to_binary(quotient) << " : " << quotient << '\n';
#endif
		return *this;
	}
	constexpr cfloat& operator/=(double rhs) CFLOAT_EXCEPT {
		return *this /= cfloat(rhs);
	}
	constexpr cfloat& reciprocal() CFLOAT_EXCEPT {
		cfloat c = 1.0 / *this;
		return *this = c;
	}
	/// <summary>
	/// move to the next bit encoding modulo 2^nbits
	/// </summary>
	/// <typeparam name="bt"></typeparam>
	constexpr cfloat& operator++() {
		if constexpr (0 == nrBlocks) {
			return *this;
		}
		else if constexpr (1 == nrBlocks) {
			if (sign() && iszeroencoding()) setsign(false); // -0 steps like +0, to +minpos: its magnitude would wrap (#1901)
			if (sign()) {
				if (_block[MSU] == (SIGN_BIT_MASK | 1ul)) { // pattern: 1.00.001 = minneg
					_block[MSU] = 0; // pattern: 0.00.000 = +0 
				}
				else {
					--_block[MSU];
				}
				if constexpr (!hasSubnormals) {
					if (isdenormal()) {
						// special case, we need to jump past all the subnormal value encodings which puts us on 0
						_block[MSU] = 0; // pattern: 0.00.000 = +0
					}
				}
			}
			else {
				if constexpr (!hasSubnormals) {
					if (_block[MSU] == 0) {
						// special case, we need to jump past all the subnormal value encodings minus 1
						setfraction(0xFFFF'FFFF'FFFF'FFFFull);
					}
				}
				if ((_block[MSU] & (MSU_MASK >> 1)) == (MSU_MASK >> 1)) { // pattern: 0.11.111 = nan
					_block[MSU] |= SIGN_BIT_MASK; // pattern: 1.11.111 = snan : wrap to the other side of the encoding
				}
				else {
					++_block[MSU];
				}
			}
		}
		else {
			if (sign() && iszeroencoding()) setsign(false); // -0 steps like +0, to +minpos: its magnitude would wrap (#1901)
			if (sign()) {
				// special case: pattern: 1.00.001 = minneg transitions to pattern: 0.00.000 = +0 
				if (isminnegencoding()) {
					setzero();
				}
				else {
					//  1111 0000
					//  1110 1111
					bool borrow = true;
					for (unsigned i = 0; i < MSU; ++i) {
						if (borrow) {
							if ((_block[i] & storageMask) == 0) { // block will underflow
								--_block[i];
								borrow = true;
							}
							else {
								--_block[i];
								borrow = false;
							}
						}
					}
					if (borrow) {
						--_block[MSU];
					}
					if constexpr (!hasSubnormals) {
						if (isdenormal()) {
							// special case, we need to jump past all the subnormal value encodings which puts us on 0
							setzero(); // pattern: 0.00.000 = +0
						}
					}
				}
			}
			else {
				// special case: pattern 0.11.111 transitions to pattern 1.11.111, the next encoding;
				// setsign keeps it raw, as setnan would write a canonical NaN instead (#1896)
				if (isnanencoding()) {
					setsign(true);
				}
				else {
					if constexpr (!hasSubnormals) {
						if (iszero()) {
							// special case: jump past all the subnormal value encodings to normal minpos;
							// setfraction only reaches 64 fraction bits, so a carry would not reach the exponent of a wider format
							minpos();
							return *this;
						}
					}
					bool carry = true;
					for (unsigned i = 0; i < MSU; ++i) {
						if (carry) {
							if ((_block[i] & storageMask) == storageMask) { // block will overflow
								_block[i] = 0;
								carry = true;
							}
							else {
								++_block[i];
								carry = false;
							}
						}
					}
					if (carry) {
						++_block[MSU];
					}
				}
			}
		}
		return *this;
	}
	constexpr cfloat operator++(int) {
		cfloat tmp(*this);
		operator++();
		return tmp;
	}
	constexpr cfloat& operator--() {
		if constexpr (0 == nrBlocks) {
			return *this;
		}
		else if constexpr (1 == nrBlocks) {
			if (sign() && iszeroencoding()) setsign(false); // -0 steps like +0, to -minpos (#1901)
			if (sign()) {
				++_block[MSU];
			}
			else {
				// positive range
				if (_block[MSU] == 0) { // pattern: 0.00.000 = 0
					if constexpr (hasSubnormals) {
						_block[MSU] |= SIGN_BIT_MASK | bt(1u); // pattern: 1.00.001 = minneg 
					}
					else {
						// special case, we need to jump past all the subnormal value encodings
						setfraction(0xFFFF'FFFF'FFFF'FFFFull); // set to 0.00.11...11
						++_block[MSU]; // increment into 0.01.0000
						_block[MSU] |= SIGN_BIT_MASK; // set to 1.01.0000
					}
				}
				else {
					--_block[MSU];
				}
				if constexpr (!hasSubnormals) {
					if (isdenormal()) {
						// special case, we need to jump past all the subnormal value encodings which puts us on 0
						_block[MSU] = 0; // pattern: 0.00.000 = +0
					}
				}
			}
		}
		else {
			if (sign() && iszeroencoding()) setsign(false); // -0 steps like +0, to -minpos (#1901)
			if (sign()) {
				bool carry = true;
				for (unsigned i = 0; i < MSU; ++i) {
					if (carry) {
						if ((_block[i] & storageMask) == storageMask) { // block will overflow
							_block[i] = 0;
							carry = true;
						}
						else {
							++_block[i];
							carry = false;
						}
					}
				}
				if (carry) {
					++_block[MSU];
				}
			}
			else {
				// special case: pattern: 0.00.000 = +0 transitions to pattern: 1.00.001 = minneg
				if (iszeroencoding()) {
					if constexpr (hasSubnormals) {
						setsign(true);
						setbit(0, true);
					}
					else {
						// special case, we need to jump past all the subnormal value encodings 1.01.0000 = minneg normal
						setexponent(1 - EXP_BIAS);
						setsign(true);
					}
				}
				else {
					bool borrow = true;
					for (unsigned i = 0; i < MSU; ++i) {
						if (borrow) {
							if ((_block[i] & storageMask) == 0) { // block will underflow
								--_block[i];
								borrow = true;
							}
							else {
								--_block[i];
								borrow = false;
							}
						}
					}
					if (borrow) {
						--_block[MSU];
					}
					if constexpr (!hasSubnormals) {
						if (isdenormal()) {
							// special case, we need to jump past all the subnormal value encodings which puts us on 0
							setzero(); // pattern: 0.00.000 = +0
						}
					}
				}
			}
		}
		return *this;
	}
	constexpr cfloat operator--(int) {
		cfloat tmp(*this);
		operator--();
		return tmp;
	}

	// modifiers	
	constexpr void clear() noexcept {
		if constexpr (0 == nrBlocks) {
			return;
		}
		else if constexpr (1 == nrBlocks) {
			_block[0] = bt(0);
		}
		else if constexpr (2 == nrBlocks) {
			_block[0] = bt(0);
			_block[1] = bt(0);
		}
		else if constexpr (3 == nrBlocks) {
			_block[0] = bt(0);
			_block[1] = bt(0);
			_block[2] = bt(0);
		}
		else if constexpr (4 == nrBlocks) {
			_block[0] = bt(0);
			_block[1] = bt(0);
			_block[2] = bt(0);
			_block[3] = bt(0);
		}
		else if constexpr (5 == nrBlocks) {
			_block[0] = bt(0);
			_block[1] = bt(0);
			_block[2] = bt(0);
			_block[3] = bt(0);
			_block[4] = bt(0);
		}
		else if constexpr (6 == nrBlocks) {
			_block[0] = bt(0);
			_block[1] = bt(0);
			_block[2] = bt(0);
			_block[3] = bt(0);
			_block[4] = bt(0);
			_block[5] = bt(0);
		}
		else if constexpr (7 == nrBlocks) {
			_block[0] = bt(0);
			_block[1] = bt(0);
			_block[2] = bt(0);
			_block[3] = bt(0);
			_block[4] = bt(0);
			_block[5] = bt(0);
			_block[6] = bt(0);
		}
		else if constexpr (8 == nrBlocks) {
			_block[0] = bt(0);
			_block[1] = bt(0);
			_block[2] = bt(0);
			_block[3] = bt(0);
			_block[4] = bt(0);
			_block[5] = bt(0);
			_block[6] = bt(0);
			_block[7] = bt(0);
		}
		else {
			for (unsigned i = 0; i < nrBlocks; ++i) {
				_block[i] = bt(0);
			}
		}
	}
	constexpr void setzero() noexcept { clear(); }
	// block i of the IEEE-754 +inf encoding: the exponent bits set, fraction and sign clear
	// It is a mask of the encoding bits [fbits, nbits - 1) that fall in block i, built in O(1):
	// setinf, setnan and isinf call it per block, and isinf runs in every arithmetic operator,
	// so a per-bit loop made them O(nbits) (#2087).
	static constexpr bt ieee_inf_block(unsigned i) noexcept {
		const unsigned lo = i * bitsInBlock;
		const unsigned from = (fbits > lo ? fbits : lo);
		const unsigned to   = ((nbits - 1u) < lo + bitsInBlock ? (nbits - 1u) : lo + bitsInBlock);
		if (from >= to) return bt(0);
		return bt(low_bits_mask(to - lo) & ~low_bits_mask(from - lo));
	}
	// the low n bits of a block, n in [0, bitsInBlock]
	static constexpr bt low_bits_mask(unsigned n) noexcept {
		return (n >= bitsInBlock) ? bt(ALL_ONES) : bt((bt(1) << n) - 1u);
	}
	constexpr void setinf(bool sign = true) noexcept {
		// without max-exponent values inf is IEEE-754's 0b0'11...11'00...00 / 0b1'11...11'00...00 (#1780);
		// with them it is the pattern 0b0'11...11'11...10 for a +inf, and 0b1'11...11'11...110 for a -inf
		if constexpr (!hasMaxExpValues) {
			for (unsigned i = 0; i < nrBlocks; ++i) _block[i] = ieee_inf_block(i);
			if (sign) _block[MSU] |= SIGN_BIT_MASK;
		}
		else if constexpr (isSaturating && hasMaxExpValues) {
			// a saturating encoding with max-exponent values has no inf: that pattern is maxpos/maxneg,
			// and an infinity saturates to it
			if (sign) maxneg(); else maxpos();
		}
		else if constexpr (0 == nrBlocks) {
			return;
		}
		else if constexpr (1 == nrBlocks) {
			_block[MSU] = sign ? bt(MSU_MASK ^ LSB_BIT_MASK) : bt(~SIGN_BIT_MASK & (MSU_MASK ^ LSB_BIT_MASK));
		}
		else if constexpr (2 == nrBlocks) {
			_block[0] = BLOCK_MASK ^ LSB_BIT_MASK;
			_block[MSU] = sign ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
		}
		else if constexpr (3 == nrBlocks) {
			_block[0] = BLOCK_MASK ^ LSB_BIT_MASK;
			_block[1] = BLOCK_MASK;
			_block[MSU] = sign ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
		}
		else if constexpr (4 == nrBlocks) {
			_block[0] = BLOCK_MASK ^ LSB_BIT_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[MSU] = sign ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
		}
		else if constexpr (5 == nrBlocks) {
			_block[0] = BLOCK_MASK ^ LSB_BIT_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[3] = BLOCK_MASK;
			_block[MSU] = sign ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
		}
		else if constexpr (6 == nrBlocks) {
			_block[0] = BLOCK_MASK ^ LSB_BIT_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[3] = BLOCK_MASK;
			_block[4] = BLOCK_MASK;
			_block[MSU] = sign ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
		}
		else if constexpr (7 == nrBlocks) {
			_block[0] = BLOCK_MASK ^ LSB_BIT_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[3] = BLOCK_MASK;
			_block[4] = BLOCK_MASK;
			_block[5] = BLOCK_MASK;
			_block[MSU] = sign ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
		}
		else if constexpr (8 == nrBlocks) {
			_block[0] = BLOCK_MASK ^ LSB_BIT_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[3] = BLOCK_MASK;
			_block[4] = BLOCK_MASK;
			_block[5] = BLOCK_MASK;
			_block[6] = BLOCK_MASK;
			_block[MSU] = sign ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
		}
		else {
			_block[0] = BLOCK_MASK ^ LSB_BIT_MASK;
			for (unsigned i = 1; i < nrBlocks - 1; ++i) {
				_block[i] = BLOCK_MASK;
			}
			_block[MSU] = sign ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
		}	
	}
	constexpr void setnan(int NaNType = NAN_TYPE_SIGNALLING) noexcept {
		if constexpr (0 == nrBlocks) {
			return;
		}
		else if constexpr (ieeeNanTyping) {
			// IEEE-754 (#1896): exponent all ones, the fraction MSB (the quiet bit) set for a quiet NaN,
			// clear for a signalling NaN, whose payload is then the next bit: 0b0'11...11'10...00 and
			// 0b0'11...11'01...00, the patterns std::numeric_limits<float/double> use
			for (unsigned i = 0; i < nrBlocks; ++i) _block[i] = ieee_inf_block(i);
			setbit(NaNType == NAN_TYPE_SIGNALLING ? fbits - 2u : fbits - 1u, true);
			return;
		}
		// the NaN encoding is the pattern 0b0'11...11'11...11 for a quiet Nan, and 0b1'11...11'11...111 for a signalling NaN
		else if constexpr (1 == nrBlocks) {
			// fall through
		}
		else if constexpr (2 == nrBlocks) {
			_block[0] = BLOCK_MASK;
		}
		else if constexpr (3 == nrBlocks) {
			_block[0] = BLOCK_MASK;
			_block[1] = BLOCK_MASK;
		}
		else if constexpr (4 == nrBlocks) {
			_block[0] = BLOCK_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
		}
		else if constexpr (5 == nrBlocks) {
			_block[0] = BLOCK_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[3] = BLOCK_MASK;
		}
		else if constexpr (6 == nrBlocks) {
			_block[0] = BLOCK_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[3] = BLOCK_MASK;
			_block[4] = BLOCK_MASK;
		}
		else if constexpr (7 == nrBlocks) {
			_block[0] = BLOCK_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[3] = BLOCK_MASK;
			_block[4] = BLOCK_MASK;
			_block[5] = BLOCK_MASK;
		}
		else if constexpr (8 == nrBlocks) {
			_block[0] = BLOCK_MASK;
			_block[1] = BLOCK_MASK;
			_block[2] = BLOCK_MASK;
			_block[3] = BLOCK_MASK;
			_block[4] = BLOCK_MASK;
			_block[5] = BLOCK_MASK;
			_block[6] = BLOCK_MASK;
		}
		else {
			for (unsigned i = 0; i < nrBlocks - 1; ++i) {
				_block[i] = BLOCK_MASK;
			}
		}
		_block[MSU] = NaNType == NAN_TYPE_SIGNALLING ? MSU_MASK : bt(~SIGN_BIT_MASK & MSU_MASK);
	}
	// the value an operation delivers for this operand: a signalling NaN becomes the canonical quiet
	// NaN (IEEE-754 6.2, #1899), and everything else, a quiet NaN's sign and payload included, is kept
	constexpr cfloat quieted() const noexcept {
		if (!isnan(NAN_TYPE_SIGNALLING)) return *this;
		cfloat q{};
		q.setnan(NAN_TYPE_QUIET);
		return q;
	}
	constexpr void setsign(bool sign = true) {
		if (sign) {
			_block[MSU] |= SIGN_BIT_MASK;
		}
		else {
			_block[MSU] &= static_cast<bt>(~SIGN_BIT_MASK);
		}
	}
	constexpr bool setexponent(int scale) {
		if (scale < MIN_EXP_SUBNORMAL || scale > MAX_EXP) return false; // this scale cannot be represented
		if constexpr (nbits < 65) {
			uint32_t exponentBits = static_cast<uint32_t>(scale + EXP_BIAS);
			if (scale >= MIN_EXP_SUBNORMAL && scale < MIN_EXP_NORMAL) {
				// setexponent() only writes the encoding field. In the subnormal interval the true scale is carried
				// by a zero exponent field plus a left-shifted fraction, so callers must have already denormalized
				// the significand before asking for this exponent pattern.
				// we are a subnormal number: all exponent bits are 0
				exponentBits = 0;
			}
			setExponentField(exponentBits);
		}
		else {
			uint32_t exponentBits = static_cast<uint32_t>(scale + EXP_BIAS);
			setExponentField(exponentBits);
		}
		return true;
	}
	// write the es-bit exponent field from the low es bits of ebits, a limb at a time. Writing it
	// a bit at a time with setbit() was one of the costs behind #1919.
	constexpr void setExponentField(uint64_t ebits) noexcept {
		constexpr uint64_t fieldMask  = (1ull << es) - 1ull;   // es < 21
		constexpr unsigned lsb        = nbits - 1u - es;       // == fbits
		constexpr unsigned firstBlock = lsb / bitsInBlock;
		constexpr unsigned lastBlock  = (lsb + es - 1u) / bitsInBlock;
		ebits &= fieldMask;
		for (unsigned b = firstBlock; b <= lastBlock; ++b) {
			const unsigned origin = b * bitsInBlock;  // bit position of the limb's lsb
			uint64_t m{ 0 }, v{ 0 };
			if (origin >= lsb) { m = fieldMask >> (origin - lsb); v = ebits >> (origin - lsb); }
			else               { m = fieldMask << (lsb - origin); v = ebits << (lsb - origin); }  // lsb - origin < bitsInBlock
			const bt keep = static_cast<bt>(~static_cast<bt>(m));
			_block[b] = static_cast<bt>(static_cast<bt>(_block[b] & keep) | static_cast<bt>(v));
		}
	}
	constexpr void setfraction(uint64_t raw_bits) {
		// unoptimized as it is not meant to be an end-user API, it is a test API
		// raw_bits is uint64_t so can have at most 64 bits of fraction data
		constexpr unsigned bitsToSet = (fbits < 64) ? fbits : 64;
		uint64_t mask{ 1ull };
		for (unsigned i = 0; i < bitsToSet; ++i) {
			setbit(i, (mask & raw_bits));
			mask <<= 1;
		}
	}
	constexpr void setbit(unsigned i, bool v = true) noexcept {
		unsigned blockIndex = i / bitsInBlock;
		if (blockIndex < nrBlocks) {
			bt block = _block[blockIndex];
			bt null = bit_clear_mask<bt>(i, bitsInBlock);
			bt bit = bt(v ? 1 : 0);
			bt mask = bt(bit << (i % bitsInBlock));
			_block[blockIndex] = bt((block & null) | mask);
		}
	}
	constexpr cfloat& setbits(uint64_t raw_bits) noexcept {
		if constexpr (0 == nrBlocks) {
			return *this;
		}
		else if constexpr (1 == nrBlocks) {
			_block[0] = raw_bits & storageMask;
		}
		else if constexpr (2 == nrBlocks) {
			if constexpr (bitsInBlock < 64) {
				_block[0] = raw_bits & storageMask;
				raw_bits >>= bitsInBlock;
				_block[1] = raw_bits & storageMask;
			}
			else {
				_block[0] = raw_bits & storageMask;
				_block[1] = 0;
			}
		}
		else if constexpr (3 == nrBlocks) {
			if constexpr (bitsInBlock < 64) {
				_block[0] = raw_bits & storageMask;
				raw_bits >>= bitsInBlock;
				_block[1] = raw_bits & storageMask;
				raw_bits >>= bitsInBlock;
				_block[2] = raw_bits & storageMask;
			}
			else {
				_block[0] = raw_bits & storageMask;
				_block[1] = 0;
				_block[2] = 0;
			}
		}
		else if constexpr (4 == nrBlocks) {
			if constexpr (bitsInBlock < 64) {
				_block[0] = raw_bits & storageMask;
				raw_bits >>= bitsInBlock;
				_block[1] = raw_bits & storageMask;
				raw_bits >>= bitsInBlock;
				_block[2] = raw_bits & storageMask;
				raw_bits >>= bitsInBlock;
				_block[3] = raw_bits & storageMask;
			}
			else {
				_block[0] = raw_bits & storageMask;
				_block[1] = 0;
				_block[2] = 0;
				_block[3] = 0;
			}
		}
		else {
			if constexpr (bitsInBlock < 64) {
				for (unsigned i = 0; i < nrBlocks; ++i) {
					_block[i] = raw_bits & storageMask;
					raw_bits >>= bitsInBlock;
				}
			}
			else {
				_block[0] = raw_bits & storageMask;
				for (unsigned i = 1; i < nrBlocks; ++i) {
					_block[i] = 0;
				}
			}
		}
		_block[MSU] &= MSU_MASK; // enforce precondition for fast comparison by properly nulling bits that are outside of nbits
		return *this;
	}
	constexpr void setblock(unsigned b, bt data) noexcept {
		if (b < nrBlocks) _block[b] = data;
	}
	
	// create specific number system values of interest
	constexpr cfloat& maxpos() noexcept {
		if constexpr (isSaturating) {
			// in a saturating encoding with max-exponent values we are removing the Inf encoding pattern 0b0'11...11'11...10 for a +inf, 
			// and 0b1'11...11'11...110 for a -inf and using it as a value
			if constexpr (hasMaxExpValues) {
				// maximum positive value has this bit pattern: 0-1...1-111...110, that is, sign = 0, e = 11..11, f = 111...110
				clear();
				flip();
				setbit(nbits - 1ull, false); // sign = 0
				setbit(0ull, false); // bit0 = 0
			}
			else {
				// maximum positive value has this bit pattern: 0-11...10-111...111, that is, sign = 0, e = 11..10, f = 111...111
				clear();
				flip();
				setbit(fbits, false); // set least significant exponent bit to 0
				setbit(nbits - 1ull, false); // set sign to 0
			}
		}
		else {
			// inf is the encoding right after maxpos: 0b0'11...11'11...10 with max-exponent values,
			// 0b0'11...11'00...00 (IEEE-754) without them (#1780)
			if constexpr (hasMaxExpValues) {
				// maximum positive value has this bit pattern: 0-1...1-111...101, that is, sign = 0, e = 11..11, f = 111...101
				clear();
				flip();
				setbit(nbits - 1ull, false); // sign = 0
				setbit(1ull, false); // bit1 = 0
			}
			else {
				// maximum positive value has this bit pattern: 0-1...0-111...111, that is, sign = 0, e = 11..10, f = 111...111
				clear();
				flip();
				setbit(fbits, false); // set least significant exponent bit to 0
				setbit(nbits - 1ull, false); // set sign to 0
			}
		}
		return *this;
	}
	constexpr cfloat& minpos() noexcept {
		// minpos encoding is not impacted by saturating encodings, which only affects maxpos and inf
		if constexpr (hasSubnormals) {
			// minimum positive value has this bit pattern: 0-000-00...01, that is, sign = 0, e = 000, f = 00001
			clear();
			setbit(0);
		}
		else {
			// minimum positive value has this bit pattern: 0-001-00...0, that is, sign = 0, e = 001, f = 0000
			clear();
			setbit(fbits);
		}
		return *this;
	}
	constexpr cfloat& zero() noexcept {
		// the zero value
		clear();
		return *this;
	}
	constexpr cfloat& minneg() noexcept {
		// minneg encoding is not impacted by saturating encodings, which only affects maxpos and inf
		if constexpr (hasSubnormals) {
			// minimum negative value has this bit pattern: 1-000-00...01, that is, sign = 1, e = 00, f = 00001
			clear();
			setbit(nbits - 1ull);
			setbit(0);
		}
		else {
			// minimum negative value has this bit pattern: 1-001-00...0, that is, sign = 1, e = 001, f = 0000
			clear();
			setbit(fbits);
			setbit(nbits - 1ull);
		}
		return *this;
	}
	constexpr cfloat& maxneg() noexcept {
		if constexpr (isSaturating) {
			// in a saturating encoding with max-exponent values we are removing the Inf encoding pattern 0b0'11...11'11...10 for a +inf, 
			// and 0b1'11...11'11...110 for a -inf and using it as a value
			if constexpr (hasMaxExpValues) {
				// maximum negative value has this bit pattern: 1-1...1-111...110, that is, sign = 1, e = 1..1, f = 111...110
				clear();
				flip();
				setbit(0ull, false);
			}
			else {
				// maximum negative value has this bit pattern: 1-1...0-111...111, that is, sign = 1, e = 11..10, f = 111...111
				clear();
				flip();
				setbit(fbits, false);
			}
		}
		else {
			if constexpr (hasMaxExpValues) {
				// maximum negative value has this bit pattern: 1-1...1-111...101, that is, sign = 1, e = 1..1, f = 111...101
				clear();
				flip();
				setbit(1ull, false);
			}
			else {
				// maximum negative value has this bit pattern: 1-1...0-111...111, that is, sign = 1, e = 11..10, f = 111...111
				clear();
				flip();
				setbit(fbits, false);
			}
		}
		return *this;
	}


	/// <summary>
	/// assign an encoding given as a binary string
	/// </summary>
	/// <param name="str">"0b", then the sign, exponent and fraction bits with the three fields separated by '.';
	/// ' may separate digits. The bit count must match the type.</param>
	/// <returns>reference to this cfloat; on a malformed string it is left at zero and the reason is printed to stderr</returns>
	/// Clang doesn't support constexpr yet on string manipulations, so we need to make it conditional
	CONSTEXPRESSION cfloat& assign(const std::string& str) noexcept {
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
			std::fprintf(stderr, "number of bits in the string is %u and needs to be %u\n", nrBits, nbits);
			return *this;
		}
		if (nrDots != 2) {
			std::fprintf(stderr, "number of segment delimiters in string is %u and needs to be 2 for a cfloat<>\n", nrDots);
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
				signBits, exponentBits, fractionBits, static_cast<unsigned>(es), static_cast<unsigned>(fbits), "cfloat<>");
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
	constexpr bool sign() const noexcept { return (_block[MSU] & SIGN_BIT_MASK) == SIGN_BIT_MASK; }
	constexpr int  scale() const noexcept {
		int e{ 0 };
		if constexpr (MSU_CAPTURES_EXP) {
			e = static_cast<int>((_block[MSU] & ~SIGN_BIT_MASK) >> EXP_SHIFT);
			if (e == 0) {
				// subnormal scale is determined by fraction
				// subnormals: (-1)^s * 2^(2-2^(es-1)) * (f/2^fbits))
				e = (2l - (1l << (es - 1ull))) - 1;
				if constexpr (nbits > 2 + es) {
					for (unsigned i = nbits - 2ull - es; i > 0; --i) {
						if (test(i)) break;
						--e;
					}
				}
			}
			else {
				e -= EXP_BIAS;
			}
		}
		else {
			const uint64_t ebits = exponentField();
			if (ebits == 0) {
				// subnormal scale is determined by fraction
				// subnormals: (-1)^s * 2^(2-2^(es-1)) * (f/2^fbits))
				e = (2l - (1l << (es - 1ull))) - 1;
				if constexpr (nbits > 2 + es) {
					for (unsigned i = nbits - 2ull - es; i > 0; --i) {
						if (test(i)) break;
						--e;
					}
				}
			}
			else {
				e = static_cast<int>(ebits) - EXP_BIAS;
			}
		}
		return e;
	}
	constexpr bool isneg() const noexcept {
		if (isnan()) return false;
		return sign(); 
	}
	constexpr bool ispos() const noexcept { 
		if (isnan()) return false;
		return !sign(); 
	}
	constexpr bool iszero() const noexcept {
		// NOTE: this is a very specific design that makes the decsion that
		// for subnormal encodings found in a configuration that doesn't
		// support them, we assume that these values map to 0.
		if constexpr (hasSubnormals) {
			return iszeroencoding();
		}
		else { // all subnormals round to 0
			blockbinary<es, bt> ebits{};
			exponent(ebits);
			if (ebits.iszero()) return true; else return false;
		}
	}
	constexpr bool isone() const noexcept {
		// unbiased exponent = scale = 0, fraction = 0
		int s = scale();
		if (s == 0) {
			blockbinary<fbits, bt> f{};
			fraction(f);
			return f.iszero();
		}
		return false;
	}
	constexpr bool isinf(int InfType = INF_TYPE_EITHER) const noexcept {
		// the bit pattern of inf depends on the max-exponent value configuration, see setinf()
		bool isNegInf = false;
		bool isPosInf = false;
		if constexpr (0 == nrBlocks || (isSaturating && hasMaxExpValues)) {
			// a saturating encoding with max-exponent values has no inf: the Inf pattern is maxpos/maxneg
			(void)InfType;
			return false;
		}
		else if constexpr (!hasMaxExpValues) {
			// IEEE-754: all-ones exponent, zero fraction (#1780)
			bool isInf = (_block[MSU] & MSU_MASK & bt(~SIGN_BIT_MASK)) == ieee_inf_block(MSU);
			for (unsigned i = 0; isInf && i < MSU; ++i) isInf = (_block[i] == ieee_inf_block(i));
			const bool negative = (_block[MSU] & SIGN_BIT_MASK) != 0;
			isNegInf = isInf && negative;
			isPosInf = isInf && !negative;
		}
		else if constexpr (1 == nrBlocks) {
			isNegInf = (_block[MSU] & MSU_MASK) == (MSU_MASK ^ LSB_BIT_MASK);
			isPosInf = (_block[MSU] & MSU_MASK) == ((MSU_MASK ^ SIGN_BIT_MASK) ^ LSB_BIT_MASK);
		}
		else if constexpr (2 == nrBlocks) {
			bool isInf = (_block[0] == (BLOCK_MASK ^ LSB_BIT_MASK));
			isNegInf = isInf && ((_block[MSU] & MSU_MASK) == MSU_MASK);
			isPosInf = isInf && (_block[MSU] & MSU_MASK) == (MSU_MASK ^ SIGN_BIT_MASK);
		}
		else if constexpr (3 == nrBlocks) {
			bool isInf = (_block[0] == (BLOCK_MASK ^ LSB_BIT_MASK)) && (_block[1] == BLOCK_MASK);
			isNegInf = isInf && ((_block[MSU] & MSU_MASK) == MSU_MASK);
			isPosInf = isInf && (_block[MSU] & MSU_MASK) == (MSU_MASK ^ SIGN_BIT_MASK);
		}
		else if constexpr (4 == nrBlocks) {
			bool isInf = (_block[0] == (BLOCK_MASK ^ LSB_BIT_MASK)) && (_block[1] == BLOCK_MASK) && (_block[2] == BLOCK_MASK);
			isNegInf = isInf && ((_block[MSU] & MSU_MASK) == MSU_MASK);
			isPosInf = isInf && (_block[MSU] & MSU_MASK) == (MSU_MASK ^ SIGN_BIT_MASK);
		}
		else {
			bool isInf = (_block[0] == (BLOCK_MASK ^ LSB_BIT_MASK));
			for (unsigned i = 1; i < nrBlocks - 1; ++i) {
				if (_block[i] != BLOCK_MASK) {
					isInf = false;
					break;
				}
			}
			isNegInf = isInf && ((_block[MSU] & MSU_MASK) == MSU_MASK);
			isPosInf = isInf && (_block[MSU] & MSU_MASK) == (MSU_MASK ^ SIGN_BIT_MASK);
		}

		return (InfType == INF_TYPE_EITHER ? (isNegInf || isPosInf) :
			(InfType == INF_TYPE_NEGATIVE ? isNegInf :
				(InfType == INF_TYPE_POSITIVE ? isPosInf : false)));
	}
	constexpr bool isnan(int NaNType = NAN_TYPE_EITHER) const noexcept {
		if constexpr (hasMaxExpValues) {
			return isnanencoding(NaNType);
		}
		else {
			if (ismaxexpvalue()) {
				// all these max-exponent encodings are NANs, except for the encoding representing INF
				bool isNaN = isinf() ? false : true;
				// the type is the quiet bit, as in IEEE-754 (#1896), or the sign when the fraction is too
				// short to hold a quiet bit and a nonzero signalling payload
				bool isQuiet = ieeeNanTyping ? at(fbits - 1u) : !sign();
				bool isSigNaN = isNaN && !isQuiet;
				bool isQuietNaN = isNaN && isQuiet;
				return (NaNType == NAN_TYPE_EITHER ? (isNaN) :
					(NaNType == NAN_TYPE_SIGNALLING ? isSigNaN :
						(NaNType == NAN_TYPE_QUIET ? isQuietNaN : false)));
			}
			else {
				return false;
			}
		}
	}
	// iszeroencoding returns true if it finds a pure -0 or +0 pattern and returns false otherwise
	constexpr bool iszeroencoding() const noexcept {
		if constexpr (0 == nrBlocks) {
			return true;
		}
		else if constexpr (1 == nrBlocks) {
			return (_block[MSU] & ~SIGN_BIT_MASK) == 0;
		}
		else if constexpr (2 == nrBlocks) {
			return (_block[0] == 0) && (_block[MSU] & ~SIGN_BIT_MASK) == 0;
		}
		else if constexpr (3 == nrBlocks) {
			return (_block[0] == 0) && _block[1] == 0 && (_block[MSU] & ~SIGN_BIT_MASK) == 0;
		}
		else if constexpr (4 == nrBlocks) {
			return (_block[0] == 0) && _block[1] == 0 && _block[2] == 0 && (_block[MSU] & ~SIGN_BIT_MASK) == 0;
		}
		else {
			for (unsigned i = 0; i < nrBlocks - 1; ++i) if (_block[i] != 0) return false;
			return (_block[MSU] & ~SIGN_BIT_MASK) == 0;
		}
	}
	// isminnegencoding returns true if it find the pattern 1.00.00001 and returns false otherwise
	constexpr bool isminnegencoding() const noexcept {
		if constexpr (0 == nrBlocks) {
			return false;
		}
		else if constexpr (1 == nrBlocks) {
			return (_block[MSU] == bt(SIGN_BIT_MASK | 1ul));   // both bits, nothing else (#2087)
		}
		else if constexpr (2 == nrBlocks) {
			return ((_block[0] == 1ul) && (_block[1] == SIGN_BIT_MASK));
		}
		else if constexpr (3 == nrBlocks) {
			return ((_block[0] == 1ul) && (_block[1] == 0) && (_block[2] == SIGN_BIT_MASK));
		}
		else if constexpr (4 == nrBlocks) {
			return ((_block[0] == 1ul) && (_block[1] == 0) && (_block[2] == 0) && (_block[3] == SIGN_BIT_MASK));
		}
		else {
			if (_block[0] != 1ul) return false;
			for (unsigned i = 1; i < MSU; ++i) if (_block[i] != 0) return false;   // every block between (#2087)
			return (_block[MSU] == SIGN_BIT_MASK);
		}
	}
	constexpr bool isnanencoding(int NaNType = NAN_TYPE_EITHER) const noexcept {
		// the bit encoding of NaN is independent of the gradual overflow configuration
		bool isNaN = true;
		bool isNegNaN = false;
		bool isPosNaN = false;

		if constexpr (0 == nrBlocks) {
			return false;
		}
		else if constexpr (1 == nrBlocks) {
		}
		else if constexpr (2 == nrBlocks) {
			isNaN = (_block[0] == BLOCK_MASK);
		}
		else if constexpr (3 == nrBlocks) {
			isNaN = (_block[0] == BLOCK_MASK) && (_block[1] == BLOCK_MASK);
		}
		else if constexpr (4 == nrBlocks) {
			isNaN = (_block[0] == BLOCK_MASK) && (_block[1] == BLOCK_MASK) && (_block[2] == BLOCK_MASK);
		}
		else {
			for (unsigned i = 0; i < nrBlocks - 1; ++i) {
				if (_block[i] != BLOCK_MASK) {
					isNaN = false;
					break;
				}
			}
		}
		isNegNaN = isNaN && ((_block[MSU] & MSU_MASK) == MSU_MASK);
		isPosNaN = isNaN && (_block[MSU] & MSU_MASK) == (MSU_MASK ^ SIGN_BIT_MASK);

		return (NaNType == NAN_TYPE_EITHER ? (isNegNaN || isPosNaN) :
			(NaNType == NAN_TYPE_SIGNALLING ? isNegNaN :
				(NaNType == NAN_TYPE_QUIET ? isPosNaN : false)));
	}
	// isnormal returns true if 0 or exponent bits are not all zero or one, false otherwise
	constexpr bool isnormal() const noexcept {
		if (iszeroencoding()) return false; // zero is not a normal number (matches std::isnormal / IEEE classification)
		const uint64_t e = exponentField();
		return e != 0 && e != ((1ull << es) - 1ull);
	}
	// isdenormal returns true if exponent bits are all zero, false otherwise
	constexpr bool isdenormal() const noexcept {
		if (iszeroencoding()) return false; // filter out the one special case
		return exponentField() == 0;
	}
	// ismaxexpvalue returns true if exponent bits are all one, false otherwise
	constexpr bool ismaxexpvalue() const noexcept {
		return exponentField() == ((1ull << es) - 1ull);
	}
	// isinteger is TBD
	constexpr bool isinteger() const noexcept { return false; } // return (floor(*this) == *this) ? true : false; }
	
	template<typename NativeReal>
	constexpr bool inrange(NativeReal v) const noexcept {
		// the valid range for this cfloat includes the interval between 
		// maxpos and the value that would round down to maxpos
		bool bIsInRange = true;		
		if (v > 0) {
			cfloat c(SpecificValue::maxpos);
			cfloat<nbits + 1, es, BlockType, hasSubnormals, hasMaxExpValues, isSaturating> d{};
			d = NativeReal(c);
			++d;
			if (v >= NativeReal(d)) bIsInRange = false;
		}
		else {
			cfloat c(SpecificValue::maxneg);
			cfloat<nbits + 1, es, BlockType, hasSubnormals, hasMaxExpValues, isSaturating> d{};
			d = NativeReal(c);
			--d;
			if (v <= NativeReal(d)) bIsInRange = false;
		}

		return bIsInRange;
	}
	constexpr bool test(unsigned bitIndex) const noexcept {
		return at(bitIndex);
	}
	constexpr bool at(unsigned bitIndex) const noexcept {
		if (bitIndex < nbits) {
			// in bounds: bitIndex < nbits => index <= nrBlocks-1. The pragma silences a
			// GCC -fipa-icf false positive; see utility/icf_array_bounds.hpp.
			UNIVERSAL_ICF_ARRAY_BOUNDS_PUSH
			bt word = _block[bitIndex / bitsInBlock];
			UNIVERSAL_ICF_ARRAY_BOUNDS_POP
			bt mask = bt(1ull << (bitIndex % bitsInBlock));
			return (word & mask);
		}
		return false;
	}
	constexpr uint8_t nibble(unsigned n) const noexcept {
		if (n < (1 + ((nbits - 1) >> 2))) {
			bt word = _block[(n * 4) / bitsInBlock];
			int nibbleIndexInWord = int(n % (bitsInBlock >> 2ull));
			bt mask = bt(0xF << (nibbleIndexInWord * 4));
			bt nibblebits = bt(mask & word);
			return uint8_t(nibblebits >> (nibbleIndexInWord * 4));
		}
		return 0;
	}
	constexpr bt block(unsigned b) const noexcept {
		if (b < nrBlocks) {
			return _block[b];
		}
		return 0;
	}

	constexpr void sign(bool& s) const {
		s = sign();
	}
	// the es-bit exponent field as an unsigned integer, gathered a limb at a time. Copying it bit by
	// bit with at() (and reading it back through blockbinary::to_ull(), another bit loop) put two
	// es-iteration loops into every isnormal()/isdenormal()/scale() of a cfloat whose field
	// straddles limbs, several per add. That made cfloat<196,19> with uint32_t/uint64_t limbs and
	// cfloat<128,15,uint8_t> 3x to 5x slower than the widths around them (#1919).
	constexpr uint64_t exponentField() const noexcept {
		constexpr unsigned lsb        = nbits - 1u - es;  // == fbits
		constexpr unsigned firstBlock = lsb / bitsInBlock;
		constexpr unsigned lastBlock  = (lsb + es - 1u) / bitsInBlock;
		uint64_t raw{ 0 };
		for (unsigned b = firstBlock; b <= lastBlock; ++b) {
			const uint64_t limb   = static_cast<uint64_t>(_block[b]);
			const unsigned origin = b * bitsInBlock;  // bit position of the limb's lsb
			if (origin >= lsb) raw |= (limb << (origin - lsb));  // origin - lsb < es < 21
			else               raw |= (limb >> (lsb - origin));  // lsb - origin < bitsInBlock
		}
		return raw & ((1ull << es) - 1ull);  // drops the sign and anything above the field
	}
	constexpr void exponent(blockbinary<es, bt>& e) const {
		e.clear();
		if constexpr (0 == nrBlocks) return;
		else if constexpr (1 == nrBlocks) {
			bt ebits = bt(_block[MSU] & ~SIGN_BIT_MASK);
			e.setbits(uint64_t(ebits >> EXP_SHIFT));
		}
		else if constexpr (nrBlocks > 1) {
			if (MSU_CAPTURES_EXP) {
				bt ebits = bt(_block[MSU] & ~SIGN_BIT_MASK);
				e.setbits(uint64_t(ebits >> ((nbits - 1ull - es) % bitsInBlock)));
			}
			else {
				e.setbits(exponentField());  // the field straddles limbs
			}
		}
	}
	template<unsigned targetFractionBits>
	constexpr blockbinary<targetFractionBits, bt>& fraction(blockbinary<targetFractionBits, bt>& f) const {
		static_assert(targetFractionBits >= fbits, "target blockbinary is too small and can't receive all fraction bits");
		f.clear();
		if constexpr (0 == nrBlocks) return f;
		else if constexpr (1 == nrBlocks) {
			bt fraction = bt(_block[MSU] & ~MSU_EXP_MASK);
			f.setbits(fraction);
		}
		else if constexpr (nrBlocks > 1) {
			// a limb at a time: the fraction is the low fbits of the encoding (#2087)
			for (unsigned i = 0; i < fBlocks && i < nrBlocks; ++i) {
				bt limb = _block[i];
				if (i == fBlocks - 1u) limb = bt(limb & low_bits_mask(bitsInFSU));
				f.setblock(i, limb);
			}
		}
		return f;
	}
	// bits [lo, lo + n) of the significand as an integer, n <= 64.  Index i < fbits is fraction
	// bit i; index fbits is the hidden bit when withHidden; indices below 0 or above are zero, so
	// a negative lo scales the window up.  Gathered a limb at a time (#2087).
	constexpr uint64_t significand_window(int lo, unsigned n, bool withHidden) const noexcept {
		if (n == 0) return 0;
		uint64_t w{ 0 };
		const int hi = lo + static_cast<int>(n);   // exclusive
		const int from = (lo > 0 ? lo : 0);
		const int to = (hi < static_cast<int>(fbits) ? hi : static_cast<int>(fbits));
		for (int b = from; b < to; ) {
			const unsigned limb = static_cast<unsigned>(b) / bitsInBlock;
			if (limb >= nrBlocks) break;   // b < fbits keeps limb in range; this tells the compiler so
			const unsigned off  = static_cast<unsigned>(b) % bitsInBlock;
			unsigned take = bitsInBlock - off;
			if (take > static_cast<unsigned>(to - b)) take = static_cast<unsigned>(to - b);
			const uint64_t part = (static_cast<uint64_t>(_block[limb]) >> off) & (take >= 64 ? ~0ull : ((1ull << take) - 1ull));
			w |= part << static_cast<unsigned>(b - lo);
			b += static_cast<int>(take);
		}
		if (withHidden && static_cast<int>(fbits) >= lo && static_cast<int>(fbits) < hi) w |= 1ull << static_cast<unsigned>(static_cast<int>(fbits) - lo);
		return w;
	}
	// true when a fraction bit below index idx is set
	constexpr bool fraction_bits_below(int idx) const noexcept {
		if (idx <= 0) return false;
		const unsigned top = (idx < static_cast<int>(fbits) ? static_cast<unsigned>(idx) : fbits);
		const unsigned full = top / bitsInBlock;
		for (unsigned i = 0; i < full; ++i) if (_block[i] != 0) return true;
		const unsigned rest = top % bitsInBlock;
		return rest != 0 && full < nrBlocks && (_block[full] & low_bits_mask(rest)) != 0;
	}
	// the fraction bits as an integer; 0 when they do not fit in 64 bits.  Only the blocks that start
	// below fbits are read, so every shift is below 64: the per-block shifts shifted a 64-bit limb by
	// 64, which is undefined (#2087).  normalize() calls this for every operand, so it stays a fixed,
	// unrollable sequence of shifts.
	constexpr uint64_t fraction_ull() const {
		if constexpr (fbits <= 64u) {
			constexpr unsigned usedBlocks = (fbits + bitsInBlock - 1u) / bitsInBlock;
			uint64_t raw{ 0 };
			for (unsigned i = 0; i < usedBlocks; ++i) raw |= static_cast<uint64_t>(_block[i]) << (i * bitsInBlock);
			if constexpr (fbits < 64u) raw &= (uint64_t(1) << fbits) - 1u;
			return raw;
		}
		else return 0;
	}
	// construct the significant from the encoding, returns normalization offset
	constexpr unsigned significant(blockbinary<fhbits, bt>& s, bool isNormal = true) const {
		unsigned shift = 0;
		if (iszero()) return 0;
		if constexpr (0 == nrBlocks) return 0;
		else if constexpr (1 == nrBlocks) {
			bt significant = bt(_block[MSU] & ~MSU_EXP_MASK & ~SIGN_BIT_MASK);
			if (isNormal) {
				significant |= (bt(0x1ul) << fbits);
			}
			else {
				unsigned msb = find_msb(significant);
//				std::cout << "msb : " << msb << " : fhbits : " << fhbits << " : " << to_binary(significant, true) << std::endl;
				shift = fhbits - msb;
				significant <<= shift;
			}
			s.setbits(significant);
		}
		else if constexpr (nrBlocks > 1) {
			s.clear();
			if (isNormal) {
				// a limb at a time (#2087)
				for (unsigned i = 0; i < fBlocks && i < nrBlocks; ++i) {
					bt limb = _block[i];
					if (i == fBlocks - 1u) limb = bt(limb & low_bits_mask(bitsInFSU));
					s.setblock(i, limb);
				}
				s.setbit(fbits);
			}
			else {
				// Find the MSB of the subnormal: 
				unsigned msb = 0;
				for (unsigned i = 0; i < fbits; ++i) { // msb protected from not being assigned through iszero test at prelude of function
					msb = fbits - 1ull - i;
					if (test(msb)) break;
				}
				//      m-----lsb
				// h00001010101
				// 101010100000
				for (unsigned i = 0; i <= msb; ++i) {
					s.setbit(fbits - msb + i, at(i));
				}
				shift = fhbits - msb;
			}
		}
		return shift;
	}
	template<unsigned targetbits>
	constexpr void bits(blockbinary<targetbits, bt>& b) const {
		unsigned upperbound = (nbits > targetbits ? targetbits : nbits);
		b.clear();
		for (unsigned i = 0; i < upperbound; ++i) { b.setbit(i, at(i)); }
	}

	// casts to native integers follow the rule in shared/integer_cast.hpp (#2073, #2087, #2104):
	// truncate toward zero, exactly at every width, saturate a value past the range (inf
	// included) to +/-max() (an unsigned type to [0, max() - 1]), and give the integer NaR for a
	// NaN (min(), max() for an unsigned type).
	// They used to cast a double, which lost the bits past 53 and saturated through it.
	template<typename Integer>
	constexpr Integer to_integer() const noexcept {
		static_assert(std::is_integral_v<Integer>, "to_integer needs an integer type");
		if (isnan()) return integer_nar<Integer>();
		if (isinf()) return integer_saturate<Integer>(sign());
		if (iszero()) return Integer(0);
		// the significand's weight: bit fbits (the hidden bit, when there is one) is 2^E
		const bool hidden = isnormal() || ismaxexpvalue();
		const int E = hidden ? scale() : MIN_EXP_NORMAL;
		if (E < 0) return Integer(0);                         // |x| < 1
		bool overflow = (E >= 64);
		uint64_t mag{ 0 };
		if (!overflow) mag = significand_window(static_cast<int>(fbits) - E, static_cast<unsigned>(E) + 1u, hidden);
		return integer_from_magnitude<Integer>(sign(), overflow, mag);
	}
	constexpr int to_int() const noexcept { return to_integer<int>(); }
	constexpr long to_long() const noexcept { return to_integer<long>(); }
	constexpr long long to_long_long() const noexcept { return to_integer<long long>(); }

	// transform an cfloat to a native C++ floating-point. We are using the native
	// precision to compute, which means that all sub-values need to be representable 
	// by the native precision.
	// A more accurate approximation would require an adaptive precision algorithm
	// with a final rounding step.
	template<typename TargetFloat>
	constexpr
	TargetFloat to_native() const { 
		TargetFloat v{ 0.0 };
		if (iszero()) {
			// the optimizer might destroy the sign
			return sign() ? -TargetFloat(0) : TargetFloat(0);
		}
		else if (isnan()) {
			v = isnan(NAN_TYPE_SIGNALLING) ? std::numeric_limits<TargetFloat>::signaling_NaN() : std::numeric_limits<TargetFloat>::quiet_NaN();
		}
		else if (isinf()) {
			v = sign() ? -std::numeric_limits<TargetFloat>::infinity() : std::numeric_limits<TargetFloat>::infinity();
		}
		else if constexpr (!std::numeric_limits<TargetFloat>::is_iec559 || std::numeric_limits<TargetFloat>::digits == 106) {
			// a target that is not an IEEE-754 binary format -- IBM double-double long double on POWER,
			// which gcc reports as is_iec559 although no IEEE format has 106 digits -- has no fixed
			// precision to round to, and its additions are not exact.  The fraction is summed bit by
			// bit, which is exact whenever the cfloat's bits fit the target.
			TargetFloat f{ 0 };
			TargetFloat fbit{ 0.5 };
			for (int i = static_cast<int>(fbits) - 1; i >= 0; --i) {
				f += at(static_cast<unsigned>(i)) ? fbit : TargetFloat(0);
				fbit *= TargetFloat(0.5);
			}
			if (isnormal() || ismaxexpvalue()) {
				v = constexpr_ldexp(TargetFloat(1.0) + f, scale());
			}
			else {
				if constexpr (!hasSubnormals) return sign() ? -TargetFloat(0) : TargetFloat(0);
				v = constexpr_ldexp(f, MIN_EXP_NORMAL);   // f is already f / 2^fbits
			}
			v = sign() ? -v : v;
		}
		else {
			// Round once, to nearest even, at TargetFloat's precision -- reduced where the result is
			// subnormal there.  The kept bits are exact in TargetFloat (at most digits of them), so
			// only the explicit rounding step rounds.  Summing the fraction bit by bit in TargetFloat
			// rounded at every bit past its precision, and then again (#2087).
			const bool hidden = isnormal() || ismaxexpvalue();
			int lead = static_cast<int>(fbits);   // significand index of the leading 1
			int E = 0;                            // its weight is 2^E
			if (hidden) {
				E = scale();
			}
			else {
				if constexpr (!hasSubnormals) {
					// the encoding has no subnormals: an all-zeros exponent field is a zero
					return sign() ? -TargetFloat(0) : TargetFloat(0);
				}
				lead = -1;
				for (int i = static_cast<int>(fBlocks) - 1; i >= 0 && lead < 0; --i) {
					bt limb = _block[i];
					if (i == static_cast<int>(fBlocks) - 1) limb = bt(limb & low_bits_mask(bitsInFSU));
					for (int j = static_cast<int>(bitsInBlock) - 1; j >= 0; --j) {
						if ((limb >> j) & 1u) { lead = i * static_cast<int>(bitsInBlock) + j; break; }
					}
				}
				E = MIN_EXP_NORMAL - (static_cast<int>(fbits) - lead);
			}
			constexpr int p = std::numeric_limits<TargetFloat>::digits;
			constexpr int emin = std::numeric_limits<TargetFloat>::min_exponent - 1;   // exponent of the smallest normal
			int keep = (E < emin) ? p - (emin - E) : p;
			if (keep < 0) {
				// below half the smallest subnormal
				return sign() ? -TargetFloat(0) : TargetFloat(0);
			}
			TargetFloat q{ 0 };
			uint64_t chunk{ 0 };
			int top = lead + 1;
			for (int remaining = keep; remaining > 0; ) {
				const int take = (remaining > 32 ? 32 : remaining);
				chunk = significand_window(top - take, static_cast<unsigned>(take), hidden);
				q = q * TargetFloat(static_cast<uint64_t>(1ull << take)) + TargetFloat(chunk);
				top -= take;
				remaining -= take;
			}
			const bool lsb    = (keep > 0) && ((chunk & 1u) != 0);
			const bool round  = significand_window(lead - keep, 1u, hidden) != 0;
			const bool sticky = fraction_bits_below(lead - keep);
			if (round && (sticky || lsb)) q += TargetFloat(1);
			v = constexpr_ldexp(q, E - keep + 1);
			v = sign() ? -v : v;
		}
		return v;
	}

	// convert a cfloat to a blocktriple with the fraction format 1.ffff
	// we are using the same block type so that we can use block copies to move bits around.
	// Since we tend to have at least two exponent bits, this will lead to
	// most cfloat<->blocktriple cases being efficient as the block types are aligned.
	// The relationship between the source cfloat and target blocktriple is not
	// arbitrary, enforce it by setting the blocktriple fbits to the cfloat's (nbits - es - 1)
	template<typename TargetBlockType = bt>
	constexpr void normalize(blocktriple<fbits, BlockTripleOperator::REP, TargetBlockType>& tgt) const {
		// test special cases
		if (isnan()) {
			tgt.setnan(isnan(NAN_TYPE_SIGNALLING)); // a blocktriple carries the NaN type in its sign
		}
		else if (isinf()) {
			tgt.setinf(sign());
		}
		else if (iszero()) {
			tgt.setzero();
		}
		else {
			tgt.setnormal(); // a blocktriple is always normalized
			int scale = this->scale();
			tgt.setsign(sign());
			tgt.setscale(scale);
			// set significant
			// we are going to unify to the format 01.ffffeeee
			// where 'f' is a fraction bit, and 'e' is an extension bit
			// so that normalize can be used to generate blocktriples for add/sub/mul/div/sqrt
			if (isnormal() || ismaxexpvalue()) {
				// normal encoding or max-exponent encoding (hasMaxExpValues=true):
				// significand has a hidden bit at position fbits
				if constexpr (fbits < 64) { // max 63 bits of fraction to yield 64bit of raw significant bits
					uint64_t raw = fraction_ull();
					raw |= (1ull << fbits);
					tgt.setbits(raw);
				}
				else {
					blockcopy(tgt);
					tgt.setbit(fbits);
				}
			}
			else { // it is a subnormal encoding in this target cfloat
				int shift = MIN_EXP_NORMAL - scale;
				if (shift < 0) shift = 0; // guard against negative shifts
				// Stored subnormals have no hidden bit, but blocktriple REP expects a normalized 1.ffff payload.
				// Shift the encoded fraction up until the leading 1 reaches the hidden-bit position, while leaving
				// scale at the value returned by cfloat::scale(); that preserves the original real value in canonical form.
				if constexpr (fbits < 64) {
					uint64_t raw = fraction_ull();
					raw <<= shift;
					raw |= (1ull << fbits);
					tgt.setbits(raw);
				}
				else {
					blockcopy(tgt);
					tgt.bitShift(shift);   // the bits only: operator<<= also lowered the scale (CodeRabbit on #2208)
					tgt.setbit(fbits);
				}
			}
		}
	}

	// normalize a cfloat to a blocktriple used in add/sub, which has the form 00h.fffff
	// that is 3 + fbits, the 3 extra bits are required to be able to use 2's complement 
	// and capture the largest value of an addition/subtraction.
	// TODO: currently abits = 2*fhbits as the worst case input argument size to
	// capture the smallest normal value in aligned form. There is a faster/smaller
	// implementation where the input is constrainted to just the round, guard, and sticky bits.
	constexpr void normalizeAddition(blocktriple<fbits, BlockTripleOperator::ADD, bt>& tgt) const {
		using BlockTripleConfiguration = blocktriple<fbits, BlockTripleOperator::ADD, bt>;
		// test special cases
		if (isnan()) {
			tgt.setnan(isnan(NAN_TYPE_SIGNALLING)); // a blocktriple carries the NaN type in its sign
		}
		else if (isinf()) {
			tgt.setinf(sign());
		}
		else if (iszero()) {
			tgt.setzero();
		}
		else {
			tgt.setnormal(); // a blocktriple is always normalized
			int scale = this->scale();
			tgt.setsign(sign());
			tgt.setscale(scale);
			// set significant
			// we are going to unify to the format 001.ffffeeee
			// where 'f' is a fraction bit, and 'e' is an extension bit
			// so that normalize can be used to generate blocktriples for add/sub/mul/div/sqrt
			if (isnormal()) {
				if constexpr (fbits < 64 && BlockTripleConfiguration::rbits < (64 - fbits)) {
					uint64_t raw = fraction_ull();
					raw |= (1ull << fbits); // add the hidden bit
					//std::cout << "normalize      : " << *this << '\n';
					//std::cout << "significant    : " << to_binary(raw, fbits + 2) << '\n';
					raw <<= BlockTripleConfiguration::rbits;  // rounding bits required for correct rounding
					//std::cout << "rounding shift : " << to_binary(raw, fbits + 2 + BlockTripleConfiguration::rbits) << '\n';
					tgt.setbits(raw);
				}
				else {
					blockcopy(tgt);
					tgt.setradix();
					tgt.setbit(fbits); // add the hidden bit
					tgt.bitShift(BlockTripleConfiguration::rbits);  // rounding bits required for correct rounding
				}
			}
			else {
				if (isdenormal()) { // it is a subnormal encoding in this target cfloat
					if constexpr (hasSubnormals) {
						// fbits < 64 is NOT redundant: fbits is unsigned, so for a wide
						// cfloat (fbits = 112 for cfloat<128,15>) the expression 64 - fbits
						// wraps to 4294967248 and rbits < that is trivially true. Without
						// this guard the 64-bit fast path was taken for a 112-bit fraction,
						// shifting a uint64_t by up to 112 -- undefined behaviour, and in
						// practice a shift modulo 64 of a fraction_ull() that is already 0
						// by its own fbits < 65 guard. minpos + minpos returned ZERO for
						// every cfloat with fbits >= 64: xtndd, quad, octo (#1587).
						// The three sibling branches here already carry the same guard.
						if constexpr (fbits < 64 && BlockTripleConfiguration::rbits < (64 - fbits)) {
							uint64_t raw = fraction_ull();
							int shift = MIN_EXP_NORMAL - scale;
							raw <<= shift; // shift but do NOT add a hidden bit as the MSB of the subnormal is shifted in the hidden bit position
							raw <<= BlockTripleConfiguration::rbits;  // rounding bits required for correct rounding
							tgt.setbits(raw);
						}
						else {
							blockcopy(tgt);
							tgt.setradix();
							int shift = MIN_EXP_NORMAL - scale;
							tgt.bitShift(shift + BlockTripleConfiguration::rbits);  // rounding bits required for correct rounding
						}
					}
					else {  // this cfloat has no subnormals
						tgt.setzero(tgt.sign()); // preserve the sign
					}
				}
				else {
					// by design, a cfloat is either normal, subnormal, or max-exponent value, so this else clause is by deduction covering a max-exponent value
					if constexpr (hasMaxExpValues) {
						if constexpr (fbits < 64 && BlockTripleConfiguration::rbits < (64 - fbits)) {
							uint64_t raw = fraction_ull();
							raw |= (1ull << fbits); // add the hidden bit
							raw <<= BlockTripleConfiguration::rbits;  // rounding bits required for correct rounding
							tgt.setbits(raw);
						}
						else {
							blockcopy(tgt);
							tgt.setradix();
							tgt.setbit(fbits); // add the hidden bit
							tgt.bitShift(BlockTripleConfiguration::rbits);  // rounding bits required for correct rounding
						}
					}
					else {  // this cfloat has no max-exponent values and thus this represents a nan, signalling or quiet determined by the sign
						tgt.setnan(isnan(NAN_TYPE_SIGNALLING)); // a blocktriple carries the NaN type in its sign
					}			
				}
			}
		}
		// tgt.setradix(radix);
	}

	// Normalize a cfloat to a blocktriple used in mul, which has the form 0'00001.fffff
	// that is 2*fbits, plus 1 overflow bit, and the radix set at <fbits>.
	// The result radix will go to 2*fbits after multiplication.
	constexpr void normalizeMultiplication(blocktriple<fbits, BlockTripleOperator::MUL, bt>& tgt) const {
		// test special cases
		if (isnan()) {
			tgt.setnan(isnan(NAN_TYPE_SIGNALLING)); // a blocktriple carries the NaN type in its sign
		}
		else if (isinf()) {
			tgt.setinf(sign());
		}
		else if (iszero()) {
			tgt.setzero();
		}
		else {
			tgt.setnormal(); // a blocktriple is always normalized
			int scale = this->scale();
			tgt.setsign(sign());
			tgt.setscale(scale);

			// set significant
			// we are going to unify to the format 01.ffffeeee
			// where 'f' is a fraction bit, and 'e' is an extension bit
			// so that normalize can be used to generate blocktriples for add/sub/mul/div/sqrt
			if (isnormal() || ismaxexpvalue()) {
				if constexpr (fbits < 64) { // max 63 bits of fraction to yield 64bit of raw significant bits
					uint64_t raw = fraction_ull();
					raw |= (1ull << fbits);
					tgt.setbits(raw);
				}
				else {
					blockcopy(tgt);
					tgt.setradix();
					tgt.setbit(fbits); // add the hidden bit
				}
			}
			else { 
				// it is a subnormal encoding in this target cfloat
				if constexpr (hasSubnormals) {
					if constexpr (fbits < 64) {
						uint64_t raw = fraction_ull();
						int shift = MIN_EXP_NORMAL - scale;
						raw <<= shift;
						raw |= (1ull << fbits);
						tgt.setbits(raw);
					}
					else {
						blockcopy(tgt);
						int shift = MIN_EXP_NORMAL - scale;
						tgt.bitShift(shift);
						tgt.setbit(fbits);
					}
				}
				else { // this cfloat has no subnormals
					tgt.setzero(tgt.sign()); // preserve the sign
				}
			}
		}
		tgt.setradix(fbits); // override the radix with the input scale for accurate value printing
	}

	// normalize a cfloat to a blocktriple used in div, which has the form 0'00000'00001.fffff
	// that is 3*fbits, plus 1 overflow bit, and the radix set at <fbits>.
	// the result radix will go to 2*fbits after multiplication.
	// TODO: needs implementation
	constexpr void normalizeDivision(blocktriple<fbits, BlockTripleOperator::DIV, bt>& tgt) const {
		constexpr unsigned divshift = blocktriple<fbits, BlockTripleOperator::DIV, bt>::divshift;
		// test special cases
		if (isnan()) {
			tgt.setnan(isnan(NAN_TYPE_SIGNALLING)); // a blocktriple carries the NaN type in its sign
		}
		else if (isinf()) {
			tgt.setinf(sign());
		}
		else if (iszero()) {
			tgt.setzero();
		}
		else {
			tgt.setnormal(); // a blocktriple is always normalized
			int scale = this->scale();
			tgt.setsign(sign());
			tgt.setscale(scale);
			// set significant
			// we are going to unify to the format 01.ffffeeee
			// where 'f' is a fraction bit, and 'e' is an extension bit
			// so that normalize can be used to generate blocktriples for add/sub/mul/div/sqrt
			if (isnormal() || ismaxexpvalue()) {
				if constexpr (fbits < 64 && divshift < (64 - fbits)) {
					uint64_t raw = fraction_ull();
					raw |= (1ull << fbits);
					raw <<= divshift; // shift the input value to the output radix
					tgt.setbits(raw);
				}
				else {
					// brute force copy of blocks
					blockcopy(tgt);
					tgt.setbit(fbits);
					tgt.bitShift(divshift); // shift the input value to the output radix
				}
			}
			else { // it is a subnormal encoding in this target cfloat
				if constexpr (fbits < 64 && divshift < (64 - fbits)) {
					uint64_t raw = fraction_ull();
					int shift = MIN_EXP_NORMAL - scale;
					raw <<= shift;
					raw |= (1ull << fbits);
					raw <<= divshift; // shift the input value to the output radix
					tgt.setbits(raw);
				}
				else {
					blockcopy(tgt);
					int shift = MIN_EXP_NORMAL - scale;
					tgt.bitShift(shift);
					tgt.setbit(fbits);
					tgt.bitShift(divshift); // shift the input value to the output radix
				}
			}
		}
		tgt.setradix(blocktriple<fbits, BlockTripleOperator::DIV, bt>::radix);
	}

	// helper debug function. DECLARED here, DEFINED in cfloat/debug.hpp, so the
	// arithmetic core needs no <iostream> (#1334). Include debug.hpp to call it.
	void constexprClassParameters() const noexcept;
	// DECLARED here, DEFINED in cfloat/debug.hpp, for the same reason as
	// constexprClassParameters above (#1334).
	void showLimbs() const;

protected:
	// HELPER methods

	/// <summary>
	/// 1's complement of the encoding used to set up specific encoding patterns.
	/// This is not an arithmetic operator that makes sense for floating-point numbers.
	/// </summary>
	/// <returns>reference to this cfloat object</returns>
	constexpr cfloat& flip() noexcept { // in-place one's complement
		for (unsigned i = 0; i < nrBlocks; ++i) {
			_block[i] = bt(~_block[i]);
		}
		_block[MSU] &= MSU_MASK; // assert precondition of properly nulled leading non-bits
		return *this;
	}

	/// <summary>
	/// shift left is a bit level encoding helper for fast limb-based conversions between different cfloats
	/// </summary>
	/// <param name="bitsToShift"></param>
	void shiftLeft(unsigned bitsToShift) {
		if (bitsToShift == 0) return;
		if (bitsToShift > nbits) {
			setzero();
			return;   // every bit is shifted out; the block shift below would index out of range (#2087)
		}
		if (bitsToShift >= bitsInBlock) {
			int blockShift = static_cast<int>(bitsToShift / bitsInBlock);
			for (int i = static_cast<int>(MSU); i >= blockShift; --i) {
				_block[i] = _block[i - blockShift];
			}
			for (int i = blockShift - 1; i >= 0; --i) {
				_block[i] = bt(0);
			}
			// adjust the shift
			bitsToShift -= blockShift * bitsInBlock;
			if (bitsToShift == 0) return;
		}
		if constexpr (MSU > 0) {
			// construct the mask for the upper bits in the block that need to move to the higher word
			bt mask = bit_high_mask<bt>(bitsToShift, bitsInBlock);
			for (unsigned i = MSU; i > 0; --i) {
				_block[i] <<= bitsToShift;
				// mix in the bits from the right
				bt bits = bt(mask & _block[i - 1]);
				_block[i] |= (bits >> (bitsInBlock - bitsToShift));
			}
		}
		_block[0] <<= bitsToShift;
	}

	// place the fraction of an integer conversion when the cfloat does not fit a uint64_t.  round()
	// returns the fraction aligned to bits [0, fbits) whenever fhbits <= 64 (rounded down to it from a
	// wider source, or shifted up to it from a narrower one); only past that does it leave the bits
	// where the caller put them, the leading fraction bit at sizeInBits - 2.  Reading the aligned
	// fraction as the unaligned one put cfloat<66,11>(7) at 4 and (3) at 2 (#2087).
	template<unsigned sizeInBits>
	constexpr void set_integer_fraction(uint64_t raw, int exponent) noexcept {
		if constexpr (fhbits <= 64) {
			for (unsigned i = 0; i < fbits; ++i) setbit(i, ((raw >> i) & 1u) != 0);
		}
		else {
			for (int i = 0; i < exponent; ++i) {
				bool bit = (raw >> (sizeInBits - 2 - i)) & 1;
				setbit(static_cast<unsigned>(fbits - 1 - i), bit);
			}
		}
	}

	// convert an unsigned integer into a cfloat
	// TODO: this method does not protect against being called with a signed integer
	template<typename Ty>
	constexpr cfloat& convert_unsigned_integer(const Ty& rhs) noexcept {
		clear();
		if (0 == rhs) return *this;

		uint64_t raw = static_cast<uint64_t>(rhs);
		int msb = static_cast<int>(find_msb(raw)) - 1; // msb > 0 due to zero test above
		int exponent = msb;
		// remove the MSB as it represents the hidden bit in the cfloat representation
		uint64_t hmask = ~(1ull << msb);
		raw &= hmask;

		constexpr uint32_t sizeInBits = 8 * sizeof(Ty);
		uint32_t shift = sizeInBits - exponent - 1;
		raw <<= shift;
		raw = round<sizeInBits, uint64_t>(raw, exponent);

		// check for exponent overflow after rounding
		if (exponent > MAX_EXP) {
			if constexpr (isSaturating) {
				this->maxpos();
			}
			else {
				setinf(false);
			}
			return *this;
		}

		// construct the target cfloat
		if constexpr (fbits < (64 - es)) {
			uint64_t biasedExponent = static_cast<uint64_t>(static_cast<long long>(exponent) + static_cast<long long>(EXP_BIAS));
			uint64_t bits = 0;
			bits <<= es;
			bits |= biasedExponent;
			bits <<= fbits;
			bits |= raw;
			setbits(bits);
		}
		else {
			setsign(false);
			setexponent(exponent);
			set_integer_fraction<sizeInBits>(raw, exponent);
		}
		// post-rounding cleanup: rounding at the maxpos boundary carries into the all-ones
		// exponent, which is inf without max-exponent values and a NaN past them (#1780);
		// project back to inf or maxpos
		if (isnan() || isinf()) {
			if constexpr (isSaturating) {
				this->maxpos();
			}
			else {
				setinf(false);
			}
		}
		return *this;
	}
	// convert a signed integer into a cfloat
	// TODO: this method does not protect against being called with a signed integer
	template<typename Ty>
	constexpr cfloat& convert_signed_integer(const Ty& rhs) noexcept {
		clear();
		if (0 == rhs) return *this;
		bool s = (rhs < 0);
		using UnsignedTy = std::make_unsigned_t<Ty>;
		UnsignedTy urhs = static_cast<UnsignedTy>(rhs);
		// the magnitude is negated in the source's own width: UnsignedTy(0) - urhs promotes a short
		// or signed char to int, and the sign-extended result read as ~2^63 (#2087)
		uint64_t raw = static_cast<uint64_t>(s ? static_cast<UnsignedTy>(UnsignedTy(0) - urhs) : urhs);

		int msb = static_cast<int>(find_msb(raw)) - 1; // msb > 0 due to zero test above 
		int exponent = msb;
		// remove the MSB as it represents the hidden bit in the cfloat representation
		uint64_t hmask = ~(1ull << msb);
		raw &= hmask;

		// shift the msb to the msb of the fraction
		constexpr uint32_t sizeInBits = 8 * sizeof(Ty);
		uint32_t shift = sizeInBits - static_cast<uint32_t>(exponent) - 1;
		raw <<= shift;
		raw = round<sizeInBits, uint64_t>(raw, exponent);

		// check for exponent overflow after rounding
		if (exponent > MAX_EXP) {
			if constexpr (isSaturating) {
				if (s) this->maxneg(); else this->maxpos();
			}
			else {
				setinf(s);
			}
			return *this;
		}

		// construct the target cfloat
		if constexpr (fbits < (64 - es)) {
			uint64_t biasedExponent = static_cast<uint64_t>(static_cast<long long>(exponent) + static_cast<long long>(EXP_BIAS));
			uint64_t bits = (s ? 1ull : 0ull);
			bits <<= es;
			bits |= biasedExponent;
			bits <<= fbits;
			bits |= raw;
			setbits(bits);
		}
		else {
			setsign(s);
			setexponent(exponent);
			set_integer_fraction<sizeInBits>(raw, exponent);
		}
		// post-rounding cleanup: rounding at the maxpos boundary carries into the all-ones
		// exponent, which is inf without max-exponent values and a NaN past them (#1780);
		// project back to inf or maxpos/maxneg
		if (isnan() || isinf()) {
			if constexpr (isSaturating) {
				if (s) this->maxneg(); else this->maxpos();
			}
			else {
				setinf(s);
			}
		}
		return *this;
	}

#if LONG_DOUBLE_SUPPORT
	// A finite, non-zero long double into a cfloat that keeps 63 or more significand bits. The
	// uint64_t path above gets a 64-bit significand from extractFields(), whose last bit is a
	// round-to-odd sticky on IEEE binary128 and double-double: correct for 62 bits or fewer, but
	// wider cfloats took it for a real bit (cfloat<128,15>(1 + 2^-100) became 1 + 2^-63) or
	// rounded twice (#1517). Here the long double's leading 128 bits go into a blocktriple sized
	// for a product, the hidden bit at its radix and 2 * fbits - 127 >= -3 its lowest, with any
	// bits below folded into bit 0 -- at least fbits below the cfloat's lsb, so still a sticky --
	// and convert() rounds that once, to nearest even, subnormal targets and saturation included.
	cfloat& convert_long_double_wide(long double rhs) {
		using BT = blocktriple<fbits, BlockTripleOperator::MUL, bt>;
		long_double_significand sig(rhs);
		BT t;
		t.clear();
		t.setradix();
		t.setnormal();
		t.setsign(sig.negative());
		t.setscale(sig.scale());
		int  position = BT::radix;  // of the next bit: the leading one is the hidden bit
		bool sticky   = false;
		for (int word = 0; word < 2 && !sig.empty(); ++word) {
			const uint64_t bits = sig.next();
			for (int k = 63; k >= 0; --k, --position) {
				if (((bits >> k) & 1ull) == 0) continue;
				if (position >= 0) t.setbit(static_cast<unsigned>(position));
				else sticky = true;
			}
		}
		if (sticky || !sig.empty()) t.setbit(0);
		clear();
		convert(t, *this);
		return *this;
	}
#endif

public:
	// Map an IEEE-754 special -- exponent all ones -- onto this cfloat's encoding.
	// Returns true when rhs was a special and *this has been set, false when the
	// caller should carry on with the numeric path.
	//
	// The classification is IEEE-754's: exponent all ones with a ZERO fraction is
	// infinity, and with ANY non-zero fraction is a NaN, whatever the payload.  The
	// code this replaced instead compared the fraction for equality against three
	// specific payloads -- the platform's canonical quiet and signalling patterns
	// and their union -- so every other NaN payload, including the canonical 0x1,
	// fell through to the numeric path and was projected to infinity.  A NaN
	// silently becoming +-inf is worse than a failed conversion: it is a plausible
	// value that survives arithmetic and round-trips.  Issue #1303.
	//
	// Which of the two NaN kinds is decided by the fraction's MSB, the quiet bit.
	// ieee754_parameter's qnanmask is the platform's own canonical quiet NaN, so
	// masking it to the fraction field names that bit without hard-coding a width.
	//
	// The payload beyond the quiet bit is NOT carried across.  It cannot be in
	// general -- a narrowing conversion has nowhere to put 52 bits of diagnostic in
	// a 10-bit fraction -- and attempting it is what produced this defect, since a
	// truncated payload can land on the neighbouring infinity encoding.  cfloat's
	// inf encoding is not IEEE's either, so specials are remapped on every path,
	// including the same-width ones where the finite values copy across verbatim.
	template<typename Real>
	CONSTEXPRESSION bool convert_ieee754_special(bool s, uint64_t rawExponent, uint64_t rawFraction) noexcept {
		if (rawExponent != ieee754_parameter<Real>::eallset) return false;
		if (rawFraction == 0ull) {          // +-inf
			setinf(s);
			return true;
		}
		constexpr uint64_t quietbit = ieee754_parameter<Real>::fmask & ieee754_parameter<Real>::qnanmask;
		// setnan writes the canonical pattern of that type, so neither the source
		// sign nor its payload is propagated here
		setnan((rawFraction & quietbit) != 0ull ? NAN_TYPE_QUIET : NAN_TYPE_SIGNALLING);
		return true;
	}

	template<typename Real>
	CONSTEXPRESSION cfloat& convert_ieee754(Real rhs) noexcept {
		if constexpr (nbits == 32 && es == 8 && sizeof(Real) == 4) {
			// we CANNOT use the native conversion to float as cfloats have max-exponent values
			// which IEEE-754 does not have and thus a native conversion would destroy
			// only if the Real type is a float can we use the direct conversion

			// when our cfloat is a perfect match to single precision IEEE-754
			bool s{ false };
			uint64_t rawExponent{ 0 };
			uint64_t rawFraction{ 0 };
			uint64_t bits{ 0 };
			extractFields(rhs, s, rawExponent, rawFraction, bits);
			// nan and inf need to be remapped; see convert_ieee754_special()
			if (convert_ieee754_special<Real>(s, rawExponent, rawFraction)) return *this;
			uint64_t raw{ s ? 1ull : 0ull };
			raw <<= 31;
			raw |= (rawExponent << fbits);
			raw |= rawFraction;
			setbits(raw);
			return *this;
		}
		else if constexpr (nbits == 64 && es == 11 && sizeof(Real) == 8) {
			// when our cfloat is a perfect match to double precision IEEE-754
			bool s{ false };
			uint64_t rawExponent{ 0 };
			uint64_t rawFraction{ 0 };
			uint64_t bits{ 0 };
			extractFields(rhs, s, rawExponent, rawFraction, bits);
			// nan and inf need to be remapped; see convert_ieee754_special()
			if (convert_ieee754_special<Real>(s, rawExponent, rawFraction)) return *this;
			// normal and subnormal handling
			uint64_t raw{ s ? 1ull : 0ull };
			raw <<= 63;
			raw |= (rawExponent << fbits);
			raw |= rawFraction;
			setbits(raw);
			return *this;
		}
		else {
			clear();
			// extract raw IEEE-754 bits
			bool s{ false };
			uint64_t rawExponent{ 0 };
			uint64_t rawFraction{ 0 };
			uint64_t bits{ 0 };
			extractFields(rhs, s, rawExponent, rawFraction, bits);
			// special case handling
			// nan and inf need to be remapped; see convert_ieee754_special()
			if (convert_ieee754_special<Real>(s, rawExponent, rawFraction)) return *this;
			if (rhs == 0.0) { // IEEE rule: this is valid for + and - 0.0
				setbit(nbits - 1ull, s);
				return *this;
			}
#if LONG_DOUBLE_SUPPORT
			if constexpr (std::is_same_v<Real, long double> && fbits >= 62) {
				return convert_long_double_wide(rhs);
			}
#endif

			// normal number consists of fbits fraction bits and one hidden bit
			// subnormal number has no hidden bit
			int exponent = static_cast<int>(rawExponent) - ieee754_parameter<Real>::bias;  // unbias the exponent

			// normalize subnormal source values so downstream code can treat them as normal
			// A subnormal has rawExponent == 0 and value = 0.fraction * 2^(1-bias).
			// We find the MSB of the fraction, shift it into the hidden bit position,
			// mask it off (like a normal's implicit 1), and adjust the exponent.
			// Setting rawExponent = 1 causes all downstream if(rawExponent != 0) branches
			// to take the normal-number path, which already handles normal-to-normal and
			// normal-to-subnormal target conversions correctly.
			if (rawExponent == 0 && rawFraction != 0) {
				exponent = 1 - ieee754_parameter<Real>::bias; // effective exponent for subnormals
				unsigned msb_pos = find_msb(rawFraction); // 1-indexed position of MSB
				unsigned normalizeShift = static_cast<unsigned>(ieee754_parameter<Real>::fbits) + 1u - msb_pos;
				rawFraction = (rawFraction << normalizeShift) & static_cast<uint64_t>(ieee754_parameter<Real>::fmask);
				exponent -= static_cast<int>(normalizeShift);
				rawExponent = 1; // mark as normalized so downstream paths treat this as a normal number
			}

			// check special case of
			//  1- saturating to maxpos/maxneg, or 
			//  2- projecting to +-inf 
			// if the value is out of range.
			// 
			// One problem here is that at the rounding cusps of maxpos <-> inf <-> nan
			// you need to go through the rounding logic to know which encoding you end up
			// with. 
			// For each specific cfloat configuration, you can work out these rounding cusps
			// but they need to go through the value transformation to map them back to native
			// IEEE-754. That is a complex computation to do as a static constexpr as you need
			// to construct the value, then evaluate it, and store it.
			// 
			// The algorithm used here is to check for the obvious out of range values by
			// comparing their scale to the max scale this cfloat encoding can represent.
			// For the rounding cusps, we go through the rounding logic, and then clean up
			// after rounding using the observation that no conversion from a value can ever
			// yield the NaN encoding.
			//
			// The rounding logic will correctly sort between maxpos and inf, and we clean
			// up any NaN encodings by projecting back to the configuration's saturation rule.
			//
			// We could improve on this by creating the database of rounding cusps and
			// referencing them with a direct value comparison with the input. That would be
			// the most performant implementation.
			if (exponent > MAX_EXP) {
				if constexpr (isSaturating) {
					if (s) this->maxneg(); else this->maxpos(); // saturate to maxpos or maxneg
				}
				else {
					setinf(s);
				}
				return *this;
			}
			if constexpr (hasSubnormals) {
				if (exponent < MIN_EXP_SUBNORMAL - 1) { 
					// map to +-0 any values that have a scale less than (MIN_EXP_SUBMORNAL - 1)
					this->setbit(nbits - 1, s);
					return *this;
				}
			}
			else {
				if (exponent < MIN_EXP_NORMAL - 1) {
					// map to +-0 any values that have a scale less than (MIN_EXP_MORNAL - 1)
					this->setbit(nbits - 1, s);
					return *this;
				}
			}

			/////////////////  
			/// end of special case processing, move on to value sampling and rounding

#if TRACE_CONVERSION
			std::cout << '\n';
			std::cout << "value             : " << rhs << '\n';
			std::cout << "segments          : " << to_binary(rhs) << '\n';
			std::cout << "sign     bit      : " << (s ? '1' : '0') << '\n';
			std::cout << "exponent bits     : " << to_binary(rawExponent, ieee754_parameter<Real>::ebits, true) << '\n';
			std::cout << "fraction bits     : " << to_binary(rawFraction, ieee754_parameter<Real>::fbits, true) << '\n';
			std::cout << "exponent value    : " << exponent << '\n';
#endif

			// do the following scenarios have different rounding bits?
			// input is normal, cfloat is normal           <-- rounding can happen with native ieee-754 bits
			// input is normal, cfloat is subnormal
			// input is subnormal, cfloat is normal
			// input is subnormal, cfloat is subnormal

			// The first condition is the relationship between the number 
			// of fraction bits from the source and the number of fraction bits 
			// in the target cfloat: these are constexpressions and guard the shifts
			// input fbits >= cfloat fbits                 <-- need to round
			// input fbits < cfloat fbits                  <-- no need to round

			// quick check if we are truncating to 0 for all subnormal values
			if constexpr (!hasSubnormals) {
				if (exponent < MIN_EXP_NORMAL) {
					setsign(s); // rest of the bits, exponent and fraction, are already set correctly
					return *this;
				}
			}
			if constexpr (fbits < ieee754_parameter<Real>::fbits) {
				// this is the common case for cfloats that are smaller in size compared to single and double precision IEEE-754
				constexpr int rightShift = ieee754_parameter<Real>::fbits - fbits; // this is the bit shift to get the MSB of the src to the MSB of the tgt
				uint32_t biasedExponent{ 0 };
				int adjustment{ 0 }; // right shift adjustment for subnormal representation
				uint64_t mask;
				if (rawExponent != 0) {
					// the source real is a normal number, 
//					if (exponent >= (MIN_EXP_SUBNORMAL - 1) && exponent < MIN_EXP_NORMAL) {
					if (exponent < MIN_EXP_NORMAL) {
//						exponent = (exponent < MIN_EXP_SUBNORMAL ? MIN_EXP_SUBNORMAL : exponent); // clip to the smallest subnormal exponent, otherwise the adjustment is off
						// the value is a subnormal number in this representation: biasedExponent = 0
						// add the hidden bit to the fraction bits so the denormalization has the correct MSB
						rawFraction |= ieee754_parameter<Real>::hmask;

						// fraction processing: we have 1 hidden + 23 explicit fraction bits 
						// f = 1.ffff 2^exponent * 2^fbits * 2^-(2-2^(es-1)) = 1.ff...ff >> (23 - (-exponent + fbits - (2 -2^(es-1))))
						// -exponent because we are right shifting and exponent in this range is negative
						adjustment = -(exponent + subnormal_reciprocal_shift[es]);
						// this is the right shift adjustment required for subnormal representation due 
						// to the scale of the input number, i.e. the exponent of 2^-adjustment
					}
					else {
						// the value is a normal number in this representation: common case
						biasedExponent = static_cast<uint32_t>(exponent + EXP_BIAS); // project the exponent into the target 
						// fraction processing
						// float structure is: seee'eeee'efff'ffff'ffff'ffff'ffff'ffff, s = sign, e - exponent bit, f = fraction bit
						// target structure is for example cfloat<8,2>: seef'ffff
						// since both are normals, we can shift the incoming fraction to the target structure bits, and round
						// MSB of source = 23 - 1, MSB of target = fbits - 1: shift = MSB of src - MSB of tgt => 23 - fbits
						adjustment = 0;
					}
					if constexpr (rightShift > 0) {
						// if true we need to round
						// round-to-even logic
						//  ... lsb | guard  round sticky   round
						//       x     0       x     x       down
						//       0     1       0     0       down  round to even
						//       1     1       0     0        up   round to even
						//       x     1       0     1        up
						//       x     1       1     0        up
						//       x     1       1     1        up
						// collect lsb, guard, round, and sticky bits


#if TRACE_CONVERSION
						std::cout << "fraction bits     : " << to_binary(rawFraction, ieee754_parameter<Real>::nbits, true) << '\n';
						std::cout << "lsb mask bits     : " << to_binary(mask, ieee754_parameter<Real>::nbits, true) << '\n';
#endif
						// The lsb sits at bit (rightShift + adjustment): the source's fraction bits plus
						// one at most, at the tie just below minpos. For a long double that is bit 64,
						// past its 63 fraction bits and hidden bit, and 1ull << 64 is undefined; it
						// turned values at that tie into large negative cfloats (#1515). The lsb there
						// is 0, and guard, round and sticky are still inside the word.
						const int shiftToLsb = rightShift + adjustment;
						bool lsb = (shiftToLsb < 64) && (((rawFraction >> shiftToLsb) & 1ull) != 0);
						mask = (1ull << (shiftToLsb - 1));  // the guard bit
						bool guard = (mask & rawFraction);
						mask >>= 1;
						bool round = (mask & rawFraction);
						if ((rightShift + adjustment) > 1) {
							mask = (0xFFFF'FFFF'FFFF'FFFFull << (rightShift + adjustment - 2));
							mask = ~mask;
						}
						else {
							mask = 0;
						}
#if TRACE_CONVERSION
						std::cout << "right shift       : " << rightShift << '\n';
						std::cout << "adjustment        : " << adjustment << '\n';
						std::cout << "shift to LSB      : " << (rightShift + adjustment) << '\n';
						std::cout << "fraction bits     : " << to_binary(rawFraction, ieee754_parameter<Real>::nbits, true) << '\n';
						std::cout << "sticky mask bits  : " << to_binary(mask, ieee754_parameter<Real>::nbits, true) << '\n';
#endif
						bool sticky = (mask & rawFraction);
						rawFraction = (shiftToLsb < 64) ? (rawFraction >> shiftToLsb) : 0ull;

						// execute rounding operation
						if (guard) {
							if (lsb && (!round && !sticky)) ++rawFraction; // round to even
							if (round || sticky) ++rawFraction;
							if (rawFraction == (1ull << fbits)) { // overflow
								if (biasedExponent == ALL_ONES_ES) { // overflow to INF == .111..01
									rawFraction = INF_ENCODING;
								}
								else {
									++biasedExponent;
									rawFraction = 0;
								}
							}
						}
#if TRACE_CONVERSION
						std::cout << "lsb               : " << (lsb ? "1\n" : "0\n");
						std::cout << "guard             : " << (guard ? "1\n" : "0\n");
						std::cout << "round             : " << (round ? "1\n" : "0\n");
						std::cout << "sticky            : " << (sticky ? "1\n" : "0\n");
						std::cout << "rounding decision : " << (lsb && (!round && !sticky) ? "round to even\n" : "-\n");
						std::cout << "rounding direction: " << (round || sticky ? "round up\n" : "round down\n");
#endif
					}
					else { // all bits of the float go into this representation and need to be shifted up, no rounding necessary
						int shiftLeft = fbits - ieee754_parameter<Real>::fbits;
						rawFraction <<= shiftLeft;
					}
#if TRACE_CONVERSION
					std::cout << "biased exponent   : " << biasedExponent << " : 0x" << std::hex << biasedExponent << std::dec << '\n';
					std::cout << "right shift       : " << rightShift << '\n';
					std::cout << "adjustment shift  : " << adjustment << '\n';
					std::cout << "sticky bit mask   : " << to_binary(mask, 32, true) << '\n';
					std::cout << "fraction bits     : " << to_binary(rawFraction, 32, true) << '\n';
#endif
					// construct the target cfloat
					bits = (s ? 1ull : 0ull);
					bits <<= es;
					bits |= biasedExponent;
					bits <<= fbits;
					bits |= rawFraction;
#if TRACE_CONVERSION
					std::cout << "sign bit          : " << (s ? '1' : '0') << '\n';
					std::cout << "biased exponent   : " << biasedExponent << " : 0x" << std::hex << biasedExponent << std::dec << '\n';
					std::cout << "fraction bits     : " << to_binary(rawFraction, 32, true) << '\n';
					std::cout << "cfloat bits       : " << to_binary(bits, nbits, true) << '\n';
#endif
					setbits(bits);
				}
				else {
					// the source real is a subnormal number
					// mask for the sticky bit (shift count computed in signed int; exponent < 0 here)
					mask = 0x00FF'FFFFu >> (static_cast<int>(fbits) + exponent + subnormal_reciprocal_shift[es] + 1);

					// fraction processing: we have fbits+1 bits = 1 hidden + fbits explicit fraction bits 
					// f = 1.ffff  2^exponent * 2^fbits * 2^-(2-2^(es-1)) = 1.ff...ff >> (23 - (-exponent + fbits - (2 -2^(es-1))))
					// -exponent because we are right shifting and exponent in this range is negative
					adjustment = -(exponent + subnormal_reciprocal_shift[es]); // this is the right shift adjustment due to the scale of the input number, i.e. the exponent of 2^-adjustment
#if TRACE_CONVERSION					
					std::cout << "source is subnormal: TBD\n";
					std::cout << "shift to LSB    " << (rightShift + adjustment) << '\n';
					std::cout << "adjustment      " << adjustment << '\n';
					std::cout << "exponent        " << exponent << '\n';
					std::cout << "subnormal shift " << subnormal_reciprocal_shift[es] << '\n';
#endif
					if (exponent >= (MIN_EXP_SUBNORMAL - 1) && exponent < MIN_EXP_NORMAL) {
						// the value is a subnormal number in this representation
					}
					else {
						// the value is a normal number in this representation
					}
				}
			}
			else {
				// no need to round, but we need to shift left to deliver the bits
				// cfloat<40,  8> = float
				// cfloat<48,  9> = float
				// cfloat<56, 10> = float
				// cfloat<64, 11> = float
				// cfloat<64, 10> = double 
				// can we go from an input subnormal to a cfloat normal? 
				// yes, for example a cfloat<64,11> assigned to a subnormal float

				// map exponent into target cfloat encoding
				constexpr int upshift = fbits - ieee754_parameter<Real>::fbits;
				uint64_t biasedExponent{ 0 };
				bool subnormalInTarget = (exponent < MIN_EXP_NORMAL);
				int denormShift = 0;
				if (subnormalInTarget) {
					biasedExponent = 0;
					denormShift = MIN_EXP_NORMAL - exponent;
				}
				else {
					biasedExponent = static_cast<uint64_t>(static_cast<int64_t>(exponent) + EXP_BIAS);
				}
				// output processing
				if constexpr (nbits < 65) {
					// we can compose the bits in a native 64-bit unsigned integer
					// common case: normal to normal
					// reference example: nbits = 40, es = 8, fbits = 31: rhs = float fbits = 23; shift left by (31 - 23) = 8

					if (rawExponent != 0) {
						// rhs is a normal encoding (or a normalized former-subnormal)
						uint64_t raw{ s ? 1ull : 0ull };
						raw <<= es;
						raw |= biasedExponent;
						raw <<= fbits;
						if (subnormalInTarget) {
							// add the hidden bit and denormalize the fraction
							uint64_t significand = rawFraction | ieee754_parameter<Real>::hmask;
							int netShift = upshift - denormShift;
							if (netShift >= 0) {
								rawFraction = significand << netShift;
							}
							else {
								// right shift with round-to-nearest-even
								int rshift = -netShift;
								uint64_t lsbMask = (1ull << rshift);
								bool lsb    = (significand & lsbMask) != 0;
								bool guard  = (rshift >= 1) && ((significand & (lsbMask >> 1)) != 0);
								bool round  = (rshift >= 2) && ((significand & (lsbMask >> 2)) != 0);
								bool sticky = (rshift >= 3) && ((significand & ((lsbMask >> 2) - 1)) != 0);
								rawFraction = significand >> rshift;
								if (guard) {
									if (lsb && (!round && !sticky)) ++rawFraction; // round to even
									if (round || sticky) ++rawFraction;
								}
							}
						}
						else {
							rawFraction <<= upshift;
						}
						raw |= rawFraction;
						setbits(raw);
					}
					else {
						// rhs is a subnormal (unreachable after normalization above, kept for safety)
					}
				}
				else {
					// we need to write and shift bits into place
					// use cases are cfloats like cfloat<80, 11, bt>
					// even though the bits that come in are single or double precision
					// we need to write the fields and then shifting them in place
					// 
					// common case: normal to normal
					{
						if (rawExponent != 0) {
							// reference example: nbits = 128, es = 15, fbits = 112: rhs = float: shift left by (112 - 23) = 89
							setbits(biasedExponent);
							shiftLeft(fbits);
							// if subnormal in target, add hidden bit before copying
							uint64_t fractionToCopy = subnormalInTarget
								? (rawFraction | ieee754_parameter<Real>::hmask)
								: rawFraction;
							// shift fraction bits
							int bitsToShift = subnormalInTarget ? (upshift - denormShift) : upshift;
							// for subnormal targets near minpos, bitsToShift can be negative (right shift)
							// apply rounding on the 64-bit significand before splitting into blocks
							if (bitsToShift < 0) {
								int rshift = -bitsToShift;
								uint64_t lsbMask = (1ull << rshift);
								bool lsb    = (fractionToCopy & lsbMask) != 0;
								bool guard  = (rshift >= 1) && ((fractionToCopy & (lsbMask >> 1)) != 0);
								bool round  = (rshift >= 2) && ((fractionToCopy & (lsbMask >> 2)) != 0);
								bool sticky = (rshift >= 3) && ((fractionToCopy & ((lsbMask >> 2) - 1)) != 0);
								fractionToCopy >>= rshift;
								if (guard) {
									if (lsb && (!round && !sticky)) ++fractionToCopy; // round to even
									if (round || sticky) ++fractionToCopy;
								}
								bitsToShift = 0;
							}
							if constexpr (bitsInBlock == 64) {
								// uint64_t blocks: the block copy below assumes blocks narrower than the uint64_t
								// it copies from (#1518), so the 64-bit fraction is placed directly: it lands in
								// at most two adjacent limbs. The bits are ORed in, as the block copy does: a
								// subnormal rounded up to min normal carries into the exponent field's lsb.
								// Placing the bits one at a time cost 8-70x a uint32_t-block conversion (#1918).
								const unsigned shift     = static_cast<unsigned>(bitsToShift);
								const unsigned lowBlock  = shift / 64u;
								const unsigned bitOffset = shift % 64u;
								if (lowBlock < nrBlocks) {
									_block[lowBlock] |= (fractionToCopy << bitOffset);
									if (bitOffset != 0 && lowBlock + 1u < nrBlocks) {
										_block[lowBlock + 1u] |= (fractionToCopy >> (64u - bitOffset));
									}
								}
								// keep the bits outside of nbits null; setsign() then writes the sign bit
								_block[MSU] &= MSU_MASK;
								setsign(s);
							}
							else {
								bt fractionBlock[nrBlocks]{ 0 };
								// copy fraction bits
								unsigned blocksRequired = (8 * sizeof(fractionToCopy) + 1) / bitsInBlock;
								unsigned maxBlockNr = (blocksRequired < nrBlocks ? blocksRequired : nrBlocks);
								uint64_t mask = static_cast<uint64_t>(ALL_ONES); // set up the block mask
								unsigned shift = 0;
								for (unsigned i = 0; i < maxBlockNr; ++i) {
									fractionBlock[i] = bt((mask & fractionToCopy) >> shift);
									mask <<= bitsInBlock;
									shift += bitsInBlock;
								}
								if (bitsToShift >= static_cast<int>(bitsInBlock)) {
									int blockShift = static_cast<int>(bitsToShift / bitsInBlock);
									for (int i = MSU; i >= blockShift; --i) {
										fractionBlock[i] = fractionBlock[i - blockShift];
									}
									for (int i = blockShift - 1; i >= 0; --i) {
										fractionBlock[i] = bt(0);
									}
									// adjust the shift
									bitsToShift -= blockShift * bitsInBlock;
								}
								if (bitsToShift > 0) {
									// construct the mask for the upper bits in the block that need to move to the higher word
									bt bitsToMoveMask = bt(ALL_ONES << (bitsInBlock - bitsToShift));
									for (unsigned i = MSU; i > 0; --i) {
										fractionBlock[i] <<= bitsToShift;
										// mix in the bits from the right
										bt fracbits = static_cast<bt>(bitsToMoveMask & fractionBlock[i - 1]); // operator & yields an int
										fractionBlock[i] |= (fracbits >> (bitsInBlock - bitsToShift));
									}
									fractionBlock[0] <<= bitsToShift;
								}
								// OR the bits in
								for (unsigned i = 0; i <= MSU; ++i) {
									_block[i] |= fractionBlock[i];
								}
								// enforce precondition for fast comparison by properly nulling bits that are outside of nbits
								_block[MSU] &= MSU_MASK;
								// finally, set the sign bit
								setsign(s);
							}
						}
						else {
							// rhs is a subnormal
		//					std::cerr << "rhs is a subnormal : " << to_binary(rhs) << " : " << rhs << '\n';
						}
					}
				}
			}
			post_process();
			return *this;  // TODO: unreachable in some configurations	
		}
	}

	// post-processing results to implement saturation and projection after rounding logic
	// arithmetic bit operations can't produce NaN encodings, so we need to re-interpret
	// these encodings and 'project' them to the proper values.
	// The direction of the overflow is the sign of the encoding the rounding landed on, not
	// its NaN type: with IEEE NaN typing (#1896) the two differ.
	void constexpr post_process() noexcept {
		if constexpr (isSaturating) {
			if (isinf(INF_TYPE_POSITIVE) || (isnan() && !sign())) {
				maxpos();
			}
			else if (isinf(INF_TYPE_NEGATIVE) || (isnan() && sign())) {
				maxneg();
			}
		}
		else {
			if (isnan()) {
				setinf(sign());
			}
		}
	}

protected:

	/// <summary>
	/// round a set of source bits to the present representation.
	/// srcbits is the number of bits of significant in the source representation
	/// </summary>
	/// <typeparam name="StorageType"></typeparam>
	/// <param name="raw">the source bits</param>
	/// <param name="exponent">the exponent, incremented when rounding carries into the next binade</param>
	/// <returns>the rounded bits</returns>
	template<unsigned srcbits, typename StorageType>
	constexpr uint64_t round(StorageType raw, int& exponent) noexcept {
		if constexpr (fhbits < srcbits) {
			// round to even: lsb guard round sticky
		    // collect guard, round, and sticky bits
		    // this same logic will work for the case where
		    // we only have a guard bit and no round and sticky bits
		    // because the mask logic will make round and sticky both 0
			constexpr uint32_t shift = srcbits - fhbits - 1ull;
			StorageType mask = (StorageType(1ull) << shift);
			bool guard = (mask & raw);
			mask >>= 1;
			bool round = (mask & raw);
			if constexpr (shift > 1u) { // protect against a negative shift
				StorageType allones(StorageType(~0));
				mask = StorageType(allones << (shift - 1));
				mask = ~mask;
			}
			else {
				mask = 0;
			}
			bool sticky = (mask & raw);

			raw >>= (shift + 1);  // shift out the bits we are rounding away
			bool lsb = (raw & 0x1u);
			//  ... lsb | guard  round sticky   round
			//       x     0       x     x       down
			//       0     1       0     0       down  round to even
			//       1     1       0     0        up   round to even
			//       x     1       0     1        up
			//       x     1       1     0        up
			//       x     1       1     1        up
			if (guard) {
				if (lsb && (!round && !sticky)) ++raw; // round to even
				if (round || sticky) ++raw;
				if (raw == (1ull << fbits)) { // overflow into next power of two
					++exponent;
					raw = 0; // fraction is zero after carry into hidden bit
				}
			}
		}
		else {
			// Target has more precision than source - need to left-shift to align
			// For large types where fhbits > 64, the fraction bits cannot fit in
			// a 64-bit raw after shifting. In this case, skip the shift and let
			// convert_signed/unsigned_integer place bits using setbit().
			// The caller positions fraction bits at the top of srcbits, and we
			// need to ensure they don't overflow 64 bits after our shift.
			constexpr unsigned shift = fhbits - srcbits;
			if constexpr (fhbits <= 64 && shift < 64) {
				raw <<= shift;
			}
			// else: raw stays as-is; caller will extract bits and place them
		}
		uint64_t significant = raw;
		return significant;
	}

	template<typename ArgumentBlockType>
	constexpr void copyBits(ArgumentBlockType v) {
		unsigned blocksRequired = (8 * sizeof(v) + 1 ) / bitsInBlock;
		unsigned maxBlockNr = (blocksRequired < nrBlocks ? blocksRequired : nrBlocks);
		bt b{ 0ul }; b = bt(~b);
		ArgumentBlockType mask = ArgumentBlockType(b);
		unsigned shift = 0;
		for (unsigned i = 0; i < maxBlockNr; ++i) {
			_block[i] = bt((mask & v) >> shift);
			mask <<= bitsInBlock;
			shift += bitsInBlock;
		}
	}
	void shiftLeft(int leftShift) {
		if (leftShift == 0) return;
		if (leftShift < 0) return shiftRight(-leftShift);
		if (leftShift > long(nbits)) leftShift = nbits; // clip to max
		if (leftShift >= long(bitsInBlock)) {
			int blockShift = leftShift / static_cast<int>(bitsInBlock);
			for (signed i = signed(MSU); i >= blockShift; --i) {
				_block[i] = _block[i - blockShift];
			}
			for (signed i = blockShift - 1; i >= 0; --i) {
				_block[i] = bt(0);
			}
			// adjust the shift
			leftShift -= (long)(blockShift * bitsInBlock);
			if (leftShift == 0) return;
		}
		// construct the mask for the upper bits in the block that need to move to the higher word
//		bt mask = static_cast<bt>(0xFFFFFFFFFFFFFFFFull << (bitsInBlock - leftShift));
		bt mask = ALL_ONES;
		mask <<= (bitsInBlock - leftShift);
		for (unsigned i = MSU; i > 0; --i) {
			_block[i] <<= leftShift;
			// mix in the bits from the right
			bt bits = static_cast<bt>(mask & _block[i - 1]);
			_block[i] |= (bits >> (bitsInBlock - leftShift));
		}
		_block[0] <<= leftShift;
	}
	void shiftRight(int rightShift) {
		if (rightShift == 0) return;
		if (rightShift < 0) return shiftLeft(-rightShift);
		if (rightShift >= long(nbits)) {
			setzero();
			return;
		}
		bool signext = sign();
		unsigned blockShift = 0;
		if (rightShift >= long(bitsInBlock)) {
			blockShift = rightShift / bitsInBlock;
			if (MSU >= blockShift) {
				// shift by blocks
				for (unsigned i = 0; i <= MSU - blockShift; ++i) {
					_block[i] = _block[i + blockShift];
				}
			}
			// adjust the shift
			rightShift -= (long)(blockShift * bitsInBlock);
			if (rightShift == 0) {
				// fix up the leading zeros if we have a negative number
				if (signext) {
					// rightShift is guaranteed to be less than nbits
					rightShift += (long)(blockShift * bitsInBlock);
					for (unsigned i = nbits - rightShift; i < nbits; ++i) {
						this->setbit(i);
					}
				}
				else {
					// clean up the blocks we have shifted clean
					rightShift += (long)(blockShift * bitsInBlock);
					for (unsigned i = nbits - rightShift; i < nbits; ++i) {
						this->setbit(i, false);
					}
				}
				return;  // shift was aligned to block boundary, no per-bit shift needed
			}
		}

		bt mask = ALL_ONES;
		mask >>= (bitsInBlock - rightShift); // this is a mask for the lower bits in the block that need to move to the lower word
		for (unsigned i = 0; i < MSU; ++i) {  // TODO: can this be improved? we should not have to work on the upper blocks in case we block shifted
			_block[i] >>= rightShift;
			// mix in the bits from the left
			bt bits = static_cast<bt>(mask & _block[i + 1]); // & operator returns an int
			_block[i] |= (bits << (bitsInBlock - rightShift));
		}
		_block[MSU] >>= rightShift;

		// fix up the leading zeros if we have a negative number
		if (signext) {
			// bitsToShift is guaranteed to be less than nbits
			rightShift += (long)(blockShift * bitsInBlock);
			for (unsigned i = nbits - rightShift; i < nbits; ++i) {
				this->setbit(i);
			}
		}
		else {
			// clean up the blocks we have shifted clean
			rightShift += (long)(blockShift * bitsInBlock);
			for (unsigned i = nbits - rightShift; i < nbits; ++i) {
				this->setbit(i, false);
			}
		}

		// enforce precondition for fast comparison by properly nulling bits that are outside of nbits
		_block[MSU] &= MSU_MASK;
	}

	template<BlockTripleOperator btop, typename TargetBlockType = bt>
	constexpr void blockcopy(blocktriple<fbits, btop, TargetBlockType>& tgt) const {
		// brute force copy of blocks
		if constexpr (1 == fBlocks) {
			tgt.setblock(0, static_cast<TargetBlockType>(_block[0] & FSU_MASK));
		}
		else if constexpr (2 == fBlocks) {
			tgt.setblock(0, static_cast<TargetBlockType>(_block[0]));
			tgt.setblock(1, static_cast<TargetBlockType>(_block[1] & FSU_MASK));
		}
		else if constexpr (3 == fBlocks) {
			tgt.setblock(0, static_cast<TargetBlockType>(_block[0]));
			tgt.setblock(1, static_cast<TargetBlockType>(_block[1]));
			tgt.setblock(2, static_cast<TargetBlockType>(_block[2] & FSU_MASK));
		}
		else if constexpr (4 == fBlocks) {
			tgt.setblock(0, static_cast<TargetBlockType>(_block[0]));
			tgt.setblock(1, static_cast<TargetBlockType>(_block[1]));
			tgt.setblock(2, static_cast<TargetBlockType>(_block[2]));
			tgt.setblock(3, static_cast<TargetBlockType>(_block[3] & FSU_MASK));
		}
		else if constexpr (5 == fBlocks) {
			tgt.setblock(0, static_cast<TargetBlockType>(_block[0]));
			tgt.setblock(1, static_cast<TargetBlockType>(_block[1]));
			tgt.setblock(2, static_cast<TargetBlockType>(_block[2]));
			tgt.setblock(3, static_cast<TargetBlockType>(_block[3]));
			tgt.setblock(4, static_cast<TargetBlockType>(_block[4] & FSU_MASK));
		}
		else if constexpr (6 == fBlocks) {
			tgt.setblock(0, static_cast<TargetBlockType>(_block[0]));
			tgt.setblock(1, static_cast<TargetBlockType>(_block[1]));
			tgt.setblock(2, static_cast<TargetBlockType>(_block[2]));
			tgt.setblock(3, static_cast<TargetBlockType>(_block[3]));
			tgt.setblock(4, static_cast<TargetBlockType>(_block[4]));
			tgt.setblock(5, static_cast<TargetBlockType>(_block[5] & FSU_MASK));
		}
		else if constexpr (7 == fBlocks) {
			tgt.setblock(0, static_cast<TargetBlockType>(_block[0]));
			tgt.setblock(1, static_cast<TargetBlockType>(_block[1]));
			tgt.setblock(2, static_cast<TargetBlockType>(_block[2]));
			tgt.setblock(3, static_cast<TargetBlockType>(_block[3]));
			tgt.setblock(4, static_cast<TargetBlockType>(_block[4]));
			tgt.setblock(5, static_cast<TargetBlockType>(_block[5]));
			tgt.setblock(6, static_cast<TargetBlockType>(_block[6] & FSU_MASK));
		}
		else if constexpr (8 == fBlocks) {
			tgt.setblock(0, static_cast<TargetBlockType>(_block[0]));
			tgt.setblock(1, static_cast<TargetBlockType>(_block[1]));
			tgt.setblock(2, static_cast<TargetBlockType>(_block[2]));
			tgt.setblock(3, static_cast<TargetBlockType>(_block[3]));
			tgt.setblock(4, static_cast<TargetBlockType>(_block[4]));
			tgt.setblock(5, static_cast<TargetBlockType>(_block[5]));
			tgt.setblock(6, static_cast<TargetBlockType>(_block[6]));
			tgt.setblock(7, static_cast<TargetBlockType>(_block[7] & FSU_MASK));
		}
		else {
			for (unsigned i = 0; i < FSU; ++i) {
				tgt.setblock(i, static_cast<TargetBlockType>(_block[i]));
			}
			tgt.setblock(FSU, static_cast<TargetBlockType>(_block[FSU] & FSU_MASK));
		}
	}

private:
	bt _block[nrBlocks];

	//////////////////////////////////////////////////////////////////////////////
	// friend functions

	// template parameters need names different from class template parameters (for gcc and clang)
	template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
	friend std::ostream& operator<< (std::ostream& ostr, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& r);
	template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
	friend std::istream& operator>> (std::istream& istr, cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& r);

	template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
	friend constexpr bool operator==(const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs);
	template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
	friend constexpr bool operator!=(const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs);
	template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
	friend constexpr bool operator< (const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs);
	template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
	friend constexpr bool operator> (const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs);
	template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
	friend constexpr bool operator<=(const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs);
	template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
	friend constexpr bool operator>=(const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs);
};

// return the Unit in the Last Position: the magnitude of the spacing at a, as the native ulp()
// defines it (native/ieee754_numeric.hpp, #2059): the gap to the next value away from zero, or, at
// maxpos, the gap below it. ulp(inf) is +inf and ulp(NaN) is NaN. It was ++a - a, which for a
// negative a stepped toward zero, half the native value at a power of two, and at maxpos stepped
// into inf (#2107).
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ulp(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& a) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	if (a.isnan()) return a;
	Cfloat m(a);
	m.setsign(false);
	if (m.isinf()) return m;
	const Cfloat maxpos(SpecificValue::maxpos);
	if (m == maxpos) {
		Cfloat below(m);
		--below;
		return m - below;
	}
	Cfloat next(m);
	++next;
	return next - m;
}


// Magnitude of a cfloat (equivalent to turning the sign bit off).
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>
abs(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& v) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> a(v);
	a.setsign(false);
	return a;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>
fabs(cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> v) {
	return abs(v);
}

////////////////////// debug helpers

//////////////////////////////////////////////////////
/// cfloat - cfloat binary logic operators

template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
constexpr inline bool operator==(const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs) {
	if (lhs.isnan() || rhs.isnan()) return false;
	if (lhs.iszero() && rhs.iszero()) return true; // +0 == -0 per IEEE-754 sec5.11
	for (unsigned i = 0; i < lhs.nrBlocks; ++i) {
		if (lhs._block[i] != rhs._block[i]) {
			return false;
		}
	}
	return true;
}
template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
constexpr inline bool operator!=(const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs) { return !operator==(lhs, rhs); }
template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
constexpr inline bool operator< (const cfloat<nnbits, nes, nbt, nsub, nsup, nsat>& lhs, const cfloat<nnbits, nes, nbt, nsub, nsup, nsat>& rhs) {
	// The encoding is sign-magnitude, and with NaN set aside the magnitude bits order the values:
	// the exponent field sits above the fraction, subnormals have the all-zeros exponent, and inf is
	// the successor of maxpos. So after the NaN and zero checks, a comparison is a limb-by-limb
	// compare of the magnitudes from the MSU down, reversed for negatives (#1920).
	// Without subnormals every all-zeros-exponent encoding is a zero, but those encodings still
	// sort below every normal, so the same compare holds once 'both are zero' is filtered out.
	if (lhs.isnan() || rhs.isnan()) return false;
	if (lhs.iszero() && rhs.iszero()) return false;  // +0 == -0, and all the zero encodings collapse
	using Cfloat = cfloat<nnbits, nes, nbt, nsub, nsup, nsat>;
	const bool negative = lhs.sign();
	if (negative != rhs.sign()) return negative;
	constexpr nbt magnitudeMask = static_cast<nbt>(Cfloat::MSU_MASK & static_cast<nbt>(~Cfloat::SIGN_BIT_MASK));
	nbt l = static_cast<nbt>(lhs._block[Cfloat::MSU] & magnitudeMask);
	nbt r = static_cast<nbt>(rhs._block[Cfloat::MSU] & magnitudeMask);
	for (unsigned i = Cfloat::MSU; l == r && i > 0; ) {
		--i;
		l = lhs._block[i];
		r = rhs._block[i];
	}
	return negative ? (r < l) : (l < r);
}
template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
constexpr inline bool operator> (const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs) {
	return operator< (rhs, lhs);
}
template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
constexpr inline bool operator<=(const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs) { 
	if (lhs.isnan() || rhs.isnan()) return false;
	return !operator> (lhs, rhs); 
}
template<unsigned nnbits, unsigned nes, typename nbt, bool nsub, bool nsup, bool nsat>
constexpr inline bool operator>=(const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& lhs, const cfloat<nnbits,nes,nbt,nsub,nsup,nsat>& rhs) {
	if (lhs.isnan() || rhs.isnan()) return false;
	return !operator< (lhs, rhs); 
}

//////////////////////////////////////////////////////
/// cfloat - cfloat binary arithmetic operators

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> sum(lhs);
	sum += rhs;
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> mul(lhs);
	mul *= rhs;
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ratio(lhs);
	ratio /= rhs;
	return ratio;
}

/// binary cfloat - literal arithmetic operators

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(float lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> sum(lhs);
	sum += rhs;
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(float lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(float lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> mul(lhs);
	mul *= rhs;
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(float lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ratio(lhs);
	ratio /= rhs;
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(double lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> sum(lhs);
	sum += rhs;
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(double lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(double lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> mul(lhs);
	mul *= rhs;
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(double lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ratio(lhs);
	ratio /= rhs;
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(int lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> sum(lhs);
	sum += rhs;
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(int lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(int lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> mul(lhs);
	mul *= rhs;
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(int lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ratio(lhs);
	ratio /= rhs;
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(unsigned int lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> sum(lhs);
	sum += rhs;
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(unsigned int lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(unsigned int lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> mul(lhs);
	mul *= rhs;
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(unsigned int lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ratio(lhs);
	ratio /= rhs;
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(long long lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> sum(lhs);
	sum += rhs;
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(long long lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(long long lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> mul(lhs);
	mul *= rhs;
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(long long lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ratio(lhs);
	ratio /= rhs;
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(unsigned long long lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> sum(lhs);
	sum += rhs;
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(unsigned long long lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(unsigned long long lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> mul(lhs);
	mul *= rhs;
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(unsigned long long lhs, const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& rhs) {
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ratio(lhs);
	ratio /= rhs;
	return ratio;
}

///  binary cfloat - literal arithmetic operators

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat sum(lhs);
	sum += Cfloat(rhs);
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat mul(lhs);
	mul *= Cfloat(rhs);
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat ratio(lhs);
	ratio /= Cfloat(rhs);
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat sum(lhs);
	sum += Cfloat(rhs);
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat mul(lhs);
	mul *= Cfloat(rhs);
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat ratio(lhs);
	ratio /= Cfloat(rhs);
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat sum(lhs);
	sum += Cfloat(rhs);
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat mul(lhs);
	mul *= Cfloat(rhs);
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat ratio(lhs);
	ratio /= Cfloat(rhs);
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, unsigned int rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat sum(lhs);
	sum += Cfloat(rhs);
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, unsigned int rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, unsigned int rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat mul(lhs);
	mul *= Cfloat(rhs);
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, unsigned int rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat ratio(lhs);
	ratio /= Cfloat(rhs);
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat sum(lhs);
	sum += Cfloat(rhs);
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat mul(lhs);
	mul *= Cfloat(rhs);
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat ratio(lhs);
	ratio /= Cfloat(rhs);
	return ratio;
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator+(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, unsigned long long rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat sum(lhs);
	sum += Cfloat(rhs);
	return sum;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator-(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, unsigned long long rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator*(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, unsigned long long rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat mul(lhs);
	mul *= Cfloat(rhs);
	return mul;
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> operator/(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, unsigned long long rhs) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	Cfloat ratio(lhs);
	ratio /= Cfloat(rhs);
	return ratio;
}

///////////////////////////////////////////////////////////////////////
///   binary logic literal comparisons

// cfloat - literal float logic operators
// Promote rhs into the cfloat domain rather than narrowing lhs to native float;
// otherwise cfloat<80, 11>(1.0 + 1ulp) == 1.0f reports true because float(lhs)
// rounds the wider value into single precision. Comparisons must happen in the
// shared cfloat domain to preserve precision.
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator==(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	return operator==(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator!=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	return operator!=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator< (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	return operator< (lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator> (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	return operator> (lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator<=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	return operator<=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator>=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, float rhs) {
	return operator>=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
// cfloat - literal double logic operators (same promotion strategy)
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator==(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	return operator==(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator!=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	return operator!=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator< (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	return operator< (lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator> (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	return operator> (lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator<=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	return operator<=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator>=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, double rhs) {
	return operator>=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}

#if LONG_DOUBLE_SUPPORT
// cfloat - literal long double logic operators (same promotion strategy)
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator==(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long double rhs) {
	return operator==(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator!=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long double rhs) {
	return operator!=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator< (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long double rhs) {
	return operator< (lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator> (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long double rhs) {
	return operator> (lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator<=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long double rhs) {
	return operator<=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator>=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long double rhs) {
	return operator>=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
#endif

// cfloat - literal int logic operators
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator==(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	return operator==(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator!=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	return operator!=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator< (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	return operator<(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator> (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	return operator<(cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs), lhs);
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator<=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	return operator<(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs)) || operator==(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator>=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, int rhs) {
	return !operator<(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}

// cfloat - long long logic operators
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator==(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	return operator==(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator!=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	return operator!=(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator< (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	return operator<(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator> (const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	return operator<(cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs), lhs);
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator<=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	return operator<(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs)) || operator==(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline bool operator>=(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& lhs, long long rhs) {
	return !operator<(lhs, cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>(rhs));
}

// standard library functions for floating point

// frexp: decompose x into a normalized fraction and an integer power of two, so
// that x == fraction * 2^(*exp), following std::frexp semantics with the fraction
// in [0.5, 1). (Earlier this returned a [1,2) fraction with *exp = scale(), which
// did not match std::frexp -- issue #1027.)
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> frexp(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& x, int* exp) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	// std::frexp special cases: +-0, inf, and nan are returned unchanged with *exp = 0.
	if (x.iszero() || x.isinf() || x.isnan()) { *exp = 0; return x.quieted(); }
	// Place the fraction at scale -1 so |fraction| lands in [0.5, 1) (std::frexp).
	// A few extreme low-range configs (es <= 2, where the minimum normal exponent
	// is >= 0) cannot represent any value below 1.0 as a normal, so [0.5,1) is not
	// achievable; those fall back to the [1,2) fraction (scale 0).
	//
	// The fraction is x scaled by an exact power of two, through ldexp. It used to be
	// x with its exponent field rewritten, which is right only for a normal x: a
	// subnormal's scale is in the position of its leading fraction bit, and the rewrite
	// put a hidden bit in front of it -- frexp(0.625 * 2^-6) on a cfloat<8,4> with
	// subnormals gave 0.8125. The round trip ldexp(frexp(x, &e), e) == x still held,
	// because ldexp made the mirror-image error; fixing ldexp exposed it (#1396). The
	// fraction is normal and holds every significant bit of x, so the scaling is exact.
	constexpr int targetScale = (std::numeric_limits<Cfloat>::min_exponent <= 0) ? -1 : 0;
	*exp = x.scale() - targetScale;       // scale() is floor(log2|x|); +1 for the [0.5,1) case
	return ldexp(x, -*exp);
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> ldexp(const cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& x, int exp) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	if (x.isnan()) return x.quieted();
	if (x.isinf() || x.iszero()) return x;

	// Fast path: a normal value that stays strictly inside the normal range only needs
	// its exponent field rewritten, which is exact. This is what ldexp used to do in
	// EVERY case, and it is wrong outside it: a subnormal carries its scale in the
	// position of its leading fraction bit, not in the exponent field, so rewriting the
	// field reinterpreted the fraction under a hidden bit. ldexp(2^-24, 24) on half
	// returned 1.00098 rather than 1, and ldexp(2^-24, 1) returned 2^-24 unchanged --
	// every one of half's subnormals came back wrong. The top of the range is excluded
	// as well: MAX_EXP is the all-ones exponent field, which is inf/NaN when the format
	// reserves it.
	const long long target = static_cast<long long>(x.scale()) + exp;
	if (x.isnormal() && target >= Cfloat::MIN_EXP_NORMAL && target < Cfloat::MAX_EXP) {
		Cfloat result(x);
		result.setexponent(static_cast<int>(target));
		return result;
	}

	// General path: through the canonical 1.fff form, which normalize() produces for
	// subnormal inputs too, and back through convert(), which rounds ONCE into the target
	// and handles underflow to a subnormal or zero, overflow, and saturation. Far outside
	// the range the result is zero or infinite whatever the exact shift, so the scale is
	// clamped there to keep it an int.
	blocktriple<Cfloat::fbits, BlockTripleOperator::REP, bt> t;
	x.normalize(t);
	constexpr long long lowest  = static_cast<long long>(Cfloat::MIN_EXP_SUBNORMAL) - 2;
	constexpr long long highest = static_cast<long long>(Cfloat::MAX_EXP) + 2;
	const long long clamped = target < lowest ? lowest : (target > highest ? highest : target);
	t.setscale(static_cast<int>(clamped));
	Cfloat result;
	convert(t, result);
	return result;
}

namespace cfloat_detail {

	// copy the significand of a nonzero blocktriple into the input layout of an ADD blocktriple<W>,
	// whose hidden bit sits at W + rbits: the leading one becomes the hidden bit and the scale
	// absorbs the difference. Every bit of src must fit: its leading one at most W bits above its
	// lowest set bit.
	template<unsigned W, typename bt, unsigned F, BlockTripleOperator op>
	constexpr void load_add_operand(const blocktriple<F, op, bt>& src, int srcRadix, blocktriple<W, BlockTripleOperator::ADD, bt>& tgt) {
		using Src = blocktriple<F, op, bt>;
		using Tgt = blocktriple<W, BlockTripleOperator::ADD, bt>;
		int h = -1;
		for (int i = static_cast<int>(Src::bfbits) - 1; i >= 0; --i) {
			if (src.test(static_cast<unsigned>(i))) { h = i; break; }
		}
		tgt.clear();
		tgt.setnormal();
		tgt.setsign(src.sign());
		tgt.setscale(src.scale() + h - srcRadix);
		constexpr int top = static_cast<int>(W + Tgt::rbits);
		for (int k = 0; k <= h; ++k) {
			if (src.test(static_cast<unsigned>(h - k))) tgt.setbit(static_cast<unsigned>(top - k));
		}
		tgt.setradix();
	}

	// round a blocktriple<W, ADD> result once into a cfloat with fewer fraction bits.
	// convert(blocktriple, cfloat) rounds at the triple's own fbits, so the result is handed over in
	// the layout cfloat's own addition hands to convert(): a blocktriple<TF, ADD>, its hidden bit at
	// TF + rbits, the rbits guard, round and sticky bits below the fraction, and every bit below
	// those folded into bit 0, the sticky bit. A MUL window of the target's width did the same for
	// two or more fraction bits, but for one its single bit below the fraction was guard and sticky
	// at once, and fma of a cfloat<4,2> was wrong in 536 of 1728 cases (#2206).
	template<typename Cfloat, unsigned W, typename bt>
	constexpr Cfloat round_add_result(const blocktriple<W, BlockTripleOperator::ADD, bt>& z) {
		using Layout = blocktriple<W, BlockTripleOperator::ADD, bt>;
		constexpr unsigned TF = Cfloat::fbits;
		using Window = blocktriple<TF, BlockTripleOperator::ADD, bt>;
		constexpr int top = static_cast<int>(TF + Window::rbits);   // the hidden bit of the window
		Cfloat r{};
		int h = -1;
		for (int i = static_cast<int>(Layout::bfbits) - 1; i >= 0; --i) {
			if (z.test(static_cast<unsigned>(i))) { h = i; break; }
		}
		if (z.iszero() || h < 0) { r.setzero(); return r; }   // exact cancellation: +0
		Window m;
		m.clear();
		m.setnormal();
		m.setsign(z.sign());
		m.setscale(z.scale() + h - static_cast<int>(Layout::radix));
		for (int j = h; j >= 0; --j) {
			if (!z.test(static_cast<unsigned>(j))) continue;
			const int d = top - (h - j);
			m.setbit(static_cast<unsigned>(d >= 0 ? d : 0));
		}
		m.setradix();
		convert(m, r);
		return r;
	}

}  // namespace cfloat_detail

// fused multiply-add: x * y + z with a single rounding.
// The exact product of two cfloats has at most 2 * (fbits + 1) significant bits, and a blocktriple
// carries it without the cfloat's exponent range. The product and z are added in an ADD blocktriple
// of 2 * fbits + 1 fraction bits, which holds both exactly and keeps a sticky bit for an operand
// shifted out by the alignment, and the sum is rounded once into the cfloat, subnormals, overflow
// and saturation included.
// This used to be (x' * y') + z' in a cfloat of nbits + fbits + 2 bits and the same es: the product
// underflowed that format's normal range (no subnormals) and was flushed, and the sum was rounded in
// the wider cfloat and then again into the result. fma(0.059998, 6.25, 386) in cfloat<16,5> came
// out 386.5; the exact 386.37498 is below the midpoint, so it is 386.25 (#2206).
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
constexpr inline cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> 
fma(cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> x,
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> y,
	cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> z) {
	using Cfloat = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>;
	constexpr unsigned F = Cfloat::fbits;
	constexpr unsigned W = 2 * F + 1;   // 2 * F + 2 significant bits: the exact product, and z

	// special values follow IEEE-754: NaN in, NaN out; inf * 0 and inf - inf are NaN. A signalling
	// NaN operand is an invalid operation, which throws when exceptions are on, as in operator+=
#if CFLOAT_THROW_ARITHMETIC_EXCEPTION
	if (x.isnan(NAN_TYPE_SIGNALLING) || y.isnan(NAN_TYPE_SIGNALLING) || z.isnan(NAN_TYPE_SIGNALLING)) {
		throw cfloat_operand_is_nan{};
	}
#endif
	if (x.isnan() || y.isnan() || z.isnan()) { Cfloat r; r.setnan(NAN_TYPE_QUIET); return r; }
	const bool productSign = (x.sign() != y.sign());
	if (x.isinf() || y.isinf()) {
		if (x.iszero() || y.iszero()) { Cfloat r; r.setnan(NAN_TYPE_QUIET); return r; }
		if (z.isinf() && z.sign() != productSign) { Cfloat r; r.setnan(NAN_TYPE_QUIET); return r; }
		Cfloat r; r.setinf(productSign); return r;
	}
	if (z.isinf()) return z;
	if (x.iszero() || y.iszero()) {
		Cfloat product; product.setzero(); product.setsign(productSign);   // an exact, signed zero
		return product + z;                                                // the signs of zeros as IEEE adds them
	}

	// the exact product
	blocktriple<F, BlockTripleOperator::MUL, bt> a, b, p;
	x.normalizeMultiplication(a);
	y.normalizeMultiplication(b);
	p.mul(a, b);
	blocktriple<W, BlockTripleOperator::ADD, bt> P, Z, sum;
	cfloat_detail::load_add_operand(p, static_cast<int>(2 * F), P);
	if (z.iszero()) return cfloat_detail::round_add_result<Cfloat>(P);
	blocktriple<F, BlockTripleOperator::REP, bt> zr;
	z.normalize(zr);
	cfloat_detail::load_add_operand(zr, static_cast<int>(F), Z);
	sum.add(P, Z);
	return cfloat_detail::round_add_result<Cfloat>(sum);
}

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>&
minpos(cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& c) {
	return c.minpos();
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>&
maxpos(cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& c) {
	return c.maxpos();
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>&
minneg(cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& c) {
	return c.minneg();
}
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>&
maxneg(cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>& c) {
	return c.maxneg();
}

}} // namespace sw::universal
