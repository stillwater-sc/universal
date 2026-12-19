#pragma once
#include <cstdint>       // the fixed-width integer types
#include <cmath>         // std::frexp / std::ldexp
#include <type_traits>   // std::is_same_v
// Behavioural switches default HERE, beside the #if blocks that test them, rather than
// in the lns.hpp umbrella: including core.hpp directly would otherwise leave them
// undefined, #if would evaluate them as 0, and the literal operators would silently
// disappear from that path -- the trap #1390 hit with POSIT_ENABLE_LITERALS (#1334).
#if !defined(LNS_ENABLE_LITERALS)
#define LNS_ENABLE_LITERALS 1
#endif
#if !defined(LNS_THROW_ARITHMETIC_EXCEPTION)
#define LNS_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

#include <iosfwd>     // std::ostream/std::istream in the friend declarations (#1334)
#include <universal/utility/icf_array_bounds.hpp>
#include <string>
// lns_impl.hpp: implementation of an arbitrary logarithmic number system configuration
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cassert>
#include <limits>

#include <math/constexpr_math.hpp>
#include <universal/native/ieee754_core.hpp>   // extractFields / ieee754_parameter; the text layer is not needed here (#1334)
#include <universal/internal/blockbinary/blockbinary.hpp>
#include <universal/internal/blocktriple/blocktriple.hpp>
#include <universal/internal/abstract/triple.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>
#include <universal/behavior/arithmetic.hpp>
#include <universal/number/lns/lns_fwd.hpp>
#include <universal/number/lns/lns_addsub_algorithms.hpp>

#include <universal/internal/bit_manipulation.hpp>
#include <universal/number/shared/integer_cast.hpp>   // the integer-cast rule (#2104, #2150)

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {
		
	// arithmetic event statistics
	constexpr bool bCollectLnsEventStatistics = false;  // by default, event statistics are disabled
	struct LnsArithmeticStatistics {
		LnsArithmeticStatistics() : conversionEvents{ 0 } {}
		void reset() {
			conversionEvents = 0;
		}
		int conversionEvents;
	};
	std::ostream& operator<<(std::ostream& ostr, const LnsArithmeticStatistics& stats);
	static LnsArithmeticStatistics lnsStats;

// convert a floating-point value to a specific lns configuration. Semantically, p = v, return reference to p
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
inline lns<nbits, rbits, bt, xtra...>& convert(const triple<nbits, bt>& v, lns<nbits, rbits, bt, xtra...>& p) {
	if (v.iszero()) {
		p.setzero();
		return p;
	}
	if (v.isnan() || v.isinf()) {
		p.setnan();
		return p;
	}
	return p;
}

template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
inline lns<nbits, rbits, bt, xtra...>& minpos(lns<nbits, rbits, bt, xtra...>& lminpos) {
	return lminpos;
}
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...>& maxpos(lns<nbits, rbits, bt, xtra...>& lmaxpos) {
	return lmaxpos;
}
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...>& minneg(lns<nbits, rbits, bt, xtra...>& lminneg) {
	return lminneg;
}
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...>& maxneg(lns<nbits, rbits, bt, xtra...>& lmaxneg) {
	return lmaxneg;
}

// template class representing a value in logarithmic form with a sign bit and a fixed-point exponent
// nbits is the total number of bits, rbits represent the rational bit in the fixed-point exponent.
template<unsigned _nbits, unsigned _rbits, typename bt = uint8_t, auto... xtra>
class lns {
	static_assert(_nbits > _rbits, "configuration not supported: not enough integer bits");
	static_assert( sizeof...(xtra) <= 1, "At most one optional extra argument is currently supported" );
	static_assert(_nbits - _rbits < 66, "configuration not supported: the scale of this configuration is > 2^64");
	static_assert(_rbits < 64, "configuration not supported: scaling factor is > 2^64");
public:
	typedef bt BlockType;

	static constexpr unsigned nbits    = _nbits;
	static constexpr unsigned rbits    = _rbits;
	static constexpr Behavior behavior = {xtra...};

	static constexpr double   scaling = double(1ull << rbits);
	static constexpr unsigned bitsInByte = 8ull;
	static constexpr unsigned bitsInBlock = sizeof(bt) * bitsInByte;
	static constexpr unsigned nrBlocks = (1 + ((nbits - 1) / bitsInBlock));
	static constexpr uint64_t storageMask = (0xFFFFFFFFFFFFFFFFull >> (64 - bitsInBlock));
	static constexpr unsigned MSU = nrBlocks - 1;
	static constexpr bt       MSU_MASK = bt(bt(~0) >> (nrBlocks * bitsInBlock - nbits));
	static constexpr bt       SIGN_BIT_MASK = bt(1ull << ((nbits - 1ull) % bitsInBlock));
	static constexpr unsigned MSB_UNIT = (1ull + ((nbits - 2) / bitsInBlock)) - 1ull;
	static constexpr bt       MSB_BIT_MASK = bt(1ull << ((nbits - 2ull) % bitsInBlock));
	static constexpr bt       BLOCK_MSB_MASK = bt(1ull << (bitsInBlock - 1));
	static constexpr bool     SPECIAL_BITS_TOGETHER = (nbits > ((nrBlocks - 1) * bitsInBlock + 1));
	static constexpr bt       MSU_ZERO = MSB_BIT_MASK;
	static constexpr bt       MSU_NAN = SIGN_BIT_MASK | MSU_ZERO;  // only valid when special bits together is true
	static constexpr int64_t  maxShift = static_cast<int64_t>(nbits) - static_cast<int64_t>(rbits) - 2;
	static constexpr unsigned leftShift = (maxShift < 0) ? 0 : maxShift;
	// at leftShift = 63 (lns<65,0>) 2^63 - 1 is INT64_MAX: (1ll << 63) - 1 overflows, which MSVC
	// rejects in a constant expression (#2150)
	static constexpr int64_t  min_exponent = (maxShift > 0) ? (leftShift >= 63u ? std::numeric_limits<int64_t>::min() : -(1ll << leftShift)) : 0;
	static constexpr int64_t  max_exponent = (maxShift > 0) ? (leftShift >= 63u ? std::numeric_limits<int64_t>::max() : (1ll << leftShift) - 1) : 0;

	using BlockBinary = blockbinary<nbits, bt, BinaryNumberType::Signed>; // sign + lns exponent
	using ExponentBlockBinary = blockbinary<nbits-1, bt, BinaryNumberType::Signed>;  // just the lns exponent

	/// trivial constructor
	lns() = default;

	// decorated/converting constructors
	constexpr lns(const std::string& stringRep) {
		assign(stringRep);
	}

	// another lns layout: exponent to exponent, rounded once (#2150); it went through double
	template<unsigned srcnbits, unsigned srcrbits, typename srcbt, auto... srcxtra>
	constexpr lns(const lns<srcnbits, srcrbits, srcbt, srcxtra...>& rhs) : _block{} {
		lns_rounding::convertLns(rhs, *this);
	}

	// specific value constructor
	constexpr lns(const SpecificValue code) noexcept
		: _block{} {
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
		case SpecificValue::nar: // approximation as lns don't have a NaR
		case SpecificValue::qnan:
		case SpecificValue::snan:
			setnan();
			break;
		}
	}

	constexpr lns(signed char initial_value)        noexcept { *this = initial_value; }
	constexpr lns(short initial_value)              noexcept { *this = initial_value; }
	constexpr lns(int initial_value)                noexcept { *this = initial_value; }
	constexpr lns(long initial_value)               noexcept { *this = initial_value; }
	constexpr lns(long long initial_value)          noexcept { *this = initial_value; }
	constexpr lns(unsigned char initial_value)      noexcept { *this = initial_value; }
	constexpr lns(unsigned short initial_value)     noexcept { *this = initial_value; }
	constexpr lns(unsigned int initial_value)       noexcept { *this = initial_value; }
	constexpr lns(unsigned long initial_value)      noexcept { *this = initial_value; }
	constexpr lns(unsigned long long initial_value) noexcept { *this = initial_value; }
	constexpr lns(float initial_value)              noexcept : _block{} { *this = initial_value; }
	// C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
	// carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
	template<stdfloat_type Real>
	constexpr lns(Real v) noexcept : lns(static_cast<stdfloat_carrier_t<Real>>(v)) {}
	template<stdfloat_type Real>
	constexpr lns& operator=(Real v) noexcept { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
	template<stdfloat_type Real> requires stdfloat_convertible<lns, Real, false>
	explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
	constexpr lns(double initial_value)             noexcept : _block{} { *this = initial_value; }

	// assignment operators
	constexpr lns& operator=(signed char rhs)        noexcept { return convert_signed(rhs); }
	constexpr lns& operator=(short rhs)              noexcept { return convert_signed(rhs); }
	constexpr lns& operator=(int rhs)                noexcept { return convert_signed(rhs); }
	constexpr lns& operator=(long rhs)               noexcept { return convert_signed(rhs); }
	constexpr lns& operator=(long long rhs)          noexcept { return convert_signed(rhs); }
	constexpr lns& operator=(unsigned char rhs)      noexcept { return convert_unsigned(rhs); }
	constexpr lns& operator=(unsigned short rhs)     noexcept { return convert_unsigned(rhs); }
	constexpr lns& operator=(unsigned int rhs)       noexcept { return convert_unsigned(rhs); }
	constexpr lns& operator=(unsigned long rhs)      noexcept { return convert_unsigned(rhs); }
	constexpr lns& operator=(unsigned long long rhs) noexcept { return convert_unsigned(rhs); }
	CONSTEXPRESSION lns& operator=(float rhs)        noexcept { return convert_ieee754(rhs); }
	CONSTEXPRESSION lns& operator=(double rhs)       noexcept { return convert_ieee754(rhs); }

	// arithmetic operators
	// prefix operator
	constexpr lns operator-() const noexcept {
		if (isnan() || iszero()) return *this;
		lns negate(*this);
		negate.setbit(nbits - 1, !sign());
		return negate;
	}

	// in-place arithmetic assignment operators
	// Add/sub algorithm selection is a customization point: the lns_addsub_traits
	// specialization for this lns type selects which algorithm to use. Default is
	// DoubleTripAddSub (the historical placeholder). See lns_addsub_algorithms.hpp.
	constexpr lns& operator+=(const lns& rhs) {
		return sw::universal::lns_addsub_algorithm_t<lns>::add_assign(*this, rhs);
	}
	constexpr lns& operator+=(double rhs) {
		return operator+=(lns(rhs));
	}
	constexpr lns& operator-=(const lns& rhs) {
		return sw::universal::lns_addsub_algorithm_t<lns>::sub_assign(*this, rhs);
	}
	constexpr lns& operator-=(double rhs) {
		return operator-=(lns(rhs));
	}
	constexpr lns& operator*=(const lns& rhs) {
		if (isnan()) return *this;
		if (rhs.isnan()) {
			setnan();
			return *this;
		}
		if (iszero()) return *this;
		if (rhs.iszero()) {
			setzero();
			return *this;
		}
		ExponentBlockBinary lexp(_block), rexp(rhs._block); // strip the lns sign bit to yield the exponents
		bool negative = sign() ^ rhs.sign(); // determine sign of result
		if constexpr (behavior == Behavior::Saturating) { // saturating, no infinite
			constexpr ExponentBlockBinary maxexp(SpecificValue::maxpos), minexp(SpecificValue::maxneg);
			blockbinary<nbits, bt, BinaryNumberType::Signed> maxpos(maxexp), maxneg(minexp); // expand into type of sum
			blockbinary<nbits, bt, BinaryNumberType::Signed> expandedLexp(lexp), expandedRexp(rexp); // expand and sign extend if necessary
			blockbinary<nbits, bt, BinaryNumberType::Signed> sum;

			sum = uradd(expandedLexp, expandedRexp);
			// check if sum is in range
			if (sum >= maxpos) {
				_block = maxpos;
			}
			else if (sum <= maxneg) {
				_block = maxneg;   // == zero encoding
				negative = false;  // ignore lns sign, otherwise this becomes NaN
			}
			else {
				_block.assign(sum); // this might set the lns sign, but we are going to explicitly set it before returning
			}
		}
		else {
			lexp += rexp;
			// a wrapped exponent on kmin, the zero/NaN pattern, gives zero (#2150)
			constexpr ExponentBlockBinary reserved(SpecificValue::maxneg);
			if (lexp == reserved) { setzero(); return *this; }
			_block.assign(lexp);
		}
		setsign(negative);
		return *this;
	}
	constexpr lns& operator*=(double rhs) { return operator*=(lns(rhs)); }
	constexpr lns& operator/=(const lns& rhs) {
		if (isnan()) return *this;
		if (rhs.isnan()) {
			setnan();
			return *this;
		}
		if (rhs.iszero()) {
#if LNS_THROW_ARITHMETIC_EXCEPTION
			throw lns_divide_by_zero();
#else
			setnan();
			return *this;
#endif
		}
		if (iszero()) return *this;

		ExponentBlockBinary lexp(_block), rexp(rhs._block); // strip the lns sign bit to yield the exponents
		bool negative = sign() ^ rhs.sign(); // determine sign of result
		if constexpr (behavior == Behavior::Saturating) { // saturating, no infinite
			constexpr ExponentBlockBinary maxexp(SpecificValue::maxpos), minexp(SpecificValue::maxneg);
			blockbinary<nbits, bt, BinaryNumberType::Signed> maxpos(maxexp), maxneg(minexp); // expand into type of sum
			blockbinary<nbits, bt, BinaryNumberType::Signed> expandedLexp(lexp), expandedRexp(rexp); // expand and sign extend if necessary
			blockbinary<nbits, bt, BinaryNumberType::Signed> sum;

			sum = ursub(expandedLexp, expandedRexp);
			// check if sum is in range
			if (sum >= maxpos) {
				_block = maxpos;
			}
			else if (sum <= maxneg) {
				_block = maxneg;   // == zero encoding
				negative = false;  // ignore lns sign, otherwise this becomes NaN
			}
			else {
				_block.assign(sum); // this might set the lns sign, but we are going to explicitly set it before returning
			}
		}
		else {
			lexp -= rexp;
			constexpr ExponentBlockBinary reserved(SpecificValue::maxneg);   // as in *=
			if (lexp == reserved) { setzero(); return *this; }
			_block.assign(lexp);
		}
		setsign(negative);
		return *this;
	}
	constexpr lns& operator/=(double rhs) { return operator/=(lns(rhs)); }

	// prefix/postfix operators
	// ++ is the next value up and -- the next value down, in value order (#2150). The encoding is
	// sign-magnitude with a two's complement exponent, so a raw ++ on it stepped a negative value
	// away from zero and walked onto the zero and NaN patterns. A step moves the exponent by one,
	// passes through zero between minneg and minpos, and stays at maxpos or maxneg (no infinity).
	// NaN stays NaN.
	constexpr lns& operator++() {
		if (isnan()) return *this;
		if (iszero()) { minpos(); return *this; }
		if (sign()) magnitudeDown(); else magnitudeUp();
		return *this;
	}
	constexpr lns operator++(int) {
		lns tmp(*this);
		operator++();
		return tmp;
	}
	constexpr lns& operator--() {
		if (isnan()) return *this;
		if (iszero()) { minneg(); return *this; }
		if (sign()) magnitudeUp(); else magnitudeDown();
		return *this;
	}
	constexpr lns operator--(int) {
		lns tmp(*this);
		operator--();
		return tmp;
	}

	// modifiers
	// clear resets all bits
	constexpr void clear()                         noexcept { _block.clear(); }
	constexpr void setzero()                       noexcept { _block.clear(); setbit(nbits - 2, true); }
	constexpr void setnan(bool sign = false)       noexcept { (sign ? clear() : _block.clear()); setbit(nbits - 1); setbit(nbits - 2); }
	constexpr void setinf(bool sign)               noexcept { (sign ? maxneg() : maxpos()); } // TODO: is that what we want?
	constexpr void setsign(bool s = true)          noexcept { setbit(nbits - 1, s); }
	constexpr void setbit(unsigned i, bool v = true) noexcept {
		unsigned blockIndex = i / bitsInBlock;
		if (i < nbits) {
			bt block = _block[blockIndex];
			bt null = bit_clear_mask<bt>(i, bitsInBlock);
			bt bit = bt(v ? 1 : 0);
			bt mask = bt(bit << (i % bitsInBlock));
			//_block[i / bitsInBlock] = bt((block & null) | mask);
			_block.setblock(blockIndex, bt((block & null) | mask));
		}
		// nop if i is out of range
	}
	constexpr void setbits(uint64_t value) noexcept {
		if constexpr (1 == nrBlocks) {
			_block.setblock(0, value & storageMask);
		}
		else if constexpr (1 < nrBlocks) {
			for (unsigned i = 0; i < nrBlocks; ++i) {
				_block.setblock(i, value & storageMask);
				// a shift by the full width of value is UB: 64-bit blocks past the first get zero (#2150)
				if constexpr (bitsInBlock < 64u) value >>= bitsInBlock; else value = 0;
			}
		}
		_block.setblock(MSU, static_cast<bt>(_block[MSU] & MSU_MASK)); // enforce precondition for fast comparison by properly nulling bits that are outside of nbits
	}
	
	// create specific number system values of interest
	constexpr lns& maxpos() noexcept {
		// maximum positive value has this bit pattern: 0-01..1-111...111, that is, sign = 0, integer = 01..11, fraction = 11..11
		clear();
		flip();
		setbit(nbits - 1ull, false); // sign = 0
		setbit(nbits - 2ull, false); // msb  = 0
		return *this;
	}
	constexpr lns& minpos() noexcept {
		// minimum positive value has this bit pattern: 0-100-00...01, that is, sign = 0, integer = 10..00, fraction = 00..01
		clear();
		if constexpr (nbits == 2) return *this;   // lns<2,0>: the exponent bit is the msb, so minpos is 1 (#2150)
		setbit(nbits - 2, true);    // msb  = 1
		setbit(0, true);            // lsb  = 1
		return *this;
	}
	constexpr lns& zero() noexcept {
		// the zero value has this bit pattern: 0-100..00-00..000, sign = 0, msb = 1, rest 0
		clear();
		setbit(nbits - 2, true);    // msb = 1
		return *this;
	}
	constexpr lns& minneg() noexcept {
		// minimum negative value has this bit pattern: 1-100-00...01, that is, sign = 1, integer = 10..00, fraction = 00..01
		clear();
		setbit(nbits - 1ull, true); // sign = 1
		if constexpr (nbits == 2) return *this;   // lns<2,0>: minneg is -1, as minpos (#2150)
		setbit(nbits - 2, true);    // msb  = 1
		setbit(0, true);            // lsb  = 1
		return *this;
	}
	constexpr lns& maxneg() noexcept {
		// maximum negative value has this bit pattern: 1-01..1-11..11, that is, sign = 1, integer = 01..1, fraction = 11..11
		clear();
		flip();
		setbit(nbits - 2ull, false); // msb  = 0
		return *this;
	}

	// selectors
	constexpr bool iszero() const noexcept { // special encoding: 0.1000.0000
		if constexpr (nrBlocks == 1) {
			return (_block[MSB_UNIT] == MSU_ZERO);
		}
		else if constexpr (nrBlocks == 2) {
			if constexpr (SPECIAL_BITS_TOGETHER) {
				return (_block[0] == 0 && _block[1] == MSU_ZERO);
			}
			else {
				return !sign() && _block[0] == MSB_BIT_MASK;
			}
		}
		else {
			if constexpr (SPECIAL_BITS_TOGETHER) {
				for (unsigned i = 0; i < nrBlocks - 1; ++i) {
					if (_block[i] != 0) return false;
				}
				return (_block[MSB_UNIT] == MSU_ZERO);  // this will cover the sign != 1 condition
			}
			else {
				for (unsigned i = 0; i < nrBlocks - 2; ++i) {
					if (_block[i] != 0) return false;
				}
				return !sign() && _block[MSB_UNIT] == BLOCK_MSB_MASK;
			}
		}
	}
	constexpr bool isneg()  const noexcept { return sign(); }
	constexpr bool ispos()  const noexcept { return !sign(); }
	constexpr bool isinf()  const noexcept { return false; }
	constexpr bool isnan()  const noexcept { // special encoding
		if constexpr (nrBlocks == 1) {
			return (_block[MSB_UNIT] == MSU_NAN);  // 1.1000.0000 is NaN
		}
		else if constexpr (nrBlocks == 2) {
			if constexpr (SPECIAL_BITS_TOGETHER) {
				return (_block[0] == 0 && _block[1] == MSU_NAN);
			}
			else {
				return sign() && (_block[MSU - 1] == BLOCK_MSB_MASK);
			}
		}
		else {
			if constexpr (SPECIAL_BITS_TOGETHER) {
				for (unsigned i = 0; i < nrBlocks - 1; ++i) {
					if (_block[i] != 0) return false;
				}
				return (_block[MSB_UNIT] == MSU_NAN);
			}
			else {
				for (unsigned i = 0; i < nrBlocks - 2; ++i) {
					if (_block[i] != 0) return false;
				}
				return sign() && (_block[MSU - 1] == BLOCK_MSB_MASK);
			}
		}
	}
	constexpr bool sign()   const noexcept { 
		return (SIGN_BIT_MASK & _block[MSU]) != 0;
	}
	// scale(): the integer power-of-two exponent (the integer part of the lns exponent).
	// Returns int by the library-wide scale() convention (posit/cfloat/... all return int).
	// LIMITATION (#1274): the lns exponent field is nbits-rbits-1 bits wide, so for
	// astronomically wide configurations (e.g. lns<64,11> ~ 2^52, lns<128,15> ~ 2^111) the
	// scale exceeds int range. operator int() keeps at most the low 64 bits and the C++20
	// int64->int conversion then reduces modulo 2^32 (well-defined, but not the true scale).
	// lns ARITHMETIC is unaffected -- it operates on the full fixed-point exponent, not on
	// scale(); only this metadata accessor loses the high bits. There is currently no public
	// full-width scale() alternative for such configurations.
	constexpr int  scale()  const noexcept {
		ExponentBlockBinary exp(_block);
		exp >>= rbits;
		return static_cast<int>(exp);   // int by convention; wide configs truncate (see note above, #1274)
	}
	constexpr blockbinary<nbits+2, std::uint32_t, BinaryNumberType::Unsigned> fraction() const noexcept {
		blockbinary<nbits + 2, std::uint32_t, BinaryNumberType::Unsigned> bb{ 0 };
		// extract the lower rbits bits: the fractional part of the fixed-point exponent
		for (unsigned i = 0; i < rbits; ++i) {
			bb.setbit(i, at(i));
		}
		return bb;
	}
	constexpr bool at(unsigned bitIndex) const noexcept {
		if (bitIndex >= nbits) return false; // fail silently as no-op
		// in bounds: bitIndex < nbits => index <= nrBlocks-1. The pragma silences a
		// GCC -fipa-icf false positive; see utility/icf_array_bounds.hpp.
		UNIVERSAL_ICF_ARRAY_BOUNDS_PUSH
		bt word = _block[bitIndex / bitsInBlock];
		UNIVERSAL_ICF_ARRAY_BOUNDS_POP
		bt mask = bt(1ull << (bitIndex % bitsInBlock));
		return (word & mask);
	}
	constexpr bt block(unsigned b) const noexcept {
		if (b < nrBlocks) return _block[b];
		return bt(0); // return 0 when block index out of bounds
	}
// GCC false positive: -Warray-bounds gets confused across deeply-inlined
	// template instantiations and reports blockbinary<64> access on smaller types
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Warray-bounds"
#endif
	constexpr uint8_t nibble(unsigned n) const noexcept {
		if (n < (1 + ((nbits - 1) >> 2))) {
			bt word = _block[(n * 4) / bitsInBlock];
			int nibbleIndexInWord = int(n % (bitsInBlock >> 2ull));
			bt mask = bt(0xF << (nibbleIndexInWord * 4));
			bt nibblebits = bt(mask & word);
			return uint8_t(nibblebits >> (nibbleIndexInWord * 4));
		}
		return false;
	}
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif

	explicit constexpr operator int()       const noexcept { return to_integer<int>(); }
	explicit constexpr operator long()      const noexcept { return to_integer<long>(); }
	explicit constexpr operator long long() const noexcept { return to_integer<long long>(); }
	explicit constexpr operator unsigned int()       const noexcept { return to_integer<unsigned int>(); }
	explicit constexpr operator unsigned long()      const noexcept { return to_integer<unsigned long>(); }
	explicit constexpr operator unsigned long long() const noexcept { return to_integer<unsigned long long>(); }
	explicit constexpr operator float()     const noexcept { return to_ieee754<float>(); }
	explicit constexpr operator double()    const noexcept { return to_ieee754<double>(); }
	
	// guard long double support to enable ARM and RISC-V embedded environments
#if LONG_DOUBLE_SUPPORT
	lns(long double initial_value)                        noexcept { *this = initial_value; }
	CONSTEXPRESSION lns& operator=(long double rhs)       noexcept { return convert_ieee754(rhs); }
	explicit constexpr operator long double()       const noexcept { return to_ieee754<long double>(); }
#endif

	// DECLARED here, DEFINED in lns/debug.hpp, so the arithmetic core needs no
	// <iostream> (#1334). Include debug.hpp to call it.
	void debugConstexprParameters();

	// normalize: decompose lns value into a blocktriple<rbits, REP> for quire accumulation.
	// LNS stores values in logarithmic domain; materializing to linear domain is inherently
	// approximate for non-integer exponents, so the double intermediary is acceptable here.
	// Guard: max_exponent must fit in binary64 exponent range to avoid double overflow.
	template<typename TargetBlockType = bt>
	void normalize(blocktriple<rbits, BlockTripleOperator::REP, TargetBlockType>& tgt) const {
		static_assert(max_exponent <= 1023,
			"lns configuration exceeds binary64 range: double(*this) would overflow");
		if (iszero()) { tgt.setzero(); return; }
		if (isnan())  { tgt.setnan();  return; }
		if (isinf())  { tgt.setinf(sign());  return; }
		double v = double(*this);
		tgt.setnormal();
		tgt.setsign(v < 0);
		int e;
		double frac = std::frexp(std::abs(v), &e);
		// frac is in [0.5, 1.0): rbits + 1 bits of significand, rounded to nearest, ties to even; the
		// cast truncated them (#2204). A carry out of the top bit moves the value up a binade
		// in exact double arithmetic, so the current floating-point rounding mode does not enter
		const double scaled = std::ldexp(frac, static_cast<int>(rbits) + 1);
		const double whole = std::floor(scaled);
		const double rest = scaled - whole;
		uint64_t sig = static_cast<uint64_t>(whole);
		if (rest > 0.5 || (rest == 0.5 && (sig & 1u))) ++sig;
		if constexpr (rbits + 1u < 64u) {   // at rbits = 63 the 53-bit frac cannot carry out
			if (sig >> (rbits + 1u)) { sig >>= 1; ++e; }
		}
		tgt.setscale(e - 1);
		tgt.setbits(sig);
	}

protected:

	// the next larger magnitude: the exponent up by one, maxpos's exponent stays
	constexpr void magnitudeUp() noexcept {
		const bool s = sign();
		ExponentBlockBinary e(_block);
		constexpr ExponentBlockBinary top(SpecificValue::maxpos);
		if (e == top) return;
		++e;
		_block.assign(e);
		setsign(s);
	}
	// the next smaller magnitude: the exponent down by one, minpos's goes to zero
	constexpr void magnitudeDown() noexcept {
		const bool s = sign();
		ExponentBlockBinary e(_block);
		--e;
		constexpr ExponentBlockBinary reserved(SpecificValue::maxneg);
		if (e == reserved) { setzero(); return; }
		_block.assign(e);
		setsign(s);
	}

	/// <summary>
	/// 1's complement of the encoding. Used internally to create specific bit patterns
	/// </summary>
	/// <returns>reference to this cfloat object</returns>
	constexpr lns& flip() noexcept { // in-place one's complement
		for (unsigned i = 0; i < nrBlocks; ++i) {
			//_block[i] = bt(~_block[i]);
			_block.setblock(i, bt(~_block[i]));
		}
		//_block[MSU] &= MSU_MASK; // assert precondition of properly nulled leading non-bits
		_block.setblock(MSU, bt(_block[MSU] & MSU_MASK));
		return *this;
	}

	/// <summary>
	/// string assignment is not implemented yet: the lns is cleared to zero and the string is ignored
	/// </summary>
	/// <param name="str">ignored</param>
	/// <returns>reference to this lns, now zero</returns>
	/// Clang doesn't support constexpr yet on string manipulations, so we need to make it conditional
	CONSTEXPRESSION lns& assign(const std::string& str) noexcept {
		clear();
		return *this;
	}

	//////////////////////////////////////////////////////
	/// convertion routines from native types

	// an integer past 2^53 goes through efloat exactly; through double it lost its low bits
	template<typename SignedInt>
	CONSTEXPRESSION lns& convert_signed(SignedInt v) noexcept {
		constexpr long long exactInDouble = 1ll << 53;
		if (v > -exactInDouble && v < exactInDouble) return convert_ieee754(double(v));
		lns_rounding::encodeValue(lns_rounding::E(static_cast<long long>(v)), *this);
		return *this;
	}
	template<typename UnsignedInt>
	CONSTEXPRESSION lns& convert_unsigned(UnsignedInt v) noexcept {
		constexpr unsigned long long exactInDouble = 1ull << 53;
		if (v == 0 || v < exactInDouble) return convert_ieee754(double(v));
		lns_rounding::encodeValue(lns_rounding::E(static_cast<unsigned long long>(v)), *this);
		return *this;
	}
	// A native value converts to the lns whose exponent is z = 2^rbits * log2|v| rounded to the
	// nearest integer once, ties to even, then the Behavior's range rule (lns_rounding::encodeValue,
	// #2150). The conversion used to round the double log2(v) a second time (float input disagreed
	// with double(f) input for 3% of lns<24,16> values and every lns<64,50> one), dropped the sign of
	// a negative exponent past 64 bits (lns<80,40>(0.5) was inf), applied no range rule under
	// Wrapping (a finite value could land on the zero/NaN pattern), and built a wider lns for the
	// saturating range check, which made lns<70,63> unconstructible from any native value.
	template<typename Real>
	CONSTEXPRESSION lns& convert_ieee754(Real v) noexcept {
		if constexpr (bCollectLnsEventStatistics) ++lnsStats.conversionEvents;
		bool s{ false };
		uint64_t unbiasedExponent{ 0 };
		uint64_t rawFraction{ 0 };
		uint64_t bits{ 0 };
		extractFields(v, s, unbiasedExponent, rawFraction, bits);
		if (unbiasedExponent == ieee754_parameter<Real>::eallset) { // nan and inf need to be remapped
			// IEEE-754: exponent all ones with a ZERO fraction is infinity, and with ANY
			// non-zero fraction is a NaN, whatever the payload.  This used to compare the
			// fraction for equality against three specific payloads, so every other one --
			// including the canonical signalling 0x1 -- missed all three and fell through to
			// the numeric path below, which turned a NaN into a finite value or an infinity.
			// Same defect as cfloat's, same origin; issue #1303.
			if (rawFraction == 0ull) {
				setinf(s);
				return *this;
			}
			// lns has a single NaN encoding, so the quiet / signalling distinction the
			// source carries in its fraction MSB has nowhere to go and is not preserved.
			setnan();
			return *this;
		}
		if (v == 0.0) {
			setzero();
			return *this;
		}
		if constexpr (std::is_same_v<Real, float> || std::is_same_v<Real, double>) {
			lns_rounding::encodeDouble(static_cast<double>(v), *this);   // a float is exact as a double
		}
		else {
			// long double: exact in efloat at run time; at compile time efloat's long double constructor
			// is not available, and a long double that is a double goes through the double path
			// a value past binary64's range goes to efloat before any narrowing: the cast would overflow,
			// which traps when overflow traps are enabled
			const Real a = (v < Real(0)) ? -v : v;
			const bool inDoubleRange = (a <= static_cast<Real>(std::numeric_limits<double>::max())) && (a >= static_cast<Real>(std::numeric_limits<double>::min()));
			if (std::is_constant_evaluated()) {
				lns_rounding::encodeDouble(static_cast<double>(v), *this);
			}
			else if (inDoubleRange && static_cast<Real>(static_cast<double>(v)) == v) {
				lns_rounding::encodeDouble(static_cast<double>(v), *this);
			}
			else {
				lns_rounding::encodeValue(lns_rounding::E(v), *this);
			}
		}
		return *this;
	}

	//////////////////////////////////////////////////////
	/// convertion routines to native types

	// Integer casts follow the library's integer-cast rule (shared/integer_cast.hpp, #2104, USER
	// decision on #2150): truncate toward zero, exactly at any width; a value past the range
	// saturates to +/-max() (unsigned: [0, max() - 1]); NaN gives the integer NaR, min() for a
	// signed type and max() for an unsigned one. They went through double: NaN and out-of-range
	// values were undefined behaviour, and wide values lost their low bits.
	template<typename Integer>
	constexpr Integer to_integer() const noexcept {
		static_assert(std::is_integral_v<Integer> && sizeof(Integer) <= 8, "to_integer: an integer type of at most 64 bits");
		if (isnan()) return integer_nar<Integer>();
		if (iszero()) return Integer(0);
		const bool negative = sign();
		const bool belowOne = at(nbits - 2u);   // a negative exponent: |x| < 1
		if (belowOne) return Integer(0);
		constexpr int digits = std::numeric_limits<Integer>::digits;   // magnitude bits
		// |x| >= 2^digits, past every value of the type: the exponent's integer part reaches digits
		if (lns_rounding::log2AtLeast(*this, digits)) return integer_saturate<Integer>(negative);
		const uint64_t magnitude = lns_rounding::toUint64(lns_rounding::integerPart(*this, false).n);
		return integer_from_magnitude<Integer>(negative, false, magnitude);
	}
	template<typename SignedInt>
	constexpr SignedInt to_signed() const noexcept { return to_integer<SignedInt>(); }
	template<typename UnsignedInt>
	constexpr UnsignedInt to_unsigned() const noexcept { return to_integer<UnsignedInt>(); }
	template<typename TargetFloat>
	CONSTEXPRESSION TargetFloat to_ieee754() const noexcept {
		// special case handling
		if (isnan()) return TargetFloat(NAN);
		if (iszero()) return TargetFloat(0.0f);
		bool negative = sign(); // cache for later decision
		// an exponent that fits an int64 (every layout up to 64 bits): k * 2^-rbits is exact in one
		// operation, instead of a bit-by-bit sum (#2150). A float result is evaluated in double.
		{
			int64_t k = 0;
			if (lns_rounding::exponentInt64(*this, k)) {
				using Acc = std::conditional_t<std::is_same_v<TargetFloat, float>, double, TargetFloat>;
				const Acc e = static_cast<Acc>(k) / static_cast<Acc>(1ull << rbits);
				Acc v{};
				if constexpr (std::is_same_v<Acc, double>) {
					v = sw::math::constexpr_math::exp2(e);
				}
				else {
					if (std::is_constant_evaluated()) v = static_cast<Acc>(sw::math::constexpr_math::exp2(static_cast<double>(e)));
					else v = std::exp2(e);
				}
				const TargetFloat r = static_cast<TargetFloat>(v);
				return negative ? -r : r;
			}
		}
		// pick up the absolute value of the minimum normal and subnormal exponents 
		constexpr unsigned minNormalExponent = static_cast<unsigned>(-ieee754_parameter<TargetFloat > ::minNormalExp);
		constexpr unsigned minSubnormalExponent = static_cast<unsigned>(-ieee754_parameter<TargetFloat>::minSubnormalExp);
		static_assert(rbits <= minSubnormalExponent, "lns::to_ieee754: fraction is too small to represent with requested floating-point type");
		TargetFloat multiplier = 0;
		if constexpr (rbits > minNormalExponent) { // value is a subnormal number
			multiplier = ieee754_parameter<TargetFloat>::minSubnormal;
			for (unsigned i = 0; i < minSubnormalExponent - rbits; ++i) {
				multiplier *= 2.0f; // these are error free multiplies
			}
		}
		else {
			// the value is a normal number
			multiplier = ieee754_parameter<TargetFloat>::minNormal;
			for (unsigned i = 0; i < minNormalExponent - rbits; ++i) {
				multiplier *= 2.0f; // these are error free multiplies
			}
		}
		// you pop out here with multiplier set to the weight of the starting bit
		ExponentBlockBinary bb(_block);  // strip the sign bit
		bool expNegative = bb.sign();
		if (expNegative) bb.twosComplement();
		// construct the value
		TargetFloat value{ 0.0 };
		unsigned bit = 0;
		for (unsigned b = 0; b < bb.nrBlocks; ++b) {
			BlockType mask = static_cast<BlockType>(1ull);
			BlockType limb = bb[b];
			for (unsigned i = 0; i < bitsInBlock; ++i) {
				if (limb & mask) value += multiplier;
				if (bit == nbits - 2) break; // skip the sign bit of the lns
				++bit;
				mask <<= 1;
				multiplier *= 2.0;
			}
		}
		value = (expNegative ? -value : value);
		// Use sw::math::constexpr_math::exp2 (not std::pow which isn't
		// constexpr until C++26) so this conversion is evaluable at compile
		// time. exp2 is also a more direct fit than pow(2, value).
		// cm only has float/double overloads; for long double we dispatch
		// via std::is_constant_evaluated -- compile-time uses cm (lossy at
		// the long-double tail), runtime uses std::exp2 to preserve the
		// extended-precision exponent range. Same rationale as the log2 site
		// in convert_ieee754.
		if constexpr (std::is_same_v<TargetFloat, float> || std::is_same_v<TargetFloat, double>) {
			value = sw::math::constexpr_math::exp2(value);
		} else {
			if (std::is_constant_evaluated()) {
				value = static_cast<TargetFloat>(sw::math::constexpr_math::exp2(static_cast<double>(value)));
			} else {
				value = std::exp2(value);
			}
		}
		return (negative ? -value : value);
	}

private:
	BlockBinary _block;

	////////////////////// operators

	/// stream operators

	// Declared, not defined: the definitions live in lns/iostream.hpp so the core needs
	// only <iosfwd> (#1334). Declaring them as templates -- rather than the in-class
	// non-template friends they were -- is what lets the definition sit at namespace
	// scope in another header.
	template<unsigned nnbits, unsigned nrbits, typename nbt, auto... nxtra>
	friend std::ostream& operator<<(std::ostream& ostr, const lns<nnbits, nrbits, nbt, nxtra...>& r);
	template<unsigned nnbits, unsigned nrbits, typename nbt, auto... nxtra>
	friend std::istream& operator>>(std::istream& istr, lns<nnbits, nrbits, nbt, nxtra...>& r);

	// lns - logic operators

	friend constexpr bool operator==(const lns& lhs, const lns& rhs) {
		if (lhs.isnan() || rhs.isnan()) return false;
		return lhs._block == rhs._block;
	}
	friend constexpr bool operator< (const lns& lhs, const lns& rhs) {
		if (lhs.isnan() || rhs.isnan()) return false;
		blockbinary<nbits-1, bt, BinaryNumberType::Signed> l(lhs._block), r(rhs._block); // extract the 2's complement exponent
		bool lhs_is_negative = lhs.sign();
		return (lhs_is_negative != rhs.sign()) ? lhs_is_negative
		                                       : lhs_is_negative ? l > r : l < r;
	}

	friend constexpr bool operator!=(const lns& lhs, const lns& rhs) {
		return !operator==(lhs, rhs);
	}
	friend constexpr bool operator> (const lns& lhs, const lns& rhs) {
		return  operator< (rhs, lhs);
	}
	friend constexpr bool operator<=(const lns& lhs, const lns& rhs) {
		if (lhs.isnan() || rhs.isnan()) return false;
		return !operator> (lhs, rhs);
	}
	friend constexpr bool operator>=(const lns& lhs, const lns& rhs) {
		if (lhs.isnan() || rhs.isnan()) return false;
		return !operator< (lhs, rhs);
	}

	// lns - literal logic operators

	friend constexpr bool operator==(const lns& lhs, double rhs) { return lhs == lns(rhs); }
	friend constexpr bool operator!=(const lns& lhs, double rhs) { return !operator==(lhs, rhs); }
	friend constexpr bool operator< (const lns& lhs, double rhs) { return lhs < lns(rhs); }
	friend constexpr bool operator> (const lns& lhs, double rhs) { return  operator< (rhs, lhs); }
	// through the lns overloads, which return false for a NaN: !(lhs > NaN) was true (#2150)
	friend constexpr bool operator<=(const lns& lhs, double rhs) { return lhs <= lns(rhs); }
	friend constexpr bool operator>=(const lns& lhs, double rhs) { return lhs >= lns(rhs); }

	// lns - lns binary arithmetic operators

	friend constexpr lns operator+(const lns& lhs, const lns& rhs) {
		lns sum(lhs);
		sum += rhs;
		return sum;
	}
	friend constexpr lns operator-(const lns& lhs, const lns& rhs) {
		lns diff(lhs);
		diff -= rhs;
		return diff;
	}
	friend constexpr lns operator*(const lns& lhs, const lns& rhs) {
		lns mul(lhs);
		mul *= rhs;
		return mul;
	}
	friend constexpr lns operator/(const lns& lhs, const lns& rhs) {
		lns ratio(lhs);
		ratio /= rhs;
		return ratio;
	}

	// lns - literal binary arithmetic operators

	friend constexpr lns operator+(const lns& lhs, double rhs) {
		lns sum(lhs);
		sum += rhs;
		return sum;
	}
	friend constexpr lns operator-(const lns& lhs, double rhs) {
		lns diff(lhs);
		diff -= rhs;
		return diff;
	}
	friend constexpr lns operator*(const lns& lhs, double rhs) {
		lns mul(lhs);
		mul *= rhs;
		return mul;
	}
	friend constexpr lns operator/(const lns& lhs, double rhs) {
		lns ratio(lhs);
		ratio /= rhs;
		return ratio;
	}

	// literal - lns binary arithmetic operators

	friend constexpr lns operator+(double lhs, const lns& rhs) {
		lns sum(lhs);
		sum += rhs;
		return sum;
	}
	friend constexpr lns operator-(double lhs, const lns& rhs) {
		lns diff(lhs);
		diff -= rhs;
		return diff;
	}
	friend constexpr lns operator*(double lhs, const lns& rhs) {
		lns mul(lhs);
		mul *= rhs;
		return mul;
	}
	friend constexpr lns operator/(double lhs, const lns& rhs) {
		lns ratio(lhs);
		ratio /= rhs;
		return ratio;
	}
};

// return the Unit in the Last Position: the gap from |a| to the next larger magnitude, or to the next
// smaller one at maxpos, positive either way (#2150: ulp(maxpos) was negative)
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
inline lns<nbits, rbits, bt, xtra...> ulp(const lns<nbits, rbits, bt, xtra...>& a) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	if (a.isnan()) return a;
	Lns m(a);
	m.setsign(false);
	if (m.iszero()) return Lns(SpecificValue::minpos);
	Lns next(m);
	++next;
	if (next == m) {   // maxpos
		--next;
		return m - next;
	}
	return next - m;
}

// standard library functions for floating point

/// Magnitude of a scientific notation value (equivalent to turning the sign bit off).
/// The NaN pattern carries the sign bit: clearing it gave zero (#2150)
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
constexpr lns<nbits, rbits, bt, xtra...> abs(const lns<nbits, rbits, bt, xtra...>& v) {
	if (v.isnan()) return v;
	lns<nbits, rbits, bt, xtra...> magnitude(v);
	magnitude.setsign(false);
	return magnitude;
}

// frexp and ldexp work on the exponent field, exactly (#2150): ldexp is an exponent add, frexp an
// exponent split. They went through double, which lost every value past its range
// (ldexp(2^2000, -1500) on lns<32,8> gave maxpos, frexp(2^2000) gave (inf, 0)).

// x = m 2^exp with |m| in [1/2, 1): exp = floor(log2|x|) + 1, m's exponent k - exp 2^rbits in [-2^rbits, 0).
// exp saturates to the int range for layouts whose binary exponent passes it. A layout whose smallest
// value is 1/2 or more (nbits - rbits <= 2: lns<5,3>, lns<8,7>) cannot hold every m in [1/2, 1): m is
// clamped to the smallest value of the layout, and ldexp(m, exp) is then above x.
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> frexp(const lns<nbits, rbits, bt, xtra...>& x, int* exp) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	using lns_rounding::E;
	*exp = 0;
	if (x.isnan() || x.iszero()) return x;
	const bool negative = x.sign();
	constexpr int64_t intMax = std::numeric_limits<int>::max(), intMin = std::numeric_limits<int>::min();
	constexpr unsigned ebits = nbits - 1u;
	Lns m;
	int64_t k = 0;
	if constexpr (rbits <= 61u) {
		if (lns_rounding::exponentInt64(x, k)) {
			const int64_t q = k >> rbits;                  // floor(log2|x|); + 1 below, clamped first
			const int64_t e = (q >= intMax) ? intMax : q + 1;
			int64_t km = static_cast<int64_t>(static_cast<uint64_t>(k) & ((uint64_t(1) << rbits) - 1u)) - (int64_t(1) << rbits);
			// m below the field's smallest exponent kmin + 1 (1/2 is the zero pattern when the field has
			// no integer bit beyond it, and fraction-only layouts such as lns<8,7> start above 1/2): the
			// smallest representable m, which is in [1/2, 1)
			if constexpr (ebits - 1u <= 62u) {   // a wider field holds every km >= -2^rbits
				constexpr int64_t kminPlusOne = -(int64_t(1) << (ebits - 1u)) + 1;
				if (km < kminPlusOne) km = kminPlusOne;
			}
			lns_rounding::encodeInt(km, negative, m);
			*exp = static_cast<int>(e > intMax ? intMax : (e < intMin ? intMin : e));
			return m;
		}
	}
	const E one_r = ldexp(E(1.0), static_cast<int>(rbits));
	const E kE = lns_rounding::exponentOf(x);
	const E e = floor(kE / one_r) + E(1.0);
	E km = kE - e * one_r;
	const E kminPlusOne = E(1.0) - ldexp(E(1.0), static_cast<int>(ebits) - 1);
	if (km < kminPlusOne) km = kminPlusOne;   // as above
	lns_rounding::encode(km, negative, m);
	const double ed = double(e);
	*exp = (ed > double(intMax)) ? int(intMax) : ((ed < double(intMin)) ? int(intMin) : static_cast<int>(ed));
	return m;
}

// x 2^exp: the exponent field plus exp 2^rbits, then the Behavior's range rule
template<unsigned nbits, unsigned rbits, typename bt, auto... xtra>
lns<nbits, rbits, bt, xtra...> ldexp(const lns<nbits, rbits, bt, xtra...>& x, int exp) {
	using Lns = lns<nbits, rbits, bt, xtra...>;
	using lns_rounding::E;
	if (x.isnan() || x.iszero() || exp == 0) return x;
	const bool negative = x.sign();
	Lns r;
	int64_t k = 0;
	if constexpr (rbits <= 30u) {
		if (lns_rounding::exponentInt64(x, k) && k > -(int64_t(1) << 61) && k < (int64_t(1) << 61)) {
			lns_rounding::encodeInt(k + static_cast<int64_t>(exp) * (int64_t(1) << rbits), negative, r);
			return r;
		}
	}
	lns_rounding::encode(lns_rounding::exponentOf(x) + ldexp(E(static_cast<long long>(exp)), static_cast<int>(rbits)), negative, r);
	return r;
}

}} // namespace sw::universal
