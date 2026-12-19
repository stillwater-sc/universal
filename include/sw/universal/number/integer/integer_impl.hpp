#pragma once
// integer_impl.hpp: implementation of a fixed-size arbitrary precision integer number
//
// Copyright (C) 2017-2022 Stillwater Supercomputing, Inc.
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/icf_array_bounds.hpp>
#include <string>
#include <cstdint>   // std::uint8_t/uint64_t and the signed fixed-width types, used throughout
#include <cstdio>   // fprintf(stderr,...) for the diagnostics; keeps <iostream> out of the core (#1334)
#include <algorithm>
#include <cmath>    // std::frexp / std::ldexp: the native float conversions (#2131)
#include <limits>
#include <string_view>
#include <type_traits>  // for std::is_constant_evaluated() dispatch around mul128/addcarry

// supporting types and functions
#include <universal/number/shared/specific_value_encoding.hpp>
#include <universal/number/shared/blocktype.hpp>
#include <universal/internal/blocktype/carry.hpp> // carry-detection intrinsics for uint64_t limbs
#include <universal/internal/blocktype/limb_division.hpp> // limb::divide, behind idiv (#1744)
#include <universal/native/integer_core.hpp>  // nlz(), which integer.hpp users reach through this header
#include <universal/utility/string_parse.hpp>   // shared constexpr scan_prefix / scan_sign / char classifiers

/*
the integer arithmetic can be configured to:
- throw exceptions on overflow
- throw exceptions on arithmetic
- throw exceptions on encoding errors for Whole and Natural Numbers

you need the exception types defined, but you have the option to throw them
 */
// INTEGER_ENABLE_LITERALS / INTEGER_THROW_ARITHMETIC_EXCEPTION: the defaults live
// HERE, beside the #if blocks that test them, rather than in the integer.hpp
// umbrella. Including core.hpp directly would otherwise leave them undefined, #if
// would evaluate them as 0, and the literal operators would silently disappear from
// that path -- the trap #1390 hit with POSIT_ENABLE_LITERALS. See #1334.
#if !defined(INTEGER_ENABLE_LITERALS)
#define INTEGER_ENABLE_LITERALS 1
#endif
#include <universal/utility/exceptions.hpp>  // UNIVERSAL_HAS_EXCEPTIONS (#1925)
// INTEGER_THROW_DIVIDE_BY_ZERO: a division or remainder by zero throws integer_divide_by_zero.
// integer has no NaN to carry the failure in the value, so it throws unless the application
// opts out, by setting this to 0 or, when this is not set, INTEGER_THROW_ARITHMETIC_EXCEPTION
// to 0. With it off, x / 0 and x % 0 are 0 and nothing is printed (#1894). Decided before the
// default below, so that an INTEGER_THROW_ARITHMETIC_EXCEPTION the application set is told
// apart from that default.
#if !defined(INTEGER_THROW_DIVIDE_BY_ZERO)
#if defined(INTEGER_THROW_ARITHMETIC_EXCEPTION)
#define INTEGER_THROW_DIVIDE_BY_ZERO INTEGER_THROW_ARITHMETIC_EXCEPTION
#else
// throw by default, unless the build has exceptions disabled (#1925)
#define INTEGER_THROW_DIVIDE_BY_ZERO UNIVERSAL_HAS_EXCEPTIONS
#endif
#endif
// INTEGER_THROW_ARITHMETIC_EXCEPTION gates the other arithmetic errors: the domain errors of
// WholeNumber and NaturalNumber
#if !defined(INTEGER_THROW_ARITHMETIC_EXCEPTION)
#define INTEGER_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

#include <universal/number/integer/exceptions.hpp>

 // composition types used by integer
#include <universal/internal/blocktriple/blocktriple_fwd.hpp>  // normalize() only NAMES blocktriple;
                                                              // it is a member template, so the definition
                                                              // is needed only where it is called (#1334)

#include <universal/internal/bit_manipulation.hpp>

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {

enum class IntegerNumberType {
	IntegerNumber = 0,  // { ...,-3,-2,-1,0,1,2,3,... }
	WholeNumber   = 1,  // {              0,1,2,3,... }   the operators check this domain (#2131)
	NaturalNumber = 2   // {                1,2,3,... }, and NaNN: the all-zeros encoding, Not a Natural Number (#2137)
};

constexpr IntegerNumberType IntegerNumber = IntegerNumberType::IntegerNumber;
constexpr IntegerNumberType WholeNumber = IntegerNumberType::WholeNumber;
constexpr IntegerNumberType NaturalNumber = IntegerNumberType::NaturalNumber;

// scale calculate the power of 2 exponent that would capture an approximation of a normalized real value
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
inline long scale(const integer<nbits, BlockType, NumberType>& i) {
	integer<nbits, BlockType, NumberType> v(i);
	if (i.sign()) { // special case handling
		v.twosComplement();
		if (v == i) {  // special case of 10000..... largest negative number in 2's complement encoding
			return long(nbits - 1);
		}
	}
	// calculate scale
	long scale = 0;
	while (v > 1) {
		++scale;
		v >>= 1;
	}
	return scale;
}

// signed integer conversion
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
inline constexpr integer<nbits, BlockType, NumberType>& convert(int64_t v, integer<nbits, BlockType, NumberType>& result) {	return result.convert(v); }
// unsigned integer conversion
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
inline constexpr integer<nbits, BlockType, NumberType>& convert(uint64_t v, integer<nbits, BlockType, NumberType>& result) { return result.convert(v); }

template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
bool parse(const std::string& number, integer<nbits, BlockType, NumberType>& v);

// idiv_t for integer<nbits, BlockType, NumberType> to capture quotient and remainder during long division
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
struct idiv_t {
	// zero limbs: raw scratch values, never domain checked (a NaturalNumber 0 is its NaNN encoding)
	constexpr idiv_t() : quot{}, rem{} {};
	integer<nbits, BlockType, NumberType> quot; // quotient
	integer<nbits, BlockType, NumberType> rem;  // remainder
};

/*
The rules for detecting overflow in a two's complement sum are simple:
 - If the sum of two positive numbers yields a negative result, the sum has overflowed.
 - If the sum of two negative numbers yields a positive result, the sum has overflowed.
 - Otherwise, the sum has not overflowed.
It is important to note the overflow and carry out can each occur without the other. 
In unsigned numbers, carry out is equivalent to overflow. In two's complement, carry out tells 
you nothing about overflow.

The reason for the rules is that overflow in two's complement occurs, not when a bit is carried out 
out of the left column, but when one is carried into it. That is, when there is a carry into the sign. 
The rules detect this error by examining the sign of the result. A negative and positive added together 
cannot overflow, because the sum is between the addends. Since both of the addends fit within the
allowable range of numbers, and their sum is between them, it must fit as well.

When implementing addition/subtraction on chuncks the overflow condition must be deduced from the 
chunk values. The chunks need to be interpreted as unsigned binary segments.
*/

// integer is an arbitrary fixed-sized 2's complement integer
template<unsigned _nbits, typename bt = std::uint8_t, IntegerNumberType _NumberType = IntegerNumberType::IntegerNumber>
class integer {
public:
	// cache template parameters
	static constexpr unsigned nbits = _nbits;
	typedef bt BlockType;
	static constexpr IntegerNumberType NumberType = _NumberType;
	// derive other parameters
	static constexpr unsigned bitsInByte = 8ull;
	static constexpr unsigned bitsInBlock = sizeof(bt) * bitsInByte;
	static constexpr unsigned nrBlocks = 1ull + ((nbits - 1ull) / bitsInBlock);
	static constexpr unsigned MSU = nrBlocks - 1ull;
	static constexpr bt       ALL_ONES = bt(~0); // block type specific all 1's value
	static constexpr unsigned bitSurplus = (nrBlocks * bitsInBlock - nbits);
	static constexpr unsigned bitsInMSU = bitsInBlock - bitSurplus;
	static constexpr bool     EXACT_FIT = (bitSurplus == 0);
	static constexpr unsigned signBitShift = (EXACT_FIT ? (bitsInBlock - 1) : bitsInMSU - 1);
	static constexpr bt       SIGN_BIT_MASK = bt(1ull << signBitShift);
	static constexpr bt       MSU_MASK = bt(ALL_ONES >> bitSurplus);
	static constexpr bt       SIGN_EXTENTION_BITS = static_cast<bt>(~MSU_MASK);
	static constexpr uint64_t storageMask = (uint64_t(~0) >> (64u - bitsInBlock));
	static constexpr uint64_t BASE = (ALL_ONES + 1ull);

	/// trivial constructor
	constexpr integer() noexcept = default;

	/// Construct a new integer from another, sign extend when necessary, BlockTypes must be the same
	template<unsigned srcbits>
	constexpr integer(const integer<srcbits, BlockType, NumberType>& a) {
//		static_assert(srcbits > nbits, "Source integer is bigger than target: potential loss of precision"); // TODO: do we want this?
		bitcopy(a);
		if constexpr (srcbits < nbits && NumberType == IntegerNumberType::IntegerNumber) {
			if (a.sign()) { // sign extend
				for (unsigned i = srcbits; i < nbits; ++i) {
					setbit(i);
				}
			}
		}
	}

	// initializers for native types
	constexpr integer(signed char initial_value)        noexcept { *this = initial_value; }
	constexpr integer(short initial_value)              noexcept { *this = initial_value; }
	constexpr integer(int initial_value)                noexcept { *this = initial_value; }
	constexpr integer(long initial_value)               noexcept { *this = initial_value; }
	constexpr integer(long long initial_value)          noexcept { *this = initial_value; }
	constexpr integer(char initial_value)               noexcept { *this = initial_value; }
	constexpr integer(unsigned short initial_value)     noexcept { *this = initial_value; }
	constexpr integer(unsigned int initial_value)       noexcept { *this = initial_value; }
	constexpr integer(unsigned long initial_value)      noexcept { *this = initial_value; }
	constexpr integer(unsigned long long initial_value) noexcept { *this = initial_value; }
	constexpr integer(float initial_value)              noexcept { *this = initial_value; }
	// C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
	// carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
	template<stdfloat_type Real>
	constexpr integer(Real v) noexcept : integer(static_cast<stdfloat_carrier_t<Real>>(v)) {}
	template<stdfloat_type Real>
	constexpr integer& operator=(Real v) noexcept { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
	template<stdfloat_type Real> requires stdfloat_convertible<integer, Real, true>
	explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
	constexpr integer(double initial_value)             noexcept { *this = initial_value; }
	constexpr integer(long double initial_value)        noexcept { *this = initial_value; }

	// specific value constructors
	constexpr integer(const std::string& s) noexcept { assign(s); }
	constexpr integer(const SpecificValue code) noexcept
		: _block{ 0 } {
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
		case SpecificValue::infneg:
		case SpecificValue::infpos:
		case SpecificValue::qnan:
		case SpecificValue::snan:
		case SpecificValue::nar:
			zero();
			break;
		}
	}

	// access operator for bits
	// this needs a proxy to be able to create l-values
	// bool operator[](const unsigned int i) const //

	// simpler interface for now, using at(i) and set(i)/reset(i)

	// assignment operators for native types
	constexpr integer& operator=(signed char rhs)        { return convert_signed(rhs); }
	constexpr integer& operator=(short rhs)              { return convert_signed(rhs); }
	constexpr integer& operator=(int rhs)                { return convert_signed(rhs); }
	constexpr integer& operator=(long rhs)               { return convert_signed(rhs); }
	constexpr integer& operator=(long long rhs)          { return convert_signed(rhs); }
	// plain char: for a NaturalNumber it follows its own signedness, so where char is signed char(-1) is
	// -1 and gives NaNN (#2137); the other kinds keep the unsigned conversion they always used (a
	// WholeNumber's signed path is domain checked and would throw inside the noexcept constructor)
	constexpr integer& operator=(char rhs) {
		if constexpr (NumberType == NaturalNumber && std::is_signed_v<char>) return convert_signed(static_cast<signed char>(rhs));
		else return convert_unsigned(rhs);
	}
	constexpr integer& operator=(unsigned short rhs)     { return convert_unsigned(rhs); }
	constexpr integer& operator=(unsigned int rhs)       { return convert_unsigned(rhs); }
	constexpr integer& operator=(unsigned long rhs)      { return convert_unsigned(rhs); }
	constexpr integer& operator=(unsigned long long rhs) { return convert_unsigned(rhs); }
	constexpr integer& operator=(float rhs)              { return convert_ieee(rhs); }
	constexpr integer& operator=(double rhs)             { return convert_ieee(rhs); }
#if LONG_DOUBLE_SUPPORT
	constexpr integer& operator=(long double rhs)        { return convert_ieee(rhs); }
#endif

#ifdef ADAPTER_POSIT_AND_INTEGER
	// convenience assignment operator 
	template<unsigned nbits, unsigned es>
	integer& operator=(const posit<nbits, es>& rhs) {
		convert_p2i(rhs, *this);
		return *this;
	}
#endif // ADAPTER_POSIT_AND_INTEGER

	// prefix operators
	constexpr integer operator-() const {
		if constexpr (NumberType == NaturalNumber) {
			integer nann;
			nann.clear();
			return nann;   // the negation of a natural number is not a natural number: NaNN
		}
		integer negated(*this);
		negated.flip();
		negated += 1;
		return negated;
	}
	// one's complement
	constexpr integer operator~() const {
		integer complement(*this);
		complement.flip();
		return complement;
	}
	// increment
	constexpr integer operator++(int) {
		integer tmp(*this);
		operator++();
		return tmp;
	}
	// The prefix ++ and -- work on the limbs directly. They used to add or subtract a
	// temporary integer(1), and on MSVC that gave 0 + 1 == 0 for integer<nbits < 64, uint64_t>,
	// and with it wrong twosComplement(), subtraction, comparison and division (#1500). The
	// postfix forms above and below still copy the old value, which is what they return.
	constexpr integer& operator++() {
		if constexpr (NumberType == NaturalNumber) {
			if (iszero()) return *this;   // NaNN propagates
		}
		for (unsigned i = 0; i < nrBlocks; ++i) {
			_block[i] = static_cast<bt>(_block[i] + bt(1));
			if (_block[i] != bt(0)) break;  // no carry into the next limb
		}
		_block[MSU] = static_cast<bt>(_block[MSU] & MSU_MASK); // assert precondition of properly nulled leading non-bits
		return *this;
	}
	// decrement
	constexpr integer operator--(int) {
		integer tmp(*this);
		operator--();
		return tmp;
	}
	constexpr integer& operator--() {
		if constexpr (NumberType == NaturalNumber) {
			// NaNN stays NaNN, and 1 - 1 is NaNN, the all-zeros encoding the decrement produces anyway
			if (iszero()) return *this;
		}
#if INTEGER_THROW_ARITHMETIC_EXCEPTION
		// the domain checks operator-= applies to x - 1
		if constexpr (NumberType == WholeNumber) {
			if (iszero()) throw integer_wholenumber_cannot_be_negative{};
		}
#endif
		for (unsigned i = 0; i < nrBlocks; ++i) {
			const bool borrow = (_block[i] == bt(0));
			_block[i] = static_cast<bt>(_block[i] - bt(1));
			if (!borrow) break;  // no borrow from the next limb
		}
		_block[MSU] = static_cast<bt>(_block[MSU] & MSU_MASK); // assert precondition of properly nulled leading non-bits
		return *this;
	}

	// conversion operators
	explicit operator unsigned char()      const noexcept { return to_unsigned_integer<unsigned char>(); }
	explicit operator unsigned short()     const noexcept { return to_unsigned_integer<unsigned short>(); }
	explicit operator unsigned int()       const noexcept { return to_unsigned_integer<unsigned int>(); }
	explicit operator unsigned long()      const noexcept { return to_unsigned_integer<unsigned long>(); }
	explicit operator unsigned long long() const noexcept { return to_unsigned_integer<unsigned long long>(); }
	explicit operator signed char()        const noexcept { return to_integer<signed char>(); }
	explicit operator short()              const noexcept { return to_integer<short>(); }
	explicit operator int()                const noexcept { return to_integer<int>(); }
	explicit operator long()               const noexcept { return to_integer<long>(); }
	explicit operator long long()          const noexcept { return to_integer<long long>(); }
	explicit operator float()              const noexcept { return to_real<float>(); }
	explicit operator double()             const noexcept { return to_real<double>(); }
#if LONG_DOUBLE_SUPPORT
	explicit operator long double()        const noexcept { return to_real<long double>(); }
#endif

	// arithmetic operators
	constexpr integer& operator+=(const integer& rhs) {
		if constexpr (NumberType == NaturalNumber) {
			// NaNN propagates: 0 + x would otherwise give x. A sum that wraps to all zeros is NaNN too.
			if (iszero()) return *this;
			if (rhs.iszero()) { clear(); return *this; }
		}
		if constexpr (nrBlocks == 1) {
			_block[0] = static_cast<bt>(_block[0] + rhs.block(0));
			// null any leading bits that fall outside of nbits
			_block[MSU] = static_cast<bt>(MSU_MASK & _block[MSU]);
		}
		else if constexpr (bitsInBlock == 64) {
			// uint64_t limbs: addcarry uses platform intrinsics (not constexpr on MSVC).
			// Dispatch to a portable carry path in constant-evaluated context.
			integer<nbits, BlockType, NumberType> sum;
			if (std::is_constant_evaluated()) {
				uint64_t carry = 0;
				for (unsigned i = 0; i < nrBlocks; ++i) {
					uint64_t a = _block[i];
					uint64_t b = rhs._block[i];
					uint64_t s1 = a + carry;
					uint64_t c1 = (s1 < a) ? 1ull : 0ull;
					uint64_t r  = s1 + b;
					uint64_t c2 = (r < s1) ? 1ull : 0ull;
					sum._block[i] = r;
					carry = c1 + c2;
				}
			}
			else {
				uint64_t carry = 0;
				for (unsigned i = 0; i < nrBlocks; ++i) {
					sum._block[i] = addcarry(_block[i], rhs._block[i], carry, carry);
				}
			}
			// enforce precondition for fast comparison by properly nulling bits that are outside of nbits
			sum._block[MSU] = static_cast<bt>(MSU_MASK & sum._block[MSU]);
			*this = sum;
		}
		else {
			// Multi-limb path for bt = uint8_t/uint16_t/uint32_t.
			// Index-based loop (constexpr-friendly; pointer arithmetic on stack
			// arrays is forbidden in constexpr).
			integer<nbits, BlockType, NumberType> sum;
			std::uint64_t carry = 0;
			for (unsigned i = 0; i < nrBlocks; ++i) {
				carry += static_cast<std::uint64_t>(_block[i]) + static_cast<std::uint64_t>(rhs._block[i]);
				sum._block[i] = static_cast<bt>(carry);
				carry >>= bitsInBlock;
			}
			// enforce precondition for fast comparison by properly nulling bits that are outside of nbits
			sum._block[MSU] = static_cast<bt>(MSU_MASK & sum._block[MSU]);
	#if INTEGER_THROW_ARITHMETIC_EXCEPTION
			// TODO: what is the real overflow condition?
			// it is not carry == 1 as  say 1 + -1 sets the carry but is 0
		//		if (carry) throw integer_overflow();
	#endif
			*this = sum;
		}
		return *this;
	}
	constexpr integer& operator-=(const integer& rhs) {
		if constexpr (NumberType == WholeNumber || NumberType == NaturalNumber) {
			// Both modes are unsigned-domain. A NaturalNumber difference below 1, or a NaNN operand,
			// is NaNN (#2137), always. The WholeNumber precondition (result >= 0) is checked only
			// when INTEGER_THROW_ARITHMETIC_EXCEPTION is on -- matching operator/= and convert_*.
			//
			// Under THROW=0 (the default) the magnitude subtractor runs
			// unconditionally. This is necessary because internal algorithms
			// (long division at line 1598/1632, decimal conversion via the
			// quotient/remainder loop) call -= with operands that may be
			// equal or that may produce an out-of-domain modular result;
			// throwing in those paths would break printing and division.
			// Out-of-domain user code under THROW=0 gets defined modular
			// wraparound, the same convention IntegerNumber uses.
			if constexpr (NumberType == NaturalNumber) {
				// a NaNN operand, or a difference outside {1, 2, ...}, is NaNN; it never throws (USER, #2137)
				if (iszero() || rhs.iszero() || !(rhs < *this)) { clear(); return *this; }
			}
#if INTEGER_THROW_ARITHMETIC_EXCEPTION
			if constexpr (NumberType == WholeNumber) {
				if (*this < rhs) throw integer_wholenumber_cannot_be_negative{};
			}
#endif
			// Magnitude subtraction with limb-wise borrow propagation.
			// constexpr-safe: only bt-typed integer arithmetic.
			//
			// Borrow-out logic per limb:
			//   incoming borrow == 0: borrow-out iff a < b
			//   incoming borrow == 1: borrow-out iff a <= b  (a - b - 1 wraps when a == b too)
			// This formulation works uniformly for bt = uint8/16/32/64 without
			// overflow concerns from widening b + borrow at the largest limb size.
			unsigned borrow = 0;
			for (unsigned i = 0; i < nrBlocks; ++i) {
				bt a = _block[i];
				bt b = rhs._block[i];
				bt diff = static_cast<bt>(a - b - borrow);
				borrow = (borrow == 0) ? (a < b ? 1u : 0u)
				                       : (a <= b ? 1u : 0u);
				_block[i] = diff;
			}
			// Clear bits above nbits in the most significant unit.
			_block[MSU] = static_cast<bt>(_block[MSU] & MSU_MASK);
		}
		else {
			integer twos(rhs);
			operator+=(twos.twosComplement());
		}
		return *this;
	}
	constexpr integer& operator*=(const integer& rhs) {
		if constexpr (NumberType == IntegerNumberType::IntegerNumber) {
			if constexpr (nrBlocks == 1) {
				// in 64 bits: uint16_t limbs promote to int, and 65535 * 65535 overflows it (#2149)
				_block[0] = static_cast<bt>(static_cast<std::uint64_t>(_block[0]) * static_cast<std::uint64_t>(rhs.block(0)));
			}
			else if constexpr (bitsInBlock == 64) {
				// uint64_t limbs: mul128/addcarry use platform intrinsics that are
				// not constexpr on MSVC. In constant-evaluated context, fall back
				// to a portable double-loop using the index-loop formulation
				// (same as the bt < 64 branch below). At runtime we keep the
				// intrinsic path for performance.
				integer<nbits + 1, BlockType, NumberType> base(*this);
				integer<nbits + 1, BlockType, NumberType> multiplicant(rhs);
				bool resultIsNeg = (base.isneg() ^ multiplicant.isneg());
				if (base.isneg()) {
					base.twosComplement();
				}
				if (multiplicant.isneg()) {
					multiplicant.twosComplement();
				}
				clear();
				if (std::is_constant_evaluated()) {
					// Constexpr-safe 64x64 -> 128 mul + carry propagation. Uses
					// __int128 on gcc/clang (where it is constexpr-friendly).
					// On MSVC (no __int128), constexpr eval of integer<N, uint64_t>
					// is unsupported -- callers can use uint32_t limbs there.
#if defined(__SIZEOF_INT128__)
					for (unsigned i = 0; i < nrBlocks; ++i) {
						uint128_t carry = 0;
						for (unsigned j = 0; j < nrBlocks; ++j) {
							if (i + j < nrBlocks) {
								uint128_t product = static_cast<uint128_t>(base.block(i)) * multiplicant.block(j);
								uint128_t sum = product + _block[i + j] + carry;
								_block[i + j] = static_cast<bt>(sum);
								carry = sum >> 64;
							}
						}
					}
#else
					// MSVC fallback (or any platform without __int128): truncating
					// fallback. Documented limitation: uint64-limb integer<>
					// constexpr arithmetic loses high-half of partial products.
					for (unsigned i = 0; i < static_cast<unsigned>(nrBlocks); ++i) {
						std::uint64_t segment(0);
						for (unsigned j = 0; j < static_cast<unsigned>(nrBlocks); ++j) {
							segment += static_cast<std::uint64_t>(base.block(i)) * static_cast<std::uint64_t>(multiplicant.block(j));
							if (i + j < static_cast<unsigned>(nrBlocks)) {
								segment += _block[i + j];
								_block[i + j] = static_cast<bt>(segment);
								segment = 0;
							}
						}
					}
#endif
				}
				else {
					for (unsigned i = 0; i < nrBlocks; ++i) {
						uint64_t carry = 0;
						for (unsigned j = 0; j < nrBlocks; ++j) {
							if (i + j < nrBlocks) {
								uint64_t lo, hi;
								mul128(base.block(i), multiplicant.block(j), lo, hi);
								// accumulate: _block[i+j] += lo + carry
								// two separate additions, matching blockbinary: keeps a
								// multi-bit carry out of addcarry's carry_in slot
								uint64_t c1 = 0;
								uint64_t sum = addcarry(_block[i + j], lo, 0, c1);
								uint64_t c2 = 0;
								sum = addcarry(sum, carry, 0, c2);
								_block[i + j] = sum;
								carry = hi + c1 + c2;
							}
						}
					}
				}
				if (resultIsNeg) twosComplement();
			}
			else {
				// is there a better way than upconverting to deal with maxneg in a 2's complement encoding?
				integer<nbits + 1, BlockType, NumberType> base(*this);
				integer<nbits + 1, BlockType, NumberType> multiplicant(rhs);
				bool resultIsNeg = (base.isneg() ^ multiplicant.isneg());
				if (base.isneg()) {
					base.twosComplement();
				}
				if (multiplicant.isneg()) {
					multiplicant.twosComplement();
				}
				clear();
				if constexpr (nrBlocks <= 16) {
					// a fixed trip count, which the compilers unroll
					for (unsigned i = 0; i < static_cast<unsigned>(nrBlocks); ++i) {
						std::uint64_t segment(0);
						for (unsigned j = 0; j < static_cast<unsigned>(nrBlocks); ++j) {
							segment += static_cast<std::uint64_t>(base.block(i)) * static_cast<std::uint64_t>(multiplicant.block(j));

							if (i + j < static_cast<unsigned>(nrBlocks)) {
								segment += _block[i + j];
								_block[i + j] = static_cast<bt>(segment);
								segment >>= bitsInBlock;
							}
						}
					}
				}
				else {
					// a row of a zero limb adds nothing, and a row ends at the multiplicand's last
					// nonzero limb, or the width, and then ripples its carry: the cost follows the
					// operands' sizes, not the width, which a wide integer holding a small value
					// would otherwise pay for (#1819: the decimal converter runs at up to 32768 bits,
					// in constant evaluation too)
					unsigned used = static_cast<unsigned>(nrBlocks);
					while (used > 0 && multiplicant.block(used - 1) == 0) --used;
					for (unsigned i = 0; i < static_cast<unsigned>(nrBlocks); ++i) {
						const std::uint64_t limb = static_cast<std::uint64_t>(base.block(i));
						if (limb == 0) continue;
						const unsigned row = static_cast<unsigned>(nrBlocks) - i;
						const unsigned last = (used < row) ? used : row;
						std::uint64_t segment(0);
						unsigned j = 0;
						for (; j < last; ++j) {
							segment += limb * static_cast<std::uint64_t>(multiplicant.block(j));
							segment += _block[i + j];
							_block[i + j] = static_cast<bt>(segment);
							segment >>= bitsInBlock;
						}
						for (; segment != 0 && j < row; ++j) {
							segment += _block[i + j];
							_block[i + j] = static_cast<bt>(segment);
							segment >>= bitsInBlock;
						}
					}
				}
				if (resultIsNeg) twosComplement();
			}
		}
		else {  // whole and natural numbers are closed under multiplication (modulo)
			if constexpr (nrBlocks == 1) {
				// in 64 bits: uint16_t limbs promote to int, and 65535 * 65535 overflows it (#2149)
				_block[0] = static_cast<bt>(static_cast<std::uint64_t>(_block[0]) * static_cast<std::uint64_t>(rhs.block(0)));
			}
			else if constexpr (bitsInBlock == 64) {
				// Same is_constant_evaluated dispatch as the IntegerNumber branch
				// above to keep mul128/addcarry intrinsics out of constexpr context.
				integer<nbits, BlockType, NumberType> base(*this), multiplicant(rhs);
				clear();
				if (std::is_constant_evaluated()) {
					// Same __int128 carry propagation as the IntegerNumber branch above
#if defined(__SIZEOF_INT128__)
					for (unsigned i = 0; i < nrBlocks; ++i) {
						uint128_t carry = 0;
						for (unsigned j = 0; j < nrBlocks; ++j) {
							if (i + j < nrBlocks) {
								uint128_t product = static_cast<uint128_t>(base.block(i)) * multiplicant.block(j);
								uint128_t sum = product + _block[i + j] + carry;
								_block[i + j] = static_cast<bt>(sum);
								carry = sum >> 64;
							}
						}
					}
#else
					for (unsigned i = 0; i < static_cast<unsigned>(nrBlocks); ++i) {
						std::uint64_t segment(0);
						for (unsigned j = 0; j < static_cast<unsigned>(nrBlocks); ++j) {
							segment += static_cast<std::uint64_t>(base.block(i)) * static_cast<std::uint64_t>(multiplicant.block(j));
							if (i + j < static_cast<unsigned>(nrBlocks)) {
								segment += _block[i + j];
								_block[i + j] = static_cast<bt>(segment);
								segment = 0;
							}
						}
					}
#endif
				}
				else {
					for (unsigned i = 0; i < nrBlocks; ++i) {
						uint64_t carry = 0;
						for (unsigned j = 0; j < nrBlocks; ++j) {
							if (i + j < nrBlocks) {
								uint64_t lo, hi;
								mul128(base.block(i), multiplicant.block(j), lo, hi);
								// accumulate: _block[i+j] += lo + carry
								// two separate additions, matching blockbinary: keeps a
								// multi-bit carry out of addcarry's carry_in slot
								uint64_t c1 = 0;
								uint64_t sum = addcarry(_block[i + j], lo, 0, c1);
								uint64_t c2 = 0;
								sum = addcarry(sum, carry, 0, c2);
								_block[i + j] = sum;
								carry = hi + c1 + c2;
							}
						}
					}
				}
			}
			else {
				integer<nbits, BlockType, NumberType> base(*this), multiplicant(rhs);
				clear();
				for (unsigned i = 0; i < static_cast<unsigned>(nrBlocks); ++i) {
					std::uint64_t segment(0);
					for (unsigned j = 0; j < static_cast<unsigned>(nrBlocks); ++j) {
						segment += static_cast<std::uint64_t>(base.block(i)) * static_cast<std::uint64_t>(multiplicant.block(j));

						if (i + j < static_cast<unsigned>(nrBlocks)) {
							segment += _block[i + j];
							_block[i + j] = static_cast<bt>(segment);
							segment >>= bitsInBlock;
						}
					}
				}
			}
		}
		// null any leading bits that fall outside of nbits
		_block[MSU] = static_cast<bt>(MSU_MASK & _block[MSU]);
		return *this;
	}
	constexpr integer& operator*=(const BlockType& scale) noexcept {
		if constexpr (bitsInBlock == 64) {
			// uint64_t limbs: same mul128/addcarry dispatch as operator*=
			if (std::is_constant_evaluated()) {
#if defined(__SIZEOF_INT128__)
				uint128_t carry = 0;
				for (unsigned i = 0; i < nrBlocks; ++i) {
					uint128_t product = static_cast<uint128_t>(_block[i]) * scale + carry;
					_block[i] = static_cast<BlockType>(product);
					carry = product >> 64;
				}
#else
				// 64 x 64 -> 128 on 32-bit halves: the carry used to be dropped (#2131)
				std::uint64_t carry = 0;
				const std::uint64_t b0 = static_cast<std::uint64_t>(scale) & 0xFFFF'FFFFull, b1 = static_cast<std::uint64_t>(scale) >> 32;
				for (unsigned i = 0; i < nrBlocks; ++i) {
					const std::uint64_t a = static_cast<std::uint64_t>(_block[i]);
					const std::uint64_t a0 = a & 0xFFFF'FFFFull, a1 = a >> 32;
					const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
					const std::uint64_t mid = (p00 >> 32) + (p01 & 0xFFFF'FFFFull) + (p10 & 0xFFFF'FFFFull);
					std::uint64_t lo = (p00 & 0xFFFF'FFFFull) | (mid << 32);
					std::uint64_t hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
					lo += carry;
					if (lo < carry) ++hi;
					_block[i] = static_cast<BlockType>(lo);
					carry = hi;
				}
#endif
			}
			else {
				uint64_t carry = 0;
				for (unsigned i = 0; i < nrBlocks; ++i) {
					uint64_t lo, hi;
					mul128(_block[i], static_cast<uint64_t>(scale), lo, hi);
					uint64_t c1 = 0;
					_block[i] = addcarry(lo, carry, uint64_t(0), c1);
					carry = hi + c1;
				}
			}
		}
		else {
			std::uint64_t scaleFactor(scale), segment(0);
			for (unsigned i = 0; i < nrBlocks; ++i) {
				segment += static_cast<std::uint64_t>(_block[i]) * scaleFactor;
				_block[i] = static_cast<BlockType>(segment);
				segment >>= bitsInBlock;
			}
		}
		_block[MSU] &= MSU_MASK;   // the product's bits past nbits are not part of the value (#2131)
		return *this;
	}
	constexpr integer& operator/=(const integer& rhs) {
		if constexpr (NumberType == NaturalNumber) {
			// a NaNN divisor is not a zero divisor: NaNN, not a division by zero (USER, #2137). A NaNN
			// dividend gives 0 / x = 0, NaNN; a quotient of 0 is NaNN by its encoding.
			if (rhs.iszero() || iszero()) { clear(); return *this; }
		}
		if constexpr (EXACT_FIT && 1 == nrBlocks) {
			if (rhs._block[0] == 0) {
#if INTEGER_THROW_DIVIDE_BY_ZERO
				throw integer_divide_by_zero{};
#else
				// opted out of the exception: the native divide below would be UB (and
				// ill-formed in constant evaluation), so the quotient is 0
				clear();
				return *this;
#endif // INTEGER_THROW_DIVIDE_BY_ZERO
			}
			if constexpr (NumberType != IntegerNumberType::IntegerNumber) {
				_block[0] = static_cast<bt>(_block[0] / rhs._block[0]);  // unsigned: no sign bit to extend
			}
			else if (rhs._block[0] == ALL_ONES) {
				// x / -1 is -x. For maxneg that overflows the native signed type, a hardware trap
				// with 32- and 64-bit limbs, while two's complement wraps it to itself.
				_block[0] = static_cast<bt>(bt(0) - _block[0]);
			}
			else if constexpr (sizeof(BlockType) == 1) {
				_block[0] = static_cast<bt>(std::int8_t(_block[0]) / std::int8_t(rhs._block[0]));
			}
			else if constexpr (sizeof(BlockType) == 2) {
				_block[0] = static_cast<bt>(std::int16_t(_block[0]) / std::int16_t(rhs._block[0]));
			}
			else if constexpr (sizeof(BlockType) == 4) {
				_block[0] = static_cast<bt>(std::int32_t(_block[0]) / std::int32_t(rhs._block[0]));
			}
			else if constexpr (sizeof(BlockType) == 8) {
				_block[0] = static_cast<bt>(std::int64_t(_block[0]) / std::int64_t(rhs._block[0]));		
			}
			_block[0] = static_cast<bt>(MSU_MASK & _block[0]);
		}
		else {
			idiv_t<nbits, BlockType, NumberType> divresult = idiv<nbits, BlockType, NumberType>(*this, rhs);
			*this = divresult.quot;   // a NaturalNumber quotient of 0 is NaNN by its encoding
		}
		return *this;
	}
	constexpr integer& operator%=(const integer& rhs) {
		if constexpr (NumberType == NaturalNumber) {
			// as for /=: a NaNN divisor or dividend gives NaNN, and a remainder of 0 is NaNN
			if (rhs.iszero() || iszero()) { clear(); return *this; }
		}
		if constexpr (nbits == (sizeof(BlockType) * 8)) {
			if (rhs._block[0] == 0) {
#if INTEGER_THROW_DIVIDE_BY_ZERO
				throw integer_divide_by_zero{};
#else
				// opted out of the exception: the native modulo below would be UB (and
				// ill-formed in constant evaluation), so the remainder is 0
				clear();
				return *this;
#endif // INTEGER_THROW_DIVIDE_BY_ZERO
			}
			if constexpr (NumberType != IntegerNumberType::IntegerNumber) {
				_block[0] = static_cast<bt>(_block[0] % rhs._block[0]);  // unsigned: no sign bit to extend
			}
			else if (rhs._block[0] == ALL_ONES) {
				// x % -1 is 0; computing it natively traps for maxneg with 32- and 64-bit limbs
				_block[0] = 0;
			}
			else if constexpr (sizeof(BlockType) == 1) {
				_block[0] = static_cast<bt>(std::int8_t(_block[0]) % std::int8_t(rhs._block[0]));
			}
			else if constexpr (sizeof(BlockType) == 2) {
				_block[0] = static_cast<bt>(std::int16_t(_block[0]) % std::int16_t(rhs._block[0]));
			}
			else if constexpr (sizeof(BlockType) == 4) {
				_block[0] = static_cast<bt>(std::int32_t(_block[0]) % std::int32_t(rhs._block[0]));
			}
			else if constexpr (sizeof(BlockType) == 8) {
				_block[0] = static_cast<bt>(std::int64_t(_block[0]) % std::int64_t(rhs._block[0]));
			}
			_block[0] = static_cast<bt>(MSU_MASK & _block[0]);
		}
		else {
			idiv_t<nbits, BlockType, NumberType> divresult = idiv<nbits, BlockType, NumberType>(*this, rhs);
			*this = divresult.rem;
		}

		return *this;
	}

	// arithmetic shift right operator
	constexpr integer& operator<<=(int bitsToShift) {
		if (bitsToShift == 0) return *this;
		if (bitsToShift < 0) return operator>>=(-bitsToShift);
		if (bitsToShift > static_cast<int>(nbits)) {
			setzero();
			return *this;
		}
		if (bitsToShift >= static_cast<int>(bitsInBlock)) {
			int blockShift = bitsToShift / static_cast<int>(bitsInBlock);
			for (int i = static_cast<int>(MSU); i >= blockShift; --i) {
				_block[i] = bt(_block[i - blockShift]);
			}
			for (int i = blockShift - 1; i >= 0; --i) {
				_block[i] = bt(0);
			}
			// adjust the shift
			bitsToShift -= static_cast<int>(static_cast<unsigned>(blockShift) * bitsInBlock);
			if (bitsToShift == 0) {
				_block[MSU] &= MSU_MASK;
				return *this;
			}
		}
		if constexpr (MSU > 0) {
			// construct the mask for the upper bits in the block that needs to move to the higher word
			// bitsToShift is > 0 here (guarded above); the shared helper also states the
			// mask truncation explicitly (bit_high_mask, #1261) and the cast removes the
			// unsigned/int mixing in the index arithmetic (#1283).
			bt mask = bit_high_mask<bt>(static_cast<unsigned>(bitsToShift), bitsInBlock);
			for (unsigned i = MSU; i > 0; --i) {
				_block[i] <<= bitsToShift;
				// mix in the bits from the right
				bt bits = bt(mask & _block[i - 1]);
				_block[i] |= (bits >> (bitsInBlock - static_cast<unsigned>(bitsToShift)));
			}
		}
		_block[0] <<= bitsToShift;	
		_block[MSU] &= MSU_MASK; // null any leading bits that fall outside of nbits
		return *this;
	}
	constexpr integer& operator>>=(int bitsToShift) {
		if (bitsToShift == 0) return *this;
		if (bitsToShift < 0) return operator<<=(-bitsToShift);
		if (bitsToShift >= static_cast<int>(nbits)) {
			// an arithmetic shift: every bit becomes the sign, -1 for a negative value (#2131)
			const bool negative = sign();
			setzero();
			if (negative) flip();
			return *this;
		}
		bool signext = sign();
		unsigned blockShift = 0;
		if (bitsToShift >= static_cast<int>(bitsInBlock)) {
			blockShift = static_cast<unsigned>(bitsToShift) / bitsInBlock;
			if (MSU >= blockShift) {
				// shift by blocks
				for (unsigned i = 0; i <= MSU - blockShift; ++i) {
					_block[i] = bt(_block[i + blockShift]);
				}
			}
			// adjust the shift
			bitsToShift -= static_cast<int>(blockShift * bitsInBlock);
			if (bitsToShift == 0) {
				// fix up the leading zeros if we have a negative number
				if (signext) {
					// bitsToShift is guaranteed to be less than nbits
					bitsToShift += static_cast<int>(blockShift * bitsInBlock);
					for (unsigned i = nbits - static_cast<unsigned>(bitsToShift); i < nbits; ++i) {
						setbit(i);
					}
				}
				else {
					// clean up the blocks we have shifted clean
					bitsToShift += static_cast<int>(blockShift * bitsInBlock);
					for (unsigned i = nbits - static_cast<unsigned>(bitsToShift); i < nbits; ++i) {
						setbit(i, false);
					}
				}
				return *this;
			}
		}
		if constexpr (MSU > 0) {
			bt mask = ALL_ONES;
			// mask for the lower bits in the block that need to move to the lower word
			mask >>= (bitsInBlock - static_cast<unsigned>(bitsToShift));
			// TODO: can this be improved? we should not have to work on the upper
			// blocks in case we block shifted
			for (unsigned i = 0; i < MSU; ++i) {
				_block[i] >>= bitsToShift;
				// mix in the bits from the left
				bt bits = bt(mask & _block[i + 1]);
				_block[i] |= (bits << (bitsInBlock - static_cast<unsigned>(bitsToShift)));
			}
		}
		_block[MSU] >>= bitsToShift;

		// fix up the leading zeros if we have a negative number
		if (signext) {
			// bitsToShift is guaranteed to be less than nbits
			bitsToShift += static_cast<int>(blockShift * bitsInBlock);
			for (unsigned i = nbits - static_cast<unsigned>(bitsToShift); i < nbits; ++i) {
				setbit(i);
			}
		}
		else {
			// clean up the blocks we have shifted clean
			bitsToShift += static_cast<int>(blockShift * bitsInBlock);
			for (unsigned i = nbits - static_cast<unsigned>(bitsToShift); i < nbits; ++i) {
				setbit(i, false);
			}
		}

		// enforce precondition for fast comparison by properly nulling bits that are outside of nbits
		_block[MSU] &= MSU_MASK;
		return *this;
	}
	constexpr integer& logicShiftRight(int shift) {
		if (shift == 0) return *this;
		if (shift < 0) {
			return operator<<=(-shift);
		}
		if (nbits <= unsigned(shift)) {
			clear();
			return *this;
		}
		// by limbs: the bits above nbits are zero, so the vacated top fills with zeros (#2131)
		const unsigned blockShift = static_cast<unsigned>(shift) / bitsInBlock;
		const unsigned bitShift   = static_cast<unsigned>(shift) % bitsInBlock;
		for (unsigned i = 0; i < nrBlocks; ++i) {
			const unsigned src = i + blockShift;
			const std::uint64_t lo = (src < nrBlocks) ? static_cast<std::uint64_t>(_block[src]) : 0u;
			const std::uint64_t hi = (src + 1 < nrBlocks) ? static_cast<std::uint64_t>(_block[src + 1]) : 0u;
			std::uint64_t v = lo >> bitShift;
			if (bitShift != 0) v |= (hi << (bitsInBlock - bitShift));
			_block[i] = static_cast<bt>(v);
		}
		_block[MSU] &= MSU_MASK;
		return *this;
	}
	constexpr integer& operator&=(const integer& rhs) {
		for (unsigned i = 0; i < nrBlocks; ++i) {
			_block[i] &= rhs._block[i];
		}
		_block[MSU] &= MSU_MASK;
		return *this;
	}
	constexpr integer& operator|=(const integer& rhs) {
		if constexpr (NumberType == NaturalNumber) {
			if (iszero() || rhs.iszero()) { clear(); return *this; }   // NaNN propagates
		}
		for (unsigned i = 0; i < nrBlocks; ++i) {
			_block[i] |= rhs._block[i];
		}
		_block[MSU] &= MSU_MASK;
		return *this;
	}
	constexpr integer& operator^=(const integer& rhs) {
		if constexpr (NumberType == NaturalNumber) {
			if (iszero() || rhs.iszero()) { clear(); return *this; }   // NaNN propagates; x ^ x is NaNN
		}
		for (unsigned i = 0; i < nrBlocks; ++i) {
			_block[i] ^= rhs._block[i];
		}
		_block[MSU] &= MSU_MASK;
		return *this;
	}

	// compound assignment with a native integer operand: a literal 0 is the zero encoding, which for a
	// NaturalNumber is NaNN and propagates (USER, #2137: n += 0 is NaNN); it used to go through the
	// domain-checked conversion, which threw inside noexcept code (#2131). Any other value converts as
	// the implicit conversion did. *= used to bind a literal to its BlockType overload, which truncated
	// it to one limb (300 -> 44 for uint8_t limbs, #2149); the BlockType overload still takes an
	// argument of exactly BlockType, which is a single limb by construction.
	template<typename IntType, std::enable_if_t<std::is_integral_v<IntType> && !std::is_same_v<IntType, bool>, int> = 0>
	constexpr integer& operator+=(IntType rhs) { return *this += native_operand(rhs); }
	template<typename IntType, std::enable_if_t<std::is_integral_v<IntType> && !std::is_same_v<IntType, bool>, int> = 0>
	constexpr integer& operator-=(IntType rhs) { return *this -= native_operand(rhs); }
	template<typename IntType, std::enable_if_t<std::is_integral_v<IntType> && !std::is_same_v<IntType, bool>, int> = 0>
	constexpr integer& operator*=(IntType rhs) {
		// a factor that fits one limb takes the linear limb-by-scalar loop; a wider or negative one
		// takes the full multiply. A 0 is the zero encoding either way (NaNN for a NaturalNumber).
		bool fitsLimb = true;
		if constexpr (std::is_signed_v<IntType>) fitsLimb = (rhs >= IntType(0));
		if (fitsLimb && static_cast<std::make_unsigned_t<IntType>>(rhs) <= std::numeric_limits<BlockType>::max()) {
			return *this *= static_cast<BlockType>(rhs);
		}
		return *this *= native_operand(rhs);
	}
	template<typename IntType, std::enable_if_t<std::is_integral_v<IntType> && !std::is_same_v<IntType, bool>, int> = 0>
	constexpr integer& operator/=(IntType rhs) { return *this /= native_operand(rhs); }
	template<typename IntType, std::enable_if_t<std::is_integral_v<IntType> && !std::is_same_v<IntType, bool>, int> = 0>
	constexpr integer& operator%=(IntType rhs) { return *this %= native_operand(rhs); }
	template<typename IntType, std::enable_if_t<std::is_integral_v<IntType> && !std::is_same_v<IntType, bool>, int> = 0>
	constexpr integer& operator|=(IntType rhs) { return *this |= native_operand(rhs); }
	template<typename IntType, std::enable_if_t<std::is_integral_v<IntType> && !std::is_same_v<IntType, bool>, int> = 0>
	constexpr integer& operator^=(IntType rhs) { return *this ^= native_operand(rhs); }

	// modifiers
	constexpr void clear() noexcept { 
		bt* p = _block;
		if constexpr (0 == nrBlocks) {
			return;
		}
		else if constexpr (1 == nrBlocks) {
			*p = bt(0);
		}
		else if constexpr (2 == nrBlocks) {
			*p++ = bt(0);
			*p = bt(0);
		}
		else if constexpr (3 == nrBlocks) {
			*p++ = bt(0);
			*p++ = bt(0);
			*p   = bt(0);
		}
		else if constexpr (4 == nrBlocks) {
			*p++ = bt(0);
			*p++ = bt(0);
			*p++ = bt(0);
			*p   = bt(0);
		}
		else {
			for (unsigned i = 0; i < nrBlocks; ++i) {
				*p++ = bt(0);
			}
		}
	}
	constexpr void setzero() noexcept { clear(); }
	constexpr integer& maxpos() noexcept {
		clear();
		setbit(nbits - 1ull, true);
		flip();
		return *this;
	}
	constexpr integer& minpos() noexcept {
		clear();
		setbit(0, true);
		return *this;
	}
	constexpr integer& zero() noexcept {
		clear();
		return *this;
	}
	constexpr integer& minneg() noexcept {
		clear();
		flip();
		return *this;
	}
	constexpr integer& maxneg() noexcept {
		clear();
		setbit(nbits - 1ull, true);
		return *this;
	}
	constexpr void setbit(unsigned i, bool v = true) noexcept {
		unsigned blockIndex = i / bitsInBlock;
		if (i < nbits && blockIndex < nrBlocks) {   // a padding bit past nbits is never written
			bt block = _block[blockIndex];
			bt null = bit_clear_mask<bt>(i, bitsInBlock);
			bt bit = bt(v ? 1 : 0);
			bt mask = bt(bit << (i % bitsInBlock));
			_block[blockIndex] = bt((block & null) | mask);
		}
		// nop if out of bounds
	}
	constexpr void setbyte(unsigned byteIndex, uint8_t data) {
		uint8_t mask = 0x1u;
		unsigned start = byteIndex * 8;
		unsigned end = start + 8;
		for (unsigned i = start; i < end; ++i) {
			setbit(i, static_cast<bool>(mask & data));
			mask <<= 1;
		}
	}
	constexpr void setblock(unsigned i, bt value) noexcept {
		if (i < nrBlocks) _block[i] = (i == MSU) ? static_cast<bt>(value & MSU_MASK) : value;   // no padding bits
	}
	// use un-interpreted raw bits to set the bits of the integer
	constexpr integer& setbits(uint64_t raw_bits) noexcept {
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
	integer& assign(const std::string& txt) noexcept {
		clear();   // parse() writes only on success: a failed parse leaves 0, not indeterminate blocks (#2131)
		if (!parse(txt, *this)) {
			std::fprintf(stderr, "Unable to parse: %s\n", txt.c_str());
		}
		// enforce precondition for fast comparison by properly nulling bits that are outside of nbits
		_block[MSU] = static_cast<BlockType>(MSU_MASK & _block[MSU]);
		return *this;
	}
	// pure bit copy of source integer, no sign extension
	template<unsigned src_nbits>
	constexpr void bitcopy(const integer<src_nbits, BlockType, NumberType>& src) noexcept {
		// no need to clear as we are going to overwrite all blocks
		for (unsigned i = 0; i < nrBlocks; ++i) { // use nrBlocks of receiver even when src is smaller, src.block() will return 0 for blocks it doesn't have, nulling the receiver's blocks
			_block[i] = src.block(i);
		}
		_block[MSU] &= MSU_MASK; // assert precondition of properly nulled leading non-bits
	}
	// in-place one's complement
	constexpr integer& flip() {
		for (unsigned i = 0; i < nrBlocks; ++i) {
			_block[i] = static_cast<bt>(~_block[i]);
		}
		_block[MSU] = static_cast<bt>(_block[MSU] & MSU_MASK); // assert precondition of properly nulled leading non-bits
		return *this;
	}
	// in-place 2's complement
	// a raw bit-level operation, never domain checked: for a NaturalNumber all ones flips to the 0
	// encoding, and the public ++ would keep that as NaNN (#2137), so the limbs are incremented here
	constexpr integer& twosComplement() {
		flip();
		for (unsigned i = 0; i < nrBlocks; ++i) {
			_block[i] = static_cast<bt>(_block[i] + bt(1));
			if (_block[i] != bt(0)) break;  // no carry into the next limb
		}
		_block[MSU] = static_cast<bt>(_block[MSU] & MSU_MASK);
		return *this;
	}

	// selectors
	// a NaturalNumber's NaNN, Not a Natural Number: the all-zeros encoding, which no natural number
	// uses (#2137). For a NaturalNumber iszero() is that same encoding test; the other kinds have no NaN.
	constexpr bool isnan() const noexcept {
		if constexpr (NumberType == NaturalNumber) return iszero();
		else return false;
	}
	constexpr bool iszero() const noexcept {
		for (unsigned i = 0; i < nrBlocks; ++i) {
			if (_block[i] != 0) return false;
		}
		return true;
	}
	// from the sign bit: these used to build integer(0) and compare (#2131)
	constexpr bool ispos()  const noexcept { if constexpr (NumberType == IntegerNumberType::IntegerNumber) return !sign() && !iszero(); else return true; }
	constexpr bool isneg()  const noexcept { if constexpr (NumberType == IntegerNumberType::IntegerNumber) return sign(); else return false; }
	constexpr bool isone()  const noexcept {
		for (unsigned i = 0; i < nrBlocks; ++i) {
			if (i == 0) {
				if (_block[0] != BlockType(1u)) return false;
			}
			else {
				if (_block[i] != BlockType(0u)) return false;
			}
		}
		return true;
	}
	constexpr bool isodd()  const noexcept  { return bool(_block[0] & 0x01); }
	constexpr bool iseven() const noexcept { return !isodd(); }
	// only IntegerNumber has a sign bit: for WholeNumber and NaturalNumber the MSB is a
	// data bit, so they are never negative, as isneg() already reports
	constexpr bool sign()   const noexcept {
		if constexpr (NumberType == IntegerNumberType::IntegerNumber) return at(nbits - 1); else return false;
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
	constexpr bool test(unsigned i)  const noexcept { return at(i); }
	constexpr bt   block(unsigned i) const noexcept { if (i < nrBlocks) return _block[i]; else return bt(0u); }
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
	// normalize: decompose integer value into a blocktriple<nbits-1, REP> for quire accumulation
	template<typename TargetBlockType = BlockType>
	constexpr void normalize(blocktriple<nbits - 1, BlockTripleOperator::REP, TargetBlockType>& tgt) const {
		if (iszero()) { tgt.setzero(); return; }
		tgt.setzero();
		tgt.setnormal();
		const bool negative = sign();  // always false for WholeNumber/NaturalNumber
		tgt.setsign(negative);
		// get magnitude
		integer mag = negative ? -(*this) : *this;
		signed msb = findMsb(mag);
		tgt.setscale(msb);  // integer: scale = position of MSB
		// copy magnitude bits into significand
		constexpr unsigned f = nbits - 1;
		tgt.setbit(f);  // hidden bit
		for (signed i = msb - 1; i >= 0 && (msb - 1 - i) < static_cast<signed>(f); --i) {
			tgt.setbit(static_cast<unsigned>(f - 1 - (msb - 1 - i)), mag.at(static_cast<unsigned>(i)));
		}
	}

	// operators
	// reduce returns the ratio and remainder of a and b in *this and r
	void reduce(const integer& a, const integer& b, integer& r) {
		if (b.iszero()) {
			if constexpr (NumberType == IntegerNumberType::NaturalNumber) {
				// a NaNN divisor gives NaNN, as operator/ and operator% do, not a division by zero (#2137)
				clear();
				r.clear();
				return;
			}
#if INTEGER_THROW_DIVIDE_BY_ZERO
			throw integer_divide_by_zero{};
#else
			// opted out of the exception: quotient and remainder are 0
			clear();
			r.clear();
			return;
#endif // INTEGER_THROW_DIVIDE_BY_ZERO
		}

		if (a.iszero()) {
			clear();
			r.clear();
			return;
		}
		if constexpr (nrBlocks == 1) { // completely reduce this to native div and rem
			BlockType _a = a._block[0];
			BlockType _b = b._block[0];
			if constexpr (NumberType == IntegerNumber) {
				bool sign_a = _a & SIGN_BIT_MASK;
				bool sign_b = _b & SIGN_BIT_MASK;
				if constexpr (8 == bitsInBlock) {
					std::int8_t a0 = (sign_a ? SIGN_EXTENTION_BITS | _a : _a);
					std::int8_t b0 = (sign_b ? SIGN_EXTENTION_BITS | _b : _b);
					*this = static_cast<BlockType>(a0 / b0);
					r = static_cast<BlockType>(a0 % b0);
				}
				else if constexpr (16 == bitsInBlock) {
					std::int16_t a0 = (sign_a ? SIGN_EXTENTION_BITS | _a : _a);
					std::int16_t b0 = (sign_b ? SIGN_EXTENTION_BITS | _b : _b);
					*this = static_cast<BlockType>(a0 / b0);
					r = static_cast<BlockType>(a0 % b0);
				}
				else if constexpr (32 == bitsInBlock) {
					std::int32_t a0 = (sign_a ? SIGN_EXTENTION_BITS | _a : _a);
					std::int32_t b0 = (sign_b ? SIGN_EXTENTION_BITS | _b : _b);
					*this = static_cast<BlockType>(a0 / b0);
					r = static_cast<BlockType>(a0 % b0);
				}
				else {
					std::int64_t a0 = (sign_a ? SIGN_EXTENTION_BITS | _a : _a);
					std::int64_t b0 = (sign_b ? SIGN_EXTENTION_BITS | _b : _b);
					*this = static_cast<BlockType>(a0 / b0);
					r = static_cast<BlockType>(a0 % b0);
				}
			}
			else {
				*this = static_cast<BlockType>(_a / _b);
				r = static_cast<BlockType>(_a % _b);
			}
		}
		else {
			// Several blocks: the same long division as / and % (idiv, on limb::divide). This
			// used to be a block-digit Knuth division of its own that was wrong for every
			// divisor wider than one block, and could trap: it normalized by the leading zeros
			// of the signed divisor rather than its magnitude, shifted a block by its full width
			// when no normalization was needed, and assumed 32-bit blocks (#1750). The result is
			// formed before it is stored, so r or *this may alias a or b.
			const idiv_t<nbits, BlockType, NumberType> divresult = idiv<nbits, BlockType, NumberType>(a, b);
			*this = divresult.quot;
			r = divresult.rem;
		}
	}
	// signed integer conversion
	// The domain checks come before the target is cleared: a rejected value that throws leaves the
	// target as it was. Without exceptions a rejected value gives 0, as before.
	template<typename SignedInt>
	constexpr integer& convert_signed(SignedInt rhs) {
	// A NaturalNumber maps 0 and negative values to NaNN (USER, #2137), and never throws.
#if INTEGER_THROW_ARITHMETIC_EXCEPTION
		if constexpr (NumberType == WholeNumber) {
			if (rhs < 0) throw integer_wholenumber_cannot_be_negative();
		}
#endif
		clear();
		if (0 == rhs) return *this;
		if constexpr (NumberType != IntegerNumber) {
			if (rhs < 0) return *this;
		}

		int64_t v = rhs;
		for (unsigned i = 0; i < nbits && v != 0; ++i) {
			if ((v & 1) != 0) setbit(i);   // low-bit test; & with signed 1 avoids int64->uint64
			v >>= 1;
		}
		if constexpr (nbits > 64) {
			if (rhs < 0) {	// sign extend if negative
				for (unsigned i = 64; i < nbits; ++i) {
					setbit(i);
				}
			}
		}
		return *this;
	}
	// unsigned integer conversion
	template<typename UnsignedInt>
	constexpr integer& convert_unsigned(UnsignedInt rhs) {
		clear();
		if (0 == rhs) return *this;   // a NaturalNumber 0 is NaNN
		uint64_t v = rhs;
		constexpr unsigned argbits = sizeof(rhs);
		unsigned upper = (nbits <= _nbits ? nbits : argbits);
		for (unsigned i = 0; i < upper; ++i) {
			if (v & 0x1ull) setbit(i);
			v >>= 1;
		}
		return *this;
	}
	// native IEEE-754 conversion, at every width (#2131): a finite value truncates toward zero,
	// exactly; past the range, infinity included, it saturates to [-max, max] for an IntegerNumber,
	// [0, max - 1] for a WholeNumber and [1, max] for a NaturalNumber; a NaN gives the integer NaR,
	// min() for an IntegerNumber, max() for a WholeNumber, and NaNN for a NaturalNumber, which also
	// takes a negative value or one that truncates to 0 (#2137). That is the #2104 rule the real types follow
	// when they cast to a native integer (shared/integer_cast.hpp). It used to go through
	// static_cast<long long>: integer<128>(1e30) was -9.22e18, and NaN or inf were UB.
	// The significand is read 32 bits at a time, so any width works (binary128 and double-double
	// long double too), and frexp/ldexp are used only at run time: a constant evaluation scales by
	// exact multiplications instead, so constexpr integer<16> v(1.0) stays a constant expression.
	template<typename Real>
	constexpr integer& convert_ieee(Real rhs) noexcept {
		constexpr bool isSigned = (NumberType == IntegerNumberType::IntegerNumber);
		// a WholeNumber reserves all ones for NaN (the #2104 cast rule); a NaturalNumber's NaN is NaNN,
		// the all-zeros encoding, so all ones is one of its values
		clear();
		if (rhs != rhs) {   // NaN: the integer NaR
			if constexpr (isSigned) setbit(nbits - 1);       // 100...0
			else if constexpr (NumberType == WholeNumber) flip();   // 111...1
			return *this;                                     // NaturalNumber: NaNN
		}
		const bool negative = rhs < Real(0);
		auto saturate = [&]() {                              // the magnitude cap, with the sign
			clear();
			flip();                                          // all ones
			if constexpr (isSigned) setbit(nbits - 1, false);  // 011...1 = max
			else if constexpr (NumberType == WholeNumber) setbit(0, false);   // 111...0 = max - 1
			// NaturalNumber: 111...1 = max
			if (negative) twosComplement();                  // -max
		};
		// below the domain of an unsigned kind, a negative value or one that truncates to 0: a
		// WholeNumber clamps to 0, and a NaturalNumber gives NaNN, the all-zeros encoding (#2137)
		auto domainMinimum = [&]() { clear(); };
		if (negative && !isSigned) { domainMinimum(); return *this; }
		const Real a = negative ? -rhs : rhs;
		if (!(a < std::numeric_limits<Real>::infinity())) { saturate(); return *this; }   // infinity
		if (a < Real(1)) { domainMinimum(); return *this; }   // truncates to 0
		if constexpr (std::numeric_limits<Real>::digits == 106) {
			// an IBM double-double long double: truncate hi + lo from its two doubles, exactly
			const double hi = static_cast<double>(rhs);
			const double lo = static_cast<double>(rhs - static_cast<Real>(hi));
			// far past the range: hi alone decides, before any integer arithmetic can wrap
			constexpr int capBitsDD = isSigned ? static_cast<int>(nbits) - 1 : static_cast<int>(nbits);
			// (a bound of 2^1024 or more holds every finite hi, and would overflow to compute)
			if constexpr (capBitsDD + 1 < std::numeric_limits<double>::max_exponent) {
				if (!(std::fabs(hi) < std::ldexp(1.0, capBitsDD + 1))) { saturate(); return *this; }
			}
			// signed, whatever the destination kind: the correction t can be negative or zero, and
			// only the combined value is subject to the destination's range and domain
			using Wide = integer<nbits + 3, bt, IntegerNumber>;  // holds |hi| < 2^(nbits+1) plus lo's part
			Wide wide;
			if (std::fabs(hi) < 4503599627370496.0) {          // |value| < 2^52: the native truncation is exact
				wide = static_cast<long long>(rhs);
			}
			else {
				// hi is an integer; trunc(hi + lo) = hi + trunc(lo), less one where lo's fraction
				// points back across zero against the value's sign
				double t = std::trunc(lo);
				if (hi > 0.0 && lo < t) t -= 1.0;
				if (hi < 0.0 && lo > t) t += 1.0;
				wide = Wide(hi);
				wide += Wide(t);
			}
			// the range rule on the exact value
			Wide top;
			top.clear();
			top.setbit(isSigned ? nbits - 1 : nbits);          // 2^(nbits-1), or 2^nbits
			Wide mag = wide;
			if (mag.isneg()) mag = -mag;
			if constexpr (isSigned || NumberType == NaturalNumber) { if (!(mag < top)) { saturate(); return *this; } }
			else {
				Wide one(1);
				if (!(mag < top - one)) { saturate(); return *this; }
			}
			clear();
			for (unsigned i = 0; i < nbits; ++i) setbit(i, wide.at(i));
			return *this;
		}
		// a = m * 2^e, m in [1, 2)
		int e = 0;
		if (std::is_constant_evaluated()) {
			Real m = a;
			while (m >= Real(4294967296.0)) { m /= Real(4294967296.0); e += 32; }
			while (m >= Real(2)) { m /= Real(2); ++e; }
		}
		else {
			(void)std::frexp(a, &e);
			--e;
		}
		// a >= 2^(nbits-1) does not fit a signed magnitude, a >= 2^nbits an unsigned one
		constexpr int capBits = isSigned ? static_cast<int>(nbits) - 1 : static_cast<int>(nbits);
		if (e >= capBits) { saturate(); return *this; }
		// floor(a), 32 bits at a time from the top: scale = a / 2^(32 (chunks - 1)) is in [1, 2^32)
		const int chunks = e / 32 + 1;
		Real scale = a;
		if (std::is_constant_evaluated()) {
			for (int c = 1; c < chunks; ++c) scale /= Real(4294967296.0);   // exact: a power of two
		}
		else {
			scale = std::ldexp(a, -32 * (chunks - 1));
		}
		for (int c = 0; c < chunks; ++c) {
			const std::uint64_t digit = static_cast<std::uint64_t>(scale);   // < 2^32: truncation is floor
			*this <<= 32;
			for (unsigned i = 0; i < 32 && i < nbits; ++i) if ((digit >> i) & 1u) setbit(i);
			scale = (scale - static_cast<Real>(digit)) * Real(4294967296.0);   // exact
		}
		if constexpr (!isSigned) {
			// 2^nbits - 1 itself is past the unsigned cap of max() - 1
			integer allOnes;
			allOnes.clear();
			allOnes.flip();
			if (*this == allOnes) { saturate(); return *this; }
		}
		if (negative) twosComplement();
		return *this;
	}

	// show the binary encodings of the limbs
	//
	// Built with std::string rather than std::stringstream so the arithmetic core
	// does not pull <sstream>/<iomanip> (#1334).
	//
	// BEHAVIOUR CHANGE: this used to call to_binary(_block[i], sizeof(BlockType)*8, true)
	// against the signature to_binary(number, bNibbleMarker = true, nbits = 0). The
	// bit width landed in the nibble-marker slot and `true` landed in nbits, so every
	// limb printed as a single bit: integer<32,uint8_t>(0xA5B6C7D8).showLimbs() gave
	// "0b1 0b0 0b1 0b0" instead of "0b1010'0101 0b1011'0110 0b1100'0111 0b1101'1000".
	// Now emits the full limb. Debug output only -- no arithmetic depends on it.
	std::string showLimbs() const {
		using Integer = sw::universal::integer<nbits, BlockType, NumberType>;
		std::string str;
		unsigned i = Integer::MSU;
		while (i > 0) {
			str += limb_to_binary(_block[i]);
			str += ' ';
			--i;
		}
		str += limb_to_binary(_block[0]);
		return str;
	}
	// show the values of the limbs as a radix-BlockType number
	std::string showLimbValues() const {
		using Integer = sw::universal::integer<nbits, BlockType, NumberType>;
		std::string str;
		unsigned i = Integer::MSU;
		while (i > 0) {
			str += limb_to_decimal(_block[i]);
			str += ", ";
			--i;
		}
		str += limb_to_decimal(_block[0]);
		return str;
	}

protected:
	// HELPER methods

	// "0b" + the limb's bits, nibble-separated -- the shape to_binary() produces for
	// a native integer, without the <sstream> dependency that header carries.
	static std::string limb_to_binary(BlockType v) {
		constexpr int limbBits = static_cast<int>(sizeof(BlockType) * 8);
		std::string b("0b");
		for (int i = limbBits - 1; i >= 0; --i) {
			b += ((static_cast<std::uint64_t>(v) >> i) & 1ull) ? '1' : '0';
			if (i > 0 && (i % 4) == 0) b += '\'';
		}
		return b;
	}
	// the limb's value, right-aligned in a field of 5 -- what std::setw(5) produced.
	static std::string limb_to_decimal(BlockType v) {
		std::string d = std::to_string(static_cast<unsigned long long>(v));
		while (d.size() < 5u) d.insert(d.begin(), ' ');
		return d;
	}

	// to_integer converts to native signed integer
	// TODO: enable_if this for integral types only
	template<typename TargetInt>
	TargetInt to_integer() const noexcept {
		TargetInt v{ 0 };
		if constexpr (NumberType == IntegerNumberType::NaturalNumber) {
			if (iszero()) return std::numeric_limits<TargetInt>::min();   // NaNN: the integer NaR (#2104, #2137)
		}
		if (iszero()) return v;

		constexpr unsigned sizeoftarget   = 8 * sizeof(TargetInt);
		constexpr unsigned upperTargetBlock = (sizeoftarget - 1ul) / bitsInBlock;
		unsigned upperBlock = static_cast<unsigned>(std::min(MSU, upperTargetBlock));
		if constexpr (NumberType == IntegerNumberType::IntegerNumber) {
			for (unsigned b = 0; b <= upperBlock; ++b) {
				std::uint64_t data = _block[b];
				v |= (data << (b * bitsInBlock));
			}
			unsigned upper = nbits;
			if (sign() && upper < sizeoftarget) { // sign extend
				uint64_t mask = (1ull << upper);
				for (unsigned i = upper; i < sizeoftarget; ++i) {
					v |= mask;
					mask <<= 1;
				}
			}
		}
		else {
			for (unsigned b = 0; b <= upperBlock; ++b) {
				std::uint64_t data = _block[b];
				v |= (data << (b * bitsInBlock));
			}
		}

		return v;
	}

	// to_unsigned_integer converts to native unsigned integer
    // TODO: enable_if this for integral types only
	// modular, as C++ converts a signed value to an unsigned type: the value modulo 2^bits, so a
	// negative IntegerNumber sign-extends: (unsigned)integer<8>(-1) is 0xFFFFFFFF, not 255 (#2131)
	template<typename TargetInt>
	TargetInt to_unsigned_integer() const noexcept {
		TargetInt v{ 0 };
		if constexpr (NumberType == IntegerNumberType::NaturalNumber) {
			if (iszero()) return std::numeric_limits<TargetInt>::max();   // NaNN: the unsigned NaR (#2104, #2137)
		}
		if (iszero()) return v;

		constexpr unsigned sizeoftarget = 8 * sizeof(TargetInt);
		constexpr unsigned upperTargetBlock = (sizeoftarget - 1ul) / bitsInBlock;
		unsigned upperBlock = std::min(MSU, upperTargetBlock);
		for (unsigned b = 0; b <= upperBlock; ++b) {
			std::uint64_t data = _block[b];
			v |= static_cast<TargetInt>(data << (b * bitsInBlock));
		}
		if constexpr (NumberType == IntegerNumberType::IntegerNumber) {
			if (sign() && nbits < sizeoftarget) {
				for (unsigned i = nbits; i < sizeoftarget; ++i) v |= static_cast<TargetInt>(TargetInt(1) << i);
			}
		}
		return v;
	}

	// to a native float, correctly rounded (#2131): the magnitude's top P = digits(Real) bits as hi,
	// the next P - 1 bits with the rest folded in as a sticky bit as lo, each accumulated in Real
	// exactly (any P: binary128 and double-double long double too), and hi + lo rounds once (round
	// to odd at 2P - 1 bits, then one rounding). Summing the bits from the bottom rounded at every
	// add, so integer<128>(2^106 + 2^53 + 1) gave 8.1129638414606682e31, not 2^106 + 2^54. ldexp
	// is used only at run time; a constant evaluation scales by exact multiplications.
	template<typename Real>
	constexpr Real to_real() const noexcept {
		if constexpr (NumberType == IntegerNumberType::NaturalNumber) {
			if (iszero()) return std::numeric_limits<Real>::quiet_NaN();   // NaNN is not a number (#2137)
		}
		if (iszero()) return Real(0);
		constexpr int P = std::numeric_limits<Real>::digits;
		if constexpr (P == 106) {
			// an IBM double-double long double is the sum of two doubles, not a fixed-precision
			// format: hi is the correctly rounded double and lo the correctly rounded double of the
			// exact remainder, so sparse bits such as those of 2^250 + 1 survive. Their sum is exact
			// in the format; the platform may normalize a midpoint pair to the other hi, with the
			// same value.
			const double hi = to_real<double>();
			if (hi == std::numeric_limits<double>::infinity() || hi == -std::numeric_limits<double>::infinity()) {
				return static_cast<Real>(hi);   // past double's range: the residual is meaningless
			}
			// the residual in a signed integer: it may be negative or zero for any kind
			using Signed = integer<nbits + 2, bt, IntegerNumber>;
			Signed rest;
			rest.clear();
			for (unsigned i = 0; i < nbits; ++i) rest.setbit(i, at(i));
			if constexpr (NumberType == IntegerNumber) {
				if (isneg()) { rest.setbit(nbits); rest.setbit(nbits + 1); }   // sign extend
			}
			rest -= Signed(hi);
			const double lo = rest.template to_real<double>();
			return static_cast<Real>(hi) + static_cast<Real>(lo);
		}
		// the magnitude, one bit wider so that maxneg negates
		integer<nbits + 1, bt, NumberType> m{ *this };
		const bool negative = isneg();
		if (negative) m = -m;
		int msb = -1;
		for (int i = static_cast<int>(nbits); i >= 0; --i) if (m.at(static_cast<unsigned>(i))) { msb = i; break; }
		// bits [from, from + count) of m as an exact Real; bits below 0 read as 0
		auto field = [&](int from, int count) {
			Real v(0);
			for (int k = count - 1; k >= 0; --k) {
				const int b = from + k;
				v = v * Real(2) + ((b >= 0 && m.at(static_cast<unsigned>(b))) ? Real(1) : Real(0));
			}
			return v;
		};
		// v * 2^k, exact
		auto scaled = [](Real v, int k) {
			if (!std::is_constant_evaluated()) return std::ldexp(v, k);
			for (; k > 0; --k) v *= Real(2);
			for (; k < 0; ++k) v /= Real(2);
			return v;
		};
		Real r(0);
		if (msb < P) {
			r = field(0, msb + 1);                      // exact
		}
		else {
			const int hiLow = msb - P + 1;              // the lowest bit of hi
			const Real hi = field(hiLow, P);
			const int loLow = hiLow - (P - 1);
			Real lo = field(loLow, P - 1);
			bool sticky = false;
			for (int b = loLow - 1; b >= 0 && !sticky; --b) sticky = m.at(static_cast<unsigned>(b));
			if (sticky && !m.at(static_cast<unsigned>(loLow))) lo += Real(1);   // round to odd: set the last bit
			r = scaled(hi, hiLow) + scaled(lo, loLow);
		}
		return negative ? -r : r;
	}

private:
	// a native operand: 0 as the zero encoding, anything else through the checked conversion. The
	// conversion goes through assignment, not the noexcept constructor, so a domain exception (a
	// negative operand of a WholeNumber, with INTEGER_THROW_ARITHMETIC_EXCEPTION) reaches the caller
	// instead of calling std::terminate (#2149)
	template<typename IntType>
	static constexpr integer native_operand(IntType v) {
		integer r;
		r.clear();
		if (v != 0) r = v;
		return r;
	}
	// every width and kind reaches another's protected conversions (to_real of a wider signed residual)
	template<unsigned, typename, IntegerNumberType> friend class integer;
	bt _block[nrBlocks];

	// convert
	template<unsigned nnbits, typename BBlockType, IntegerNumberType NNumberType>
	friend std::string convert_to_decimal_string(const integer<nnbits, BBlockType, NNumberType>& value);

	// integer - integer logic comparisons
	template<unsigned nnbits, typename BBlockType, IntegerNumberType NNumberType>
	friend constexpr bool operator==(const integer<nnbits, BBlockType, NNumberType>& lhs, const integer<nnbits, BBlockType, NNumberType>& rhs);

	// find the most significant bit set
	template<unsigned nnbits, typename BBlockType, IntegerNumberType NNumberType>
	friend constexpr signed findMsb(const integer<nnbits, BBlockType, NNumberType>& v);
};

////////////////////////    INTEGER functions   /////////////////////////////////

template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> abs(const integer<nbits, BlockType, NumberType>& a) {
	integer<nbits, BlockType, NumberType> b(a);
	return (a.isneg() ? b.twosComplement() : b);
}

// free function to create a 1's complement copy of an integer
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> onesComplement(const integer<nbits, BlockType, NumberType>& value) {
	integer<nbits, BlockType, NumberType> ones(value);
	return ones.flip();
}
// free function to create the 2's complement of an integer
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> twosComplement(const integer<nbits, BlockType, NumberType>& value) {
	integer<nbits, BlockType, NumberType> twos(value);
	return twos.twosComplement();;
}

// findMsb takes an integer<nbits, BlockType, NumberType> reference and returns the 0-based position of the most significant bit, -1 if v == 0
// Index-based loop (constexpr-clean; pointer arithmetic on stack arrays is forbidden in constexpr).
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr signed findMsb(const integer<nbits, BlockType, NumberType>& v) {
	using IntegerT = integer<nbits, BlockType, NumberType>;
	// Access static members via the type (clang requires this in constexpr context).
	constexpr unsigned bitsInBlk = IntegerT::bitsInBlock;
	constexpr unsigned nBlks = IntegerT::nrBlocks;
	constexpr BlockType BlockMsb = BlockType(BlockType(1u) << (bitsInBlk - 1));
	signed msb = static_cast<signed>(IntegerT::nbits - 1ull); // the case for an aligned MSB
	constexpr unsigned rem = nbits % bitsInBlk;

	// little-endian: most significant block is at index nBlks - 1
	unsigned blockIdx = nBlks - 1;

	// check if the blocks are aligned with the representation
	if constexpr (rem > 0) {
		// the top bits are unaligned: construct the right mask
		BlockType mask = BlockType(BlockType(1u) << (rem - 1u));
		while (mask != 0) {
			if (v._block[blockIdx] & mask) return msb;
			--msb;
			mask >>= 1;
		}
		if (msb < 0) return msb;
		if (blockIdx == 0) return msb;
		--blockIdx;
	}
	// invariant: msb is now aligned with the blocks
	while (true) {
		if (v._block[blockIdx] != 0) {
			BlockType mask = BlockMsb;
			while (mask != 0) {
				if (v._block[blockIdx] & mask) return msb;
				--msb;
				mask >>= 1;
			}
		}
		else {
			msb -= static_cast<signed>(bitsInBlk);
		}
		if (blockIdx == 0) break;
		--blockIdx;
	}
	return msb; // == -1 if no significant bit found
}

////////////////////////    INTEGER operators   /////////////////////////////////

// remainder returns a mod b in c
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
void remainder(integer<nbits, BlockType, NumberType>& c, const integer<nbits, BlockType, NumberType>& a, const integer<nbits, BlockType, NumberType>& b) {
	if (b.iszero()) {
		if constexpr (NumberType == IntegerNumberType::NaturalNumber) {
			// a NaNN divisor gives NaNN, as operator/ and operator% do, not a division by zero (#2137)
			c.clear();
			return;
		}
#if INTEGER_THROW_DIVIDE_BY_ZERO
		throw integer_divide_by_zero{};
#else
		// opted out of the exception: the remainder is 0
		c.clear();
		return;
#endif // INTEGER_THROW_DIVIDE_BY_ZERO
	}
	idiv_t<nbits, BlockType, NumberType> divresult = idiv<nbits, BlockType, NumberType>(a, b);
	c = divresult.rem;
}

// q = a / b and r = a % b for two non-negative integers, by long division a 32-bit word at a
// time (limb::divide, Knuth's Algorithm D). It replaced a shift-and-subtract loop that did a
// full-width compare, subtract and shift for every quotient bit (#1744). b must be nonzero.
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr void divide_magnitudes(const integer<nbits, BlockType, NumberType>& a, const integer<nbits, BlockType, NumberType>& b,
                                 integer<nbits, BlockType, NumberType>& q, integer<nbits, BlockType, NumberType>& r) noexcept {
	using Integer = integer<nbits, BlockType, NumberType>;
	constexpr unsigned L  = (nbits + 31u) / 32u;
	constexpr unsigned NB = Integer::nrBlocks;
	std::uint32_t u[L]{}, v[L]{}, ql[L + 1]{}, rl[L]{}, un[L + 1]{}, vn[L]{};
	limb::gather<BlockType>([&a](unsigned i) { return a.block(i); }, NB, u, L);
	limb::gather<BlockType>([&b](unsigned i) { return b.block(i); }, NB, v, L);
	std::size_t m = L;
	while (m > 1 && u[m - 1] == 0) --m;
	std::size_t n = L;
	while (n > 1 && v[n - 1] == 0) --n;
	limb::divide(u, m, v, n, ql, rl, un, vn);
	q.clear();
	r.clear();
	limb::scatter<BlockType>(ql, L, [&q](unsigned i, BlockType x) { q.setblock(i, x); }, NB);
	limb::scatter<BlockType>(rl, L, [&r](unsigned i, BlockType x) { r.setblock(i, x); }, NB);
}

// divide integer<nbits, BlockType, NumberType> a and b and return result argument
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr idiv_t<nbits, BlockType, NumberType> idiv(const integer<nbits, BlockType, NumberType>& _a, const integer<nbits, BlockType, NumberType>& _b) {
	if (_b.iszero()) {
		if constexpr (NumberType == IntegerNumberType::NaturalNumber) {
			// a NaNN divisor gives NaNN, as operator/ and operator% do, not a division by zero (#2137)
			idiv_t<nbits, BlockType, NumberType> nann;
			nann.quot.clear();
			nann.rem.clear();
			return nann;
		}
#if INTEGER_THROW_DIVIDE_BY_ZERO
		throw integer_divide_by_zero{};
#else
		// opted out of the exception: the long division below must not run, so quotient and
		// remainder are 0. Set them explicitly: integer is trivially constructible, so a
		// default-constructed idiv_t holds indeterminate limbs.
		idiv_t<nbits, BlockType, NumberType> zeroed;
		zeroed.quot.clear();
		zeroed.rem.clear();
		return zeroed;
#endif // INTEGER_THROW_DIVIDE_BY_ZERO
	}

	idiv_t<nbits, BlockType, NumberType> divresult;
	divresult.rem.clear();
	divresult.quot.clear();

	// generate the absolute values to do long division
	if constexpr (NumberType == IntegerNumberType::IntegerNumber) {
		using Integer = integer<nbits+1, BlockType, NumberType>;
		// 2's complement special case -max requires an signed int that is 1 bit bigger to represent abs()
		bool a_negative = _a.sign();
		bool b_negative = _b.sign();
		bool result_negative = (a_negative ^ b_negative);
		Integer a; a.bitcopy(a_negative ? -_a : _a);
		Integer b; b.bitcopy(b_negative ? -_b : _b);

		if (a < b) {
			divresult.quot.clear(); // a / b = 0
			divresult.rem = _a; // a % b = a when a / b = 0
			return divresult;
		}
		// divide the magnitudes; their quotient is below 2^nbits (maxneg / -1 gives 2^(nbits-1),
		// which wraps to maxneg as it always has), so the low nbits hold all of it
		Integer accumulator, quotient;
		divide_magnitudes(a, b, quotient, accumulator);
		divresult.quot.clear();
		for (unsigned i = 0; i < integer<nbits, BlockType, NumberType>::nrBlocks; ++i) divresult.quot.setblock(i, quotient.block(i));
		if (result_negative) {  // take 2's complement
			divresult.quot.flip();
			divresult.quot += 1;
		}
		if (_a.isneg()) {
			divresult.rem = -accumulator;
		}
		else {
			divresult.rem = accumulator;
		}
	}
	else {
		if (_a < _b) {
			divresult.rem = _a; // a % b = a when a / b = 0
			return divresult; // a / b = 0 when b > a
		}
		using Integer = integer<nbits, BlockType, NumberType>;
		Integer accumulator;
		divide_magnitudes(_a, _b, divresult.quot, accumulator);
		divresult.rem = accumulator;
	}

	return divresult;
}

/// stream operators

// read an integer ASCII format and make a binary integer out of it
//
// Accepted syntax (Phase B1 of issue #835 -- shared string_parse foundation):
//
//   [+-]? ( 0[bB][01]+      |    // binary bit-pattern
//           0[oO][0-7]+     |    // octal bit-pattern
//           0[xX][0-9A-F']+ |    // hex bit-pattern (apostrophe allowed as digit separator)
//           [0-9]+          )    // decimal integer
//
// Notes vs. the historical regex-based parser:
//   - Octal now requires the explicit 0o/0O prefix (the previous code accepted
//     C-style leading-zero octal but the conversion path was a `// TODO` that
//     always returned false, so no real behavior change).
//   - Binary 0b/0B is newly supported.
//   - Decimal accepts a single optional leading +/- (the previous regex
//     accepted multiple sign chars; functional difference is nil).
//
// All scanning is delegated to the constexpr primitives in
// `<universal/utility/string_parse.hpp>`; the parser itself uses only
// `integer`'s own arithmetic.
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
bool parse(const std::string& number, integer<nbits, BlockType, NumberType>& value) {
	namespace sp = sw::universal::string_parse;
	// A NaturalNumber accumulates in a WholeNumber twin: NaNN, its all-zeros encoding, propagates
	// through + and would swallow the first digit (#2137). The other kinds accumulate in themselves.
	constexpr IntegerNumberType AccType = (NumberType == IntegerNumberType::NaturalNumber) ? IntegerNumberType::WholeNumber : NumberType;
	using Int = integer<nbits, BlockType, AccType>;

	// Build into a local temporary and only commit to `value` on a fully
	// successful parse. This keeps malformed input from leaving the caller's
	// object in a partially-mutated state.
	Int tmp;
	tmp.clear();

	std::string_view s{number};
	if constexpr (NumberType == IntegerNumberType::NaturalNumber) {
		if (s == "NaNN" || s == "nann") { value.clear(); return true; }   // the text operator<< writes
	}

	// Strip leading sign (if any).
	auto sg = sp::scan_sign(s);
	const bool negative = sg.negative;
	s = sg.rest;
	if (s.empty()) return false;

	// Detect base prefix; no prefix -> decimal.
	auto pfx = sp::scan_prefix(s);
	std::string_view body = pfx.body;
	if (body.empty()) return false;

	// Track whether any real digit was consumed so payloads of only separators
	// (e.g. "0x'") are rejected rather than silently yielding zero.
	bool digit_found = false;

	switch (pfx.base) {
	case sp::number_base::binary: {
		// MSB-first: shift the accumulator left by 1 per character, OR in the bit.
		for (char c : body) {
			if (!sp::is_binary_digit(c)) return false;
			tmp <<= 1;
			if (c == '1') tmp.setbit(0, true);
			digit_found = true;
		}
		if (!digit_found) return false;
		break;
	}
	case sp::number_base::octal: {
		// MSB-first: shift by 3, OR in the 3-bit digit.
		for (char c : body) {
			if (!sp::is_octal_digit(c)) return false;
			tmp <<= 3;
			unsigned digit = static_cast<unsigned>(c - '0');
			for (unsigned b = 0; b < 3; ++b) {
				if ((digit >> b) & 1u) tmp.setbit(b, true);
			}
			digit_found = true;
		}
		if (!digit_found) return false;
		break;
	}
	case sp::number_base::hex: {
		// MSB-first: shift by 4, OR in the nibble. Apostrophe is a separator.
		for (char c : body) {
			if (c == '\'') continue;
			if (!sp::is_hex_digit(c)) return false;
			tmp <<= 4;
			unsigned digit = sp::hex_digit_value(c);
			for (unsigned b = 0; b < 4; ++b) {
				if ((digit >> b) & 1u) tmp.setbit(b, true);
			}
			digit_found = true;
		}
		if (!digit_found) return false;
		break;
	}
	case sp::number_base::decimal: {
		// MSB-first: multiply accumulator by 10, add digit. is_decimal_digit
		// gates the loop body so digit_found tracking is redundant here, but
		// kept for symmetry.
		Int ten{10};
		for (char c : body) {
			if (!sp::is_decimal_digit(c)) return false;
			tmp *= ten;
			if (c != '0') {   // a zero digit adds nothing
				Int digit{static_cast<unsigned>(c - '0')};
				tmp += digit;
			}
			digit_found = true;
		}
		if (!digit_found) return false;
		break;
	}
	default:
		return false;
	}

	// the domain applies to the completed value. A NaturalNumber {1, 2, ...} maps 0 and a negative
	// value to NaNN, as its conversions do (#2137); a WholeNumber has no negative value (negating the
	// magnitude would wrap it modulo 2^nbits), and rejects one
	if constexpr (NumberType == IntegerNumberType::NaturalNumber) {
		value.clear();
		if (tmp.iszero() || negative) return true;   // NaNN
		for (unsigned i = 0; i < Int::nrBlocks; ++i) value.setblock(i, tmp.block(i));
		return true;
	}
	if constexpr (NumberType == IntegerNumberType::WholeNumber) {
		// "-0" is 0, but "-256" at 8 bits also accumulates to 0 modulo 2^nbits: decide from the digits
		bool nonzeroDigit = false;
		for (char c : body) {
			if (c != '0' && c != '\'' && c != '_') { nonzeroDigit = true; break; }
		}
		if (negative && nonzeroDigit) return false;
	}
	if constexpr (NumberType != IntegerNumberType::NaturalNumber) {   // a NaturalNumber returned above
		if (negative) tmp = -tmp;
		value = tmp;
	}
	return true;
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// integer - integer binary logic operators

// equal: precondition is that the storage is properly nulled in all arithmetic paths
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline bool operator==(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	for (unsigned i = 0; i < lhs.nrBlocks; ++i) {
		if (lhs._block[i] != rhs._block[i]) return false;
	}
	return true;
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline bool operator!=(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return !operator==(lhs, rhs);
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline bool operator< (const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	if constexpr (NumberType == WholeNumber || NumberType == NaturalNumber) {
		for (int i = static_cast<int>(lhs.nrBlocks) - 1; i >= 0; --i) {
			if (lhs.block(static_cast<unsigned>(i)) == rhs.block(static_cast<unsigned>(i))) continue;
			// the most significant block that differs decides
			return lhs.block(static_cast<unsigned>(i)) < rhs.block(static_cast<unsigned>(i));
		}
		return false;
	}
	else {
		bool lhs_is_negative = lhs.sign();
		bool rhs_is_negative = rhs.sign();
		if (lhs_is_negative && !rhs_is_negative) return true;
		if (rhs_is_negative && !lhs_is_negative) return false;
		// arguments have the same sign
		integer<nbits, BlockType, NumberType> diff;
#if INTEGER_THROW_ARITHMETIC_EXCEPTION
		// we need to catch and ignore the exception
		try {
			diff = (lhs - rhs);
		}
		catch (const integer_overflow& e) {
			// all good as the arithmetic is modulo
			const char* p = e.what();
			if (p) --p;
		}
#else 
		diff = (lhs - rhs);
#endif
		return diff.sign();
	}
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline bool operator> (const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator< (rhs, lhs);
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline bool operator<=(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return !operator> (lhs, rhs);
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline bool operator>=(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return !operator< (lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// a native literal as an operand of the integer type, for the comparisons: its two's complement bits at
// nbits, as the integer conversion gives them, but without that conversion's domain check, so a
// WholeNumber or NaturalNumber compares with 0 or a negative literal instead of throwing (#2131)
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType, typename IntType>
constexpr integer<nbits, BlockType, NumberType> literal_operand(IntType v) noexcept {
	const integer<nbits, BlockType, IntegerNumberType::IntegerNumber> bits(v);
	integer<nbits, BlockType, NumberType> r;
	r.clear();
	for (unsigned i = 0; i < integer<nbits, BlockType, NumberType>::nrBlocks; ++i) r.setblock(i, bits.block(i));
	return r;
}
// where a literal lies against the range of integer<nbits, ., NumberType>: -1 below every value, +1
// above every value, 0 inside the range. Out of range, literal_operand's bits are the literal modulo
// 2^nbits, which would compare as some unrelated value (#2149): a negative literal is below every
// WholeNumber and NaturalNumber, and a literal past the largest value is above every value of any kind.
template<unsigned nbits, IntegerNumberType NumberType, typename IntType>
constexpr int literal_range_side(IntType v) noexcept {
	if constexpr (std::is_enum_v<IntType>) {
		// an enum by its underlying value: enum { minusOne = -1 } is below every WholeNumber (CodeRabbit on #2208)
		return literal_range_side<nbits, NumberType>(static_cast<std::underlying_type_t<IntType>>(v));
	}
	else if constexpr (!std::is_integral_v<IntType>) {
		// a floating-point operand is compared by compare_with_real; a class type keeps literal_operand's
		// checked conversion through the constructor it selects (a cast to long long would be undefined
		// for a wrapper of 1e300, and would read an unsigned ULLONG_MAX as -1, CodeRabbit on #2208)
		if constexpr (!std::is_floating_point_v<IntType> && NumberType != IntegerNumberType::IntegerNumber) {
			// a wrapper of a negative value is below every WholeNumber and NaturalNumber: its value in a
			// signed integer wider than both the type and any native literal, where it keeps its sign
			// (CodeRabbit on #2208)
			constexpr unsigned wbits = (nbits > 64u ? nbits : 64u) + 1u;
			const integer<wbits, std::uint32_t, IntegerNumberType::IntegerNumber> w(v);
			if (w.isneg()) return -1;
		}
		return 0;
	}
	else {
		constexpr bool signedLiteral = std::is_signed_v<IntType>;
		constexpr unsigned literalBits = static_cast<unsigned>(sizeof(IntType) * 8u);
		if constexpr (NumberType == IntegerNumberType::IntegerNumber) {
			// every literal fits when the integer is at least as wide as the literal's value bits
			constexpr bool fits = signedLiteral ? (nbits >= literalBits) : (nbits > literalBits);
			if constexpr (fits) return 0;
			else {   // here nbits < 64
				constexpr long long hi = static_cast<long long>((1ull << (nbits - 1u)) - 1ull);
				if constexpr (signedLiteral) {
					constexpr long long lo = -hi - 1;
					const long long w = static_cast<long long>(v);
					return (w < lo) ? -1 : ((w > hi) ? 1 : 0);
				}
				else {
					return (static_cast<unsigned long long>(v) > static_cast<unsigned long long>(hi)) ? 1 : 0;
				}
			}
		}
		else {
			if constexpr (signedLiteral) {
				if (v < IntType(0)) return -1;
			}
			constexpr bool fits = nbits >= (signedLiteral ? literalBits - 1u : literalBits);
			if constexpr (fits) return 0;
			else {   // here nbits < 64
				constexpr unsigned long long hi = (1ull << nbits) - 1ull;
				return (static_cast<unsigned long long>(v) > hi) ? 1 : 0;
			}
		}
	}
}

// lhs against a floating-point value, exactly: -1 when lhs < v, 0 when equal, +1 when lhs > v, 2 when
// v is a NaN. The value used to be converted to the integer type, which saturates and truncates it:
// integer<8>(127) == 1e300 was true, 127 < 200.0 false, and integer<8>(100) == 100.5 true (#2202).
// A value past the type's range is above or below every value; inside it, v is split into its
// integer part, truncated toward zero, which the type holds, and a fraction, which breaks a tie.
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType, typename Real>
constexpr int compare_with_real(const integer<nbits, BlockType, NumberType>& lhs, Real v) noexcept {
	if (v != v) return 2;
	if (lhs.isnan()) return 2;   // a NaturalNumber's NaNN is unordered, as a NaN is (CodeRabbit on #2208)
	constexpr bool isSigned = (NumberType == IntegerNumberType::IntegerNumber);
	// an infinity is past every value; then the first integer past the largest stored value:
	// 2^(nbits-1) signed, 2^nbits for an unsigned kind (a WholeNumber stores all ones from an unsigned
	// value, though a cast from a floating-point value reserves it), in Real, where it may round
	if (v == std::numeric_limits<Real>::infinity()) return -1;
	if (v == -std::numeric_limits<Real>::infinity()) return 1;
	constexpr unsigned topBits = isSigned ? nbits - 1u : nbits;
	// a bound past Real's finite range is not built: no finite v reaches it, and the overflow to
	// infinity made integer<256>(1) == 1.0f not a constant expression (CodeRabbit on #2208)
	if constexpr (topBits < static_cast<unsigned>(std::numeric_limits<Real>::max_exponent)) {
		Real top(1);
		for (unsigned i = 0; i < topBits; ++i) top *= Real(2);
		if (v >= top) return -1;
		if constexpr (isSigned) { if (v < -top) return 1; }
	}
	if constexpr (!isSigned) { if (v < Real(0)) return 1; }
	// the integer part, truncated toward zero: in a signed integer one bit wider, so the top of an
	// unsigned kind's range fits, then copied in as literal_operand does
	const integer<nbits + 1u, BlockType, IntegerNumberType::IntegerNumber> wide(v);
	integer<nbits, BlockType, NumberType> t;
	t.clear();
	for (unsigned i = 0; i < integer<nbits, BlockType, NumberType>::nrBlocks; ++i) t.setblock(i, wide.block(i));
	// the fraction: below 2^63 the native truncation is exact; at and past it, a Real of at most 64
	// significand bits is an integer, and a wider one (binary128, double-double long double) is its
	// truncated part, which it holds, plus a fraction (CodeRabbit on #2208)
	const Real bound = Real(9223372036854775808.0);   // 2^63
	Real whole = v;
	if (v < bound && v > -bound) whole = static_cast<Real>(static_cast<long long>(v));
	else if constexpr (std::numeric_limits<Real>::digits > 64) {
		// strip the powers of two from the magnitude, largest first: each subtraction is exact (the
		// rest is in the power's binade), what is left is the fraction, and it all stays a constant
		// expression, which integer's operator long double is not (CodeRabbit on #2208)
		Real r = (v < Real(0)) ? -v : v;
		Real p(1);
		while (p <= r / Real(2)) p *= Real(2);   // r / 2, not p * 2: that overflows near max() (CodeRabbit on #2208)
		for (; p >= Real(1); p /= Real(2)) { if (r >= p) r -= p; }
		whole = v - ((v < Real(0)) ? -r : r);
	}
	const Real frac = v - whole;
	if (lhs < t) return -1;
	if (t < lhs) return 1;
	return (frac > Real(0)) ? -1 : ((frac < Real(0)) ? 1 : 0);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// integer - literal binary logic operators
// equal: precondition is that the byte-storage is properly nulled in all arithmetic paths
// an operand the literal comparisons accept: a native floating-point value, or anything an integer is
// built from. Another number system (cfloat, fixpnt, posit) is left to the exact mixed-type comparisons
// of mixed_arithmetic.hpp; unconstrained, these templates took it and failed to compile (CodeRabbit on #2208)
template<typename IntType, unsigned nbits, typename BlockType>
concept integer_comparable_literal = std::is_floating_point_v<IntType> ||
	std::is_constructible_v<integer<nbits, BlockType, IntegerNumberType::IntegerNumber>, IntType&>;   // literal_operand builds from an lvalue
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType, typename IntType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator==(const integer<nbits, BlockType, NumberType>& lhs, IntType rhs) {
	if constexpr (std::is_floating_point_v<IntType>) return compare_with_real(lhs, rhs) == 0;
	else {
		if (literal_range_side<nbits, NumberType>(rhs) != 0) return false;
		return operator==(lhs, literal_operand<nbits, BlockType, NumberType>(rhs));
	}
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType, typename IntType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator!=(const integer<nbits, BlockType, NumberType>& lhs, IntType rhs) {
	return !operator==(lhs, rhs);
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType, typename IntType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator< (const integer<nbits, BlockType, NumberType>& lhs, IntType rhs) {
	if constexpr (std::is_floating_point_v<IntType>) return compare_with_real(lhs, rhs) == -1;
	else {
		const int side = literal_range_side<nbits, NumberType>(rhs);
		if (side != 0) return side > 0;
		return operator<(lhs, literal_operand<nbits, BlockType, NumberType>(rhs));
	}
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType, typename IntType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator> (const integer<nbits, BlockType, NumberType>& lhs, IntType rhs) {
	if constexpr (std::is_floating_point_v<IntType>) return compare_with_real(lhs, rhs) == 1;
	else {
		const int side = literal_range_side<nbits, NumberType>(rhs);
		if (side != 0) return side < 0;
		return operator< (literal_operand<nbits, BlockType, NumberType>(rhs), lhs);
	}
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType, typename IntType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator<=(const integer<nbits, BlockType, NumberType>& lhs, IntType rhs) {
	return operator< (lhs, rhs) || operator==(lhs, rhs);
}
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType, typename IntType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator>=(const integer<nbits, BlockType, NumberType>& lhs, IntType rhs) {
	return operator> (lhs, rhs) || operator==(lhs, rhs);   // not !(lhs < rhs): a NaN is unordered
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - integer binary logic operators
// precondition is that the byte-storage is properly nulled in all arithmetic paths

template<typename IntType, unsigned nbits, typename BlockType, IntegerNumberType NumberType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator==(IntType lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator==(rhs, lhs);
}
template<typename IntType, unsigned nbits, typename BlockType, IntegerNumberType NumberType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator!=(IntType lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return !operator==(lhs, rhs);
}
template<typename IntType, unsigned nbits, typename BlockType, IntegerNumberType NumberType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator< (IntType lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator>(rhs, lhs);
}
template<typename IntType, unsigned nbits, typename BlockType, IntegerNumberType NumberType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator> (IntType lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator< (rhs, lhs);
}
template<typename IntType, unsigned nbits, typename BlockType, IntegerNumberType NumberType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator<=(IntType lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator>=(rhs, lhs);
}
template<typename IntType, unsigned nbits, typename BlockType, IntegerNumberType NumberType>
	requires integer_comparable_literal<IntType, nbits, BlockType>
constexpr inline bool operator>=(IntType lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator<=(rhs, lhs);   // not !(lhs < rhs): a NaN is unordered
}

//////////////////////////////////////////////////////////////////////////////////////////////////////

template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator<<(const integer<nbits, BlockType, NumberType>& lhs, int shift) {
	integer<nbits, BlockType, NumberType> shifted(lhs);
	return (shifted <<= shift);
}

template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator>>(const integer<nbits, BlockType, NumberType>& lhs, int shift) {
	integer<nbits, BlockType, NumberType> shifted(lhs);
	return (shifted >>= shift);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// integer - integer binary arithmetic operators
// BINARY ADDITION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator+(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	integer<nbits, BlockType, NumberType> sum(lhs);
	sum += rhs;
	return sum;
}
// BINARY SUBTRACTION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator-(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	integer<nbits, BlockType, NumberType> diff(lhs);
	diff -= rhs;
	return diff;
}
// BINARY MULTIPLICATION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator*(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	integer<nbits, BlockType, NumberType> mul(lhs);
	mul *= rhs;
	return mul;
}
// BINARY DIVISION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator/(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	integer<nbits, BlockType, NumberType> ratio(lhs);
	ratio /= rhs;
	return ratio;
}
// BINARY REMAINDER
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator%(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	integer<nbits, BlockType, NumberType> ratio(lhs);
	ratio %= rhs;
	return ratio;
}
// BINARY BIT-WISE AND
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator&(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	integer<nbits, BlockType, NumberType> bitwise(lhs);
	bitwise &= rhs;
	return bitwise;
}
// BINARY BIT-WISE OR
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator|(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	integer<nbits, BlockType, NumberType> bitwise(lhs);
	bitwise |= rhs;
	return bitwise;
}
// BINARY BIT-WISE XOR
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator^(const integer<nbits, BlockType, NumberType>& lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	integer<nbits, BlockType, NumberType> bitwise(lhs);
	bitwise ^= rhs;
	return bitwise;
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// a native literal as an arithmetic operand: a 0 is the zero encoding, not the domain-checked
// conversion, so that n + 0, n - 0 and n | 0 work for a NaturalNumber and n / 0 reaches the
// divide-by-zero handling (and its opt-out); the operation itself checks the result's domain (#2131).
// Any other literal goes through the checked conversion as before.
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr integer<nbits, BlockType, NumberType> arithmetic_literal(long long v) {
	if (v == 0) {
		integer<nbits, BlockType, NumberType> zero;
		zero.clear();
		return zero;
	}
	return integer<nbits, BlockType, NumberType>(v);
}
// integer - literal binary arithmetic operators
// BINARY ADDITION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator+(const integer<nbits, BlockType, NumberType>& lhs, long long rhs) {
	return operator+(lhs, arithmetic_literal<nbits, BlockType, NumberType>(rhs));
}
// BINARY SUBTRACTION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator-(const integer<nbits, BlockType, NumberType>& lhs, long long rhs) {
	return operator-(lhs, arithmetic_literal<nbits, BlockType, NumberType>(rhs));
}
// BINARY MULTIPLICATION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator*(const integer<nbits, BlockType, NumberType>& lhs, long long rhs) {
	return operator*(lhs, arithmetic_literal<nbits, BlockType, NumberType>(rhs));
}
// BINARY DIVISION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator/(const integer<nbits, BlockType, NumberType>& lhs, long long rhs) {
	return operator/(lhs, arithmetic_literal<nbits, BlockType, NumberType>(rhs));
}
// BINARY REMAINDER
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator%(const integer<nbits, BlockType, NumberType>& lhs, long long rhs) {
	return operator%(lhs, arithmetic_literal<nbits, BlockType, NumberType>(rhs));
}
// BINARY BIT-WISE AND
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator&(const integer<nbits, BlockType, NumberType>& lhs, long long rhs) {
	return operator&(lhs, arithmetic_literal<nbits, BlockType, NumberType>(rhs));
}
// BINARY BIT-WISE OR
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator|(const integer<nbits, BlockType, NumberType>& lhs, long long rhs) {
	return operator|(lhs, arithmetic_literal<nbits, BlockType, NumberType>(rhs));
}
// BINARY BIT-WISE XOR
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator^(const integer<nbits, BlockType, NumberType>& lhs, long long rhs) {
	return operator^(lhs, arithmetic_literal<nbits, BlockType, NumberType>(rhs));
}
//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - integer binary arithmetic operators
// BINARY ADDITION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator+(long long lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator+(arithmetic_literal<nbits, BlockType, NumberType>(lhs), rhs);
}
// BINARY SUBTRACTION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator-(long long lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator-(arithmetic_literal<nbits, BlockType, NumberType>(lhs), rhs);
}
// BINARY MULTIPLICATION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator*(long long lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator*(arithmetic_literal<nbits, BlockType, NumberType>(lhs), rhs);
}
// BINARY DIVISION
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator/(long long lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator/(arithmetic_literal<nbits, BlockType, NumberType>(lhs), rhs);
}
// BINARY REMAINDER
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator%(long long lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator%(arithmetic_literal<nbits, BlockType, NumberType>(lhs), rhs);
}
// BINARY BIT-WISE AND
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator&(long long lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator&(arithmetic_literal<nbits, BlockType, NumberType>(lhs), rhs);
}
// BINARY BIT-WISE OR
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator|(long long lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator|(arithmetic_literal<nbits, BlockType, NumberType>(lhs), rhs);
}
// BINARY BIT-WISE XOR
template<unsigned nbits, typename BlockType, IntegerNumberType NumberType>
constexpr inline integer<nbits, BlockType, NumberType> operator^(long long lhs, const integer<nbits, BlockType, NumberType>& rhs) {
	return operator^(arithmetic_literal<nbits, BlockType, NumberType>(lhs), rhs);
}

}} // namespace sw::universal
