#pragma once
// einteger_impl.hpp: implementation of an adaptive precision binary integer
//
// Copyright (C) 2017-2023 Stillwater Supercomputing, Inc.
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cstdint>
#include <cstdio>    // fprintf/fputs/fwrite(stderr, ...) for the diagnostics; keeps <iostream> out of the core (#1334)
#include <string>
#include <algorithm>   // std::min in parse()
#include <vector>
#include <limits>
#include <type_traits>
#include <cmath>     // std::ldexp in convert_to_native_ieee

////////////////////////////////////////////////////////////////////////////////////////
///  BEHAVIORAL COMPILATION SWITCHES
///
/// These default here, beside the code they govern, rather than in the einteger.hpp
/// umbrella, so that a translation unit which includes core.hpp directly gets the same
/// defaults (#1334, #1436). Defining either before any einteger header still wins.

// enable/disable the ability to use literals in binary logic and arithmetic operators
#if !defined(EINTEGER_ENABLE_LITERALS)
// default is to enable them
#define EINTEGER_ENABLE_LITERALS 1
#endif
#include <universal/utility/exceptions.hpp>  // UNIVERSAL_HAS_EXCEPTIONS (#1925)
// EINTEGER_THROW_DIVIDE_BY_ZERO: a division or remainder by zero throws einteger_divide_by_zero.
// einteger has no NaN to carry the failure in the value, so it throws unless the application
// opts out, by setting this to 0 or, when this is not set, EINTEGER_THROW_ARITHMETIC_EXCEPTION
// to 0. With it off, x / 0 and x % 0 are 0 and nothing is printed (#1894). Decided before the
// default below, so that an EINTEGER_THROW_ARITHMETIC_EXCEPTION the application set is told
// apart from that default.
#if !defined(EINTEGER_THROW_DIVIDE_BY_ZERO)
#if defined(EINTEGER_THROW_ARITHMETIC_EXCEPTION)
#define EINTEGER_THROW_DIVIDE_BY_ZERO EINTEGER_THROW_ARITHMETIC_EXCEPTION
#else
// throw by default, unless the build has exceptions disabled (#1925)
#define EINTEGER_THROW_DIVIDE_BY_ZERO UNIVERSAL_HAS_EXCEPTIONS
#endif
#endif
// enable throwing specific exceptions for the other integer arithmetic errors
// left to application to enable
#if !defined(EINTEGER_THROW_ARITHMETIC_EXCEPTION)
// default is to write a diagnostic to stderr for signalling an error
#define EINTEGER_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

#include <universal/number/einteger/exceptions.hpp>
#include <universal/number/einteger/einteger_fwd.hpp>

// supporting types and functions: extractFields and ieee754_parameter only, so the
// bit-manipulation half of the native IEEE-754 support -- the umbrella brings text
#include <universal/native/ieee754_core.hpp>
// nlz(), for the Knuth division normalisation. It used to arrive through ieee754.hpp's
// native/integers.hpp, whose to_binary/to_hex carry <sstream>; this is its I/O-free half.
#include <universal/native/integer_core.hpp>

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {

// einteger is an adaptive precision integer type
template<typename BlockType = std::uint32_t>
class einteger {
public:
	using bt = BlockType;
	static constexpr unsigned bitsInBlock = sizeof(BlockType) * 8;
	static constexpr bt       ALL_ONES = bt(0xFFFF'FFFF'FFFF'FFFFull); // block type specific all 1's value
	static constexpr uint64_t BASE = uint64_t(ALL_ONES) + 1ull;
	static_assert(bitsInBlock <= 32, "BlockType must be one of [uint8_t, uint16_t, uint32_t]");

	// Partial-constexpr surface (issue #748): einteger carries a
	// std::vector<BlockType> _block member, so any non-empty digit
	// storage escapes constant evaluation under C++20's transient-
	// allocation rules.  The default ctor already initializes _block
	// to an empty vector (no push_back), so it is constexpr-friendly
	// without is_constant_evaluated() dispatch -- iszero() recognizes
	// the empty state via the size() == 0 branch.  Sign-only and
	// state-only selectors / modifiers are constexpr-clean; free
	// comparison operators (type vs type) are pure reads of the digit
	// vector and thus also constexpr.  All digit-mutating paths
	// (setbits, setblock, parse, native-type ctors / operator=,
	// arithmetic operators, conversion-out) remain non-constexpr until
	// C++23 P2738 relaxes the transient-allocation rule.
	constexpr einteger() noexcept : _sign(false), _block{} { }

	constexpr einteger(const einteger&) = default;
	constexpr einteger(einteger&&) = default;

	constexpr einteger& operator=(const einteger&) = default;
	constexpr einteger& operator=(einteger&&) = default;

	// initializers for native types
	einteger(short initial_value)              { *this = initial_value; }
	einteger(int initial_value)                { *this = initial_value; }
	einteger(long initial_value)               { *this = initial_value; }
	einteger(long long initial_value)          { *this = initial_value; }
	einteger(unsigned int initial_value)       { *this = initial_value; }
	einteger(unsigned long initial_value)      { *this = initial_value; }
	einteger(unsigned long long initial_value) { *this = initial_value; }
	einteger(float initial_value)              { *this = initial_value; }
	// C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
	// carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
	template<stdfloat_type Real>
	constexpr einteger(Real v) : einteger(static_cast<stdfloat_carrier_t<Real>>(v)) {}
	template<stdfloat_type Real>
	constexpr einteger& operator=(Real v) { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
	template<stdfloat_type Real> requires stdfloat_convertible<einteger, Real, true>
	explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
	einteger(double initial_value)             { *this = initial_value; }

	// assignment operators for native types
	einteger& operator=(int rhs)                noexcept { return convert_signed(rhs); }
	einteger& operator=(long rhs)               noexcept { return convert_signed(rhs); }
	einteger& operator=(long long rhs)          noexcept { return convert_signed(rhs); }
	einteger& operator=(unsigned int rhs)       noexcept { return convert_unsigned(rhs); }
	einteger& operator=(unsigned long rhs)      noexcept { return convert_unsigned(rhs); }
	einteger& operator=(unsigned long long rhs) noexcept { return convert_unsigned(rhs); }
	einteger& operator=(float rhs)              noexcept { return convert_ieee754(rhs); }
	einteger& operator=(double rhs)             noexcept { return convert_ieee754(rhs); }

	// conversion operators
	explicit operator int() const noexcept         { return convert_to_native_integer<int>(); }
	explicit operator long() const noexcept        { return convert_to_native_integer<long>(); }
	explicit operator long long() const noexcept   { return convert_to_native_integer<long long>(); }
	explicit operator float() const noexcept       { return convert_to_native_ieee<float>(); }
	explicit operator double() const noexcept      { return convert_to_native_ieee<double>(); }

#if LONG_DOUBLE_SUPPORT
	einteger(long double initial_value) { *this = initial_value; }
	einteger& operator=(long double rhs)        noexcept { return convert_ieee754(rhs); }
	explicit operator long double() const noexcept { return convert_to_native_ieee<long double>(); }
#endif

	// logic shift operators
	einteger& operator<<=(int shift) {
		if (shift == 0) return *this;
		if (shift < 0) {
			// -INT_MIN is not an int: a right shift by 2^31 bits, done in two steps (#2010)
			if (shift == std::numeric_limits<int>::min()) { operator>>=(std::numeric_limits<int>::max()); return operator>>=(1); }
			return operator>>=(-shift);
		}
		if (iszero()) { remove_leading_zeros(); return *this; }   // nothing to move: do not allocate 2^k zero bits

		// by default extend the limbs by 1: TODO: can this be improved?
		_block.push_back(0);
		size_t MSU = _block.size() - 1;
		if (shift >= static_cast<int>(bitsInBlock)) {
			int blockShift = shift / static_cast<int>(bitsInBlock);
			if (blockShift > 0) _block.resize(_block.size() + blockShift, 0ul);
			MSU = _block.size() - 1;
			for (int i = static_cast<int>(MSU); i >= blockShift; --i) {
				_block[static_cast<size_t>(i)] = _block[static_cast<size_t>(i) - static_cast<size_t>(blockShift)];
			}
			for (int i = blockShift - 1; i >= 0; --i) {
				_block[static_cast<size_t>(i)] = BlockType(0);
			}
			// adjust the shift
			shift -= static_cast<int>(blockShift * bitsInBlock);
			// when the shift is an exact multiple of the block width there is no
			// intra-block shift left to do; trim the speculative high limb from
			// the push_back(0) above before returning, so the result stays
			// canonical (the trailing path below cannot run here -- a shift of 0
			// would form a (<< bitsInBlock) mask, which is undefined).
			if (shift == 0) { remove_leading_zeros(); return *this; }
		}
		if (MSU > 0) {
			// construct the mask for the upper bits in the block that needs to move to the higher word
			BlockType mask = static_cast<BlockType>(0xFFFF'FFFFul << (bitsInBlock - shift));
			for (size_t i = MSU; i > 0; --i) {
				_block[static_cast<size_t>(i)] <<= shift;
				// mix in the bits from the right
				BlockType bits = BlockType(mask & _block[i - 1]);
				_block[static_cast<size_t>(i)] |= (bits >> (bitsInBlock - shift));
			}
			_block[0] <<= shift;
		}
		else {
			_block[0] <<= shift;
		}
		remove_leading_zeros();
		return *this;
	}
	// >> divides the magnitude by 2^shift and truncates toward zero, keeping the sign: einteger is
	// sign-magnitude, so -5 >> 1 is -2, where a native arithmetic shift rounds toward -inf (-3)
	einteger& operator>>=(int shift) {
		if (shift == 0) return *this;
		if (shift < 0) {
			// -INT_MIN is not an int: a left shift by 2^31 bits, done in two steps (#2010)
			if (shift == std::numeric_limits<int>::min()) { operator<<=(std::numeric_limits<int>::max()); return operator<<=(1); }
			return operator<<=(-shift);   // was operator>>=, so a >>= -2 shifted right (#1987)
		}
		// shift == nbits shifts ALL significant bits out, so the result is
		// 0.  The previous `>` test let this case fall through to the
		// block-shift path with MSU < blockShift, where the inner copy
		// loop is skipped and the original limbs survive unchanged.
		if (static_cast<size_t>(shift) >= _block.size() * bitsInBlock) {   // not int(nbits()): it wraps past 2^31 bits
			setzero();
			return *this;
		}
		size_t MSU = _block.size() - 1;
		size_t blockShift = 0;
		if (shift >= static_cast<int>(bitsInBlock)) {
			blockShift = shift / bitsInBlock;
			if (MSU >= blockShift) {
				// Shift down by whole limbs: copy [blockShift..MSU] into
				// [0..MSU-blockShift], then zero all the high limbs that
				// no longer have a source.  The previous implementation
				// did the zeroing inline (`_block[i+blockShift] = 0`),
				// which only covered positions [blockShift, MSU] -- when
				// blockShift > (MSU+1)/2 the gap (MSU-blockShift,
				// blockShift) was left untouched and the original limb
				// value leaked through to the result.  Issue #862.
				for (size_t i = 0; i <= MSU - blockShift; ++i) {
					_block[i] = _block[i + blockShift];
				}
				for (size_t i = MSU - blockShift + 1; i <= MSU; ++i) {
					_block[i] = 0;
				}
			}
			// adjust the shift
			shift -= static_cast<int>(blockShift * bitsInBlock);
			if (shift == 0) {
				remove_leading_zeros();
				if (iszero()) _sign = false;
				return *this;
			}
		}
		if (MSU > 0) {
			BlockType mask = static_cast<BlockType>(0xFFFF'FFFFul);
			mask >>= (bitsInBlock - shift); // this is a mask for the lower bits in the block that need to move to the lower word
			for (size_t i = 0; i < MSU; ++i) {
				_block[i] >>= shift;
				// mix in the bits from the left
				BlockType bits = BlockType(mask & _block[i + 1]);
				_block[i] |= (bits << (bitsInBlock - shift));
			}
			_block[MSU] >>= shift;
		}
		else {
			_block[0] >>= shift;
		}
		remove_leading_zeros();
		if (iszero()) _sign = false;   // a negative value shifted to zero is +0, not -0 (#1987)
		return *this;
	}
	
	// unary arithmetic operators
	einteger operator-() const {
		einteger negated(*this);
		negated.setsign(!_sign && !iszero());   // zero has no sign: -0 would compare unequal to 0
		return negated;
	}
	einteger operator++(int) {
		einteger tmp(*this);
		operator++();
		return tmp;
	}
	einteger& operator++() {
		*this += 1;
		return *this;
	}
	einteger operator--(int) {
		einteger tmp(*this);
		operator--();
		return tmp;
	}
	einteger& operator--() {
		*this -= 1;
		return *this;
	}

	// binary arithmetic operators
	einteger& operator+=(const einteger& rhs) {
		if (sign() != rhs.sign()) {
			if (sign()) {
				einteger negated(*this);
				negated.setsign(false);
				*this = rhs - negated;
				return *this;
			}
			else {
				einteger negated(rhs);
				negated.setsign(false);
				*this -= negated;
				return *this;
			}
		}
		auto lhsSize = _block.size();
		auto rhsSize = rhs._block.size();
		if (lhsSize < rhsSize) _block.resize(rhsSize, 0);

		std::uint64_t carry{ 0 };
		typename std::vector<BlockType>::iterator li = _block.begin();
		typename std::vector<BlockType>::const_iterator ri = rhs._block.begin();
		while (li != _block.end()) {
			if (ri != rhs._block.end()) {
				carry += static_cast<std::uint64_t>(*li) + static_cast<std::uint64_t>(*ri);
				++ri;
			}
			else {
				carry += static_cast<std::uint64_t>(*li);
			}
			*li = static_cast<BlockType>(carry);
			carry >>= bitsInBlock;
			++li; 
		}
		if (carry == 0x1ull) {
			_block.push_back(static_cast<BlockType>(carry));
		}
		return *this;
	}
	einteger& operator+=(long long rhs) {
		return *this += einteger(rhs);
	}
	einteger& operator-=(const einteger& rhs) {
		if (rhs.sign()) {
			einteger negated(rhs);
			negated.setsign(false);
			return *this += negated;
		}
		if (sign()) {   // -|a| - b with b >= 0 is -(|a| + b) (#1660: the magnitude path below assumes a >= 0)
			einteger magnitude(*this);
			magnitude.setsign(false);
			magnitude += rhs;
			magnitude.setsign(!magnitude.iszero());
			*this = magnitude;
			return *this;
		}
		auto lhsSize = _block.size();
		if (lhsSize == 0) {
			*this = -rhs;
			return *this;
		}
		auto rhsSize = rhs._block.size();
		int magnitude = compare_magnitude(*this, rhs); // if -1 result is going to be negative

		auto overlap = (lhsSize < rhsSize ? lhsSize : rhsSize);
		auto extent = (lhsSize < rhsSize ? rhsSize : lhsSize);

		// prep storage
		if (lhsSize < rhsSize) _block.resize(rhsSize, 0);

		typename std::vector<BlockType>::const_iterator aIter, bIter;
		if (magnitude == 1) {
			aIter = _block.begin();
			bIter = rhs._block.begin();
		}
		else {
			aIter = rhs._block.begin();
			bIter = _block.begin();
		}
		std::uint64_t borrow{ 0 };
		unsigned i{ 0 };
		while (i < overlap) {
			borrow = static_cast<std::uint64_t>(*aIter) - static_cast<std::uint64_t>(*bIter) - borrow;
			_block[i] = static_cast<BlockType>(borrow);
			borrow = (borrow >> bitsInBlock) & 0x1u;
			++i; ++aIter; ++bIter;
		}
		while ((i < extent)) {
			borrow = static_cast<BlockType>(*aIter) - borrow;
			_block[i] = static_cast<BlockType>(borrow);
			borrow = (borrow >> bitsInBlock) & 0x1u;
			++i; ++aIter;
		}
		remove_leading_zeros();
		setsign(magnitude == -1);
		return *this;
	}
	einteger& operator-=(long long rhs) {
		return *this -= einteger(rhs);
	}
	einteger& operator*=(const einteger& rhs) {
		if (iszero() || rhs.iszero()) {
			clear();
			return *this;
		}
		if (&rhs == this) {   // x *= x: the clear() below would wipe rhs before it is read
			const einteger square(rhs);
			return *this *= square;
		}
		einteger base(*this);
		bool ls = sign();
		unsigned ll = limbs();
		bool rs = rhs.sign();
		unsigned rl = rhs.limbs();

		clear();
		// Schoolbook multiply with a per-row carry. block(k) reads 0 past the
		// end and setblock(k, ...) grows storage, so reading/writing ahead of
		// the current size is safe. The carry is reset for each outer limb and
		// rippled into the higher limbs at the end of each row.
		// Fixes #991: the previous version kept a single carry accumulator
		// across all rows and flushed it only once at block(ll+rl-1), which
		// misplaced carries at the limb boundary -- e.g. (2^32)*(2^32) did not
		// equal 2^64, and ~99.99% of 53-bit x 53-bit products were wrong.
		for (unsigned i = 0; i < ll; ++i) {
			std::uint64_t carry = 0;
			for (unsigned j = 0; j < rl; ++j) {
				std::uint64_t segment = static_cast<std::uint64_t>(base.block(i)) * static_cast<std::uint64_t>(rhs.block(j))
				                      + static_cast<std::uint64_t>(block(i + j))
				                      + carry;
				setblock(i + j, static_cast<bt>(segment));
				carry = segment >> bitsInBlock;
			}
			for (unsigned k = i + rl; carry != 0; ++k) {
				std::uint64_t segment = static_cast<std::uint64_t>(block(k)) + carry;
				setblock(k, static_cast<bt>(segment));
				carry = segment >> bitsInBlock;
			}
		}
		// trim high zero limbs so equality/comparison (which short-circuit on
		// limb count) see a canonical representation, consistent with the other
		// mutating operators.
		remove_leading_zeros();
		setsign(ls ^ rs);
		return *this;
	}
	einteger& operator*=(long long rhs) {
		return *this *= einteger(rhs);
	}
	einteger& operator/=(const einteger& rhs) {
		einteger q, r;
		q.reduce(*this, rhs, r);
		*this = q;
		return *this;
	}
	einteger& operator/=(long long rhs) {
		return *this /= einteger(rhs);
	}
	einteger& operator%=(const einteger& rhs) {
		einteger q, a(*this), r;
		q.reduce(a, rhs, r);
		*this = r;
		return *this;
	}
	einteger& operator%=(long long rhs) {
		return *this %= einteger(rhs);
	}
	// a floating-point operand converts as einteger(double) does: truncated toward zero, NaN and inf
	// to 0. Without these it went through the long long overloads above, and the conversion to long
	// long is undefined for NaN, inf and |x| >= 2^63: a += NaN gave a - 2^63 (#2010)
	template<typename Real, std::enable_if_t<std::is_floating_point_v<Real>, int> = 0>
	einteger& operator+=(Real rhs) { return *this += from_floating(rhs); }
	template<typename Real, std::enable_if_t<std::is_floating_point_v<Real>, int> = 0>
	einteger& operator-=(Real rhs) { return *this -= from_floating(rhs); }
	template<typename Real, std::enable_if_t<std::is_floating_point_v<Real>, int> = 0>
	einteger& operator*=(Real rhs) { return *this *= from_floating(rhs); }
	template<typename Real, std::enable_if_t<std::is_floating_point_v<Real>, int> = 0>
	einteger& operator/=(Real rhs) { return *this /= from_floating(rhs); }
	template<typename Real, std::enable_if_t<std::is_floating_point_v<Real>, int> = 0>
	einteger& operator%=(Real rhs) { return *this %= from_floating(rhs); }
	
	// reduce returns the ratio and remainder of a and b in *this and r
	void reduce(const einteger& a, const einteger& b, einteger& r) {
		// every limb, not iszero(): setblock() does not trim, so a zero can be [0, 0, ...]
		bool divisorIsZero = true;
		for (size_t i = b._block.size(); i > 0; --i) {
			if (b._block[i - 1] != bt(0)) { divisorIsZero = false; break; }
		}
		if (divisorIsZero) {
#if EINTEGER_THROW_DIVIDE_BY_ZERO
			throw einteger_divide_by_zero{};
#else
			// opted out of the exception: quotient and remainder are 0
			clear();
			r.clear();
			return;
#endif // EINTEGER_THROW_DIVIDE_BY_ZERO
		}
		clear();
		r.clear();
		if (a.iszero()) return;

		size_t aBlocks = a.limbs();
		size_t bBlocks = b.limbs();
		if (aBlocks == 1 && aBlocks == bBlocks) { // completely reduce this to native div and rem
			std::uint64_t a0 = a._block[0];
			std::uint64_t b0 = b._block[0];
			*this = static_cast<BlockType>(a0 / b0);
			r = static_cast<BlockType>(a0 % b0);
		}
			else {
				// filter out the easy stuff. The early-exits below need to
				// compare *magnitudes* (truncated-division semantics apply
				// |a|/|b| with the final sign = a.sign ^ b.sign). The
				// generic operator< is signed, so a negative a is always
				// "less than" a positive b and we'd discard quotient bits
				// for large negative numerators. Compare by limb count and
				// then top-down by limb value, ignoring sign.
				auto magnitude_less = [](const einteger& x, const einteger& y) {
					if (x.limbs() != y.limbs()) return x.limbs() < y.limbs();
					for (size_t i = x.limbs(); i > 0; --i) {
						BlockType xb = x.block(i - 1);
						BlockType yb = y.block(i - 1);
						if (xb != yb) return xb < yb;
					}
					return false;
				};
				auto magnitude_equal = [](const einteger& x, const einteger& y) {
					if (x.limbs() != y.limbs()) return false;
					for (size_t i = x.limbs(); i > 0; --i)
						if (x.block(i - 1) != y.block(i - 1)) return false;
					return true;
				};
				if (magnitude_less(a, b))  { r = a; clear(); return; }
				if (magnitude_equal(a, b)) {
					*this = 1;
					setsign(a.sign() ^ b.sign());
					r.clear();
					return;
				}

			// determine first non-zero limbs
			unsigned m{ 0 }, n{ 0 };
			for (size_t i = aBlocks; i > 0; --i) {
				if (a._block[i - 1] != 0) {
					m = static_cast<unsigned>(i);
					break;
				}
			}
			for (size_t i = bBlocks; i > 0; --i) {
				if (b._block[i - 1] != 0) {
					n = static_cast<unsigned>(i);
					break;
				}
			}

			// single limb divisor
			if (n == 1) {
				_block.resize(m);
				std::uint64_t remainder{ 0 };
				auto divisor = b.block(0);
				for (unsigned j = m; j > 0; --j) {
					std::uint64_t dividend = remainder * BASE + static_cast<std::uint64_t>(a.block(j - 1));
					std::uint64_t limbQuotient = dividend / divisor;
					_block[j - 1] = static_cast<BlockType>(limbQuotient);
					remainder = dividend - limbQuotient * divisor;
				}
				remove_leading_zeros();
				r.setblock(0, static_cast<BlockType>(remainder));
				// truncated division: the quotient's sign is a.sign ^ b.sign, the remainder's is a's
				// (#1659: this early return used to skip both, leaving the quotient non-negative)
				_sign = !iszero() && (a.sign() ^ b.sign());
				r.remove_leading_zeros();
				r._sign = a.sign() && !r.iszero();
				return;
			}

			// Knuth's algorithm calculates a normalization factor d
			// that perfectly aligns b so that b0 >= floor(BASE/2),
			// a requirement for the relationship: (qHat - 2) <= q <= qHat

			int shift = nlz(b.block(n - 1));
			// the bits a limb carries into the next one up.  With shift == 0 (the divisor is
			// already normalized) that is nothing; v >> bitsInBlock would be undefined for a
			// full-width limb, and on x86 returns v itself (#1661)
			auto carried = [shift](BlockType v) -> BlockType {
				return shift == 0 ? BlockType(0) : static_cast<BlockType>(v >> (bitsInBlock - shift));
			};
			einteger normalized_a;
			normalized_a.setblock(m, carried(a.block(m - 1)));
			for (unsigned i = m - 1; i > 0; --i) {
				normalized_a.setblock(i, static_cast<BlockType>((a.block(i) << shift) | carried(a.block(i - 1))));
			}
			normalized_a.setblock(0, static_cast<BlockType>(a.block(0) << shift));
			// normalize b
			einteger normalized_b;
			unsigned n_minus_1 = n - 1;
			for (unsigned i = n_minus_1; i > 0; --i) {
				normalized_b.setblock(i, static_cast<BlockType>((b.block(i) << shift) | carried(b.block(i - 1))));
			}
			normalized_b.setblock(0, static_cast<BlockType>(b.block(0) << shift));

			//std::cout << "normalized a : " << normalized_a.showLimbs() << " : " << normalized_a.showLimbValues() << '\n';
			//std::cout << "normalized b :             " << normalized_b.showLimbs() << " : " << normalized_b.showLimbValues() << '\n';

			// divide by limb
			std::uint64_t divisor = normalized_b._block[n - 1];
			std::uint64_t v_nminus2 = normalized_b._block[n - 2]; // n > 1 at this point
			for (int j = static_cast<int>(m - n); j >= 0; --j) {
				std::uint64_t dividend = normalized_a.block(j + n) * BASE + normalized_a.block(j + n - 1);
				std::uint64_t qhat = dividend / divisor;
				std::uint64_t rhat = dividend - qhat * divisor;

				// Knuth D3: correct qhat at most twice, and stop testing once rhat >= BASE --
				// the test's BASE * rhat would then overflow 64 bits and decrement qhat too far,
				// past what the single add-back in D6 repairs (#1661)
				while (qhat >= BASE || qhat * v_nminus2 > BASE * rhat + normalized_a.block(j + n - 2)) {
					--qhat;
					rhat += divisor;
					if (rhat >= BASE) break;
				}
				// Knuth Algorithm D, step D4 (multi-precision subtraction
				// with borrow propagation). `diff` MUST be signed so that
				// the arithmetic right shift `diff >> bitsInBlock` yields
				// the -1/0 underflow indicator. With uint64_t the shift
				// instead returns all-ones, and `p_hi - (diff >> shift)`
				// wraps to a huge value that corrupts the next iteration
				// and ultimately produces a quotient that is too large
				// by exactly one limb (issue #842). The low-bits mask
				// must also track bitsInBlock so the algorithm works for
				// uint8_t and uint16_t blocks in addition to uint32_t.
				constexpr std::uint64_t LOW_MASK = BASE - 1u;
				std::int64_t borrow{ 0 };
				std::int64_t diff{ 0 };
				for (unsigned i = 0; i < n; ++i) {
					std::uint64_t p     = qhat * normalized_b.block(i);
					std::uint64_t p_lo  = p & LOW_MASK;
					std::uint64_t p_hi  = p >> bitsInBlock;
					diff = static_cast<std::int64_t>(normalized_a.block(i + j))
					     - static_cast<std::int64_t>(p_lo)
					     - borrow;
					normalized_a.setblock(i + j, static_cast<BlockType>(diff));
					// borrow_out = p_hi + (1 if underflow else 0). The
					// signed shift `diff >> bitsInBlock` yields -1 on
					// underflow and 0 otherwise, so subtracting it adds
					// 1 in the underflow case.
					borrow = static_cast<std::int64_t>(p_hi) - (diff >> bitsInBlock);
				}
				std::int64_t signedBorrow = static_cast<std::int64_t>(normalized_a.block(j + n)) - borrow;
				normalized_a.setblock(j + n, static_cast<BlockType>(signedBorrow));

				//std::cout << "   updated a : " << normalized_a.showLimbs() << " : " << normalized_a.showLimbValues() << '\n';

				setblock(static_cast<unsigned>(j), static_cast<BlockType>(qhat));
				if (signedBorrow < 0) { // subtracted too much, add back
					setblock(static_cast<size_t>(j), static_cast<BlockType>(_block[static_cast<size_t>(j)] - 1));
					std::uint64_t carry{ 0 };
					for (unsigned i = 0; i < n; ++i) {
						carry += static_cast<std::uint64_t>(normalized_a.block(i + j)) + static_cast<std::uint64_t>(normalized_b.block(i));
						normalized_a.setblock(i + j, static_cast<BlockType>(carry));
						carry >>= bitsInBlock;
					}
					BlockType rectified = static_cast<BlockType>(normalized_a.block(j + n) + carry);
					normalized_a.setblock(j + n, rectified);
				}
				//std::cout << "   updated a : " << normalized_a.showLimbs() << " : " << normalized_a.showLimbValues() << '\n';
			}

			// remainder needs to be normalized
			for (unsigned i = 0; i < n - 1; ++i) {
				std::uint64_t remainder = static_cast<std::uint64_t>(normalized_a.block(i) >> shift);
				remainder |= (static_cast<std::uint64_t>(normalized_a.block(i + 1)) << (bitsInBlock - shift));
				r.setblock(i, static_cast<BlockType>(remainder));
			}
			r.setblock(n - 1, static_cast<BlockType>(normalized_a.block(n - 1) >> shift));
		}
		remove_leading_zeros();
		_sign = !iszero() && (a.sign() ^ b.sign());   // no negative zero: 1 / -2 is 0
		// truncated division: a nonzero remainder takes the dividend's sign (#1659)
		r.remove_leading_zeros();
		r._sign = a.sign() && !r.iszero();
	}

	// modifiers (vector::clear is constexpr in C++20; on the empty
	// constant-evaluated state both clear() and setzero() are trivially
	// constexpr-clean.  setsign writes only the bool member.)
	constexpr void clear() noexcept { _sign = false; _block.clear(); }
	constexpr void setzero() noexcept { clear(); }
	constexpr void setsign(bool sign = true) noexcept { _sign = sign; }
	// use un-interpreted raw bits to set the bits of the einteger
	void setbits(unsigned long long value) {
		clear();
		if constexpr (bitsInBlock == 8) {
			std::uint8_t byte0 = static_cast<std::uint8_t>(value & 0x0000'0000'0000'00FF);
			std::uint8_t byte1 = static_cast<std::uint8_t>((value & 0x0000'0000'0000'FF00) >> 8);
			std::uint8_t byte2 = static_cast<std::uint8_t>((value & 0x0000'0000'00FF'0000) >> 16);
			std::uint8_t byte3 = static_cast<std::uint8_t>((value & 0x0000'0000'FF00'0000) >> 24);
			std::uint8_t byte4 = static_cast<std::uint8_t>((value & 0x0000'00FF'0000'0000) >> 32);
			std::uint8_t byte5 = static_cast<std::uint8_t>((value & 0x0000'FF00'0000'0000) >> 40);
			std::uint8_t byte6 = static_cast<std::uint8_t>((value & 0x00FF'0000'0000'0000) >> 48);
			std::uint8_t byte7 = static_cast<std::uint8_t>((value & 0xFF00'0000'0000'0000) >> 56);
			if (byte7 > 0) {
				_block.push_back(byte0);
				_block.push_back(byte1);
				_block.push_back(byte2);
				_block.push_back(byte3);
				_block.push_back(byte4);
				_block.push_back(byte5);
				_block.push_back(byte6);
				_block.push_back(byte7);
			}
			else if (byte6 > 0) {
				_block.push_back(byte0);
				_block.push_back(byte1);
				_block.push_back(byte2);
				_block.push_back(byte3);
				_block.push_back(byte4);
				_block.push_back(byte5);
				_block.push_back(byte6);
			}
			else if (byte5 > 0) {
				_block.push_back(byte0);
				_block.push_back(byte1);
				_block.push_back(byte2);
				_block.push_back(byte3);
				_block.push_back(byte4);
				_block.push_back(byte5);
			}
			else if (byte4 > 0) {
				_block.push_back(byte0);
				_block.push_back(byte1);
				_block.push_back(byte2);
				_block.push_back(byte3);
				_block.push_back(byte4);
			}
			else if (byte3 > 0) {
				_block.push_back(byte0);
				_block.push_back(byte1);
				_block.push_back(byte2);
				_block.push_back(byte3);
			}
			else if (byte2 > 0) {
				_block.push_back(byte0);
				_block.push_back(byte1);
				_block.push_back(byte2);
			}
			else if (byte1 > 0) {
				_block.push_back(byte0);
				_block.push_back(byte1);
			}
			else if (byte0 > 0) {
				_block.push_back(byte0);
			}
			else {
				_block.clear();
			}
		}
		else if constexpr (bitsInBlock == 16) {
			std::uint16_t word0 = static_cast<std::uint16_t>( value & 0x0000'0000'0000'FFFF);
			std::uint16_t word1 = static_cast<std::uint16_t>((value & 0x0000'0000'FFFF'0000) >> 16);
			std::uint16_t word2 = static_cast<std::uint16_t>((value & 0x0000'FFFF'0000'0000) >> 32);
			std::uint16_t word3 = static_cast<std::uint16_t>((value & 0xFFFF'0000'0000'0000) >> 48);
			if (word3 > 0) {
				_block.push_back(word0);
				_block.push_back(word1);
				_block.push_back(word2);
				_block.push_back(word3);
			}
			else if (word2 > 0) {
				_block.push_back(word0);
				_block.push_back(word1);
				_block.push_back(word2);
			}
			else if (word1 > 0) {
				_block.push_back(word0);
				_block.push_back(word1);
			}
			else if (word0 > 0) {
				_block.push_back(word0);
			}
			else {
				_block.clear();
			}
		}
		else if constexpr (bitsInBlock == 32) {
			std::uint32_t low  = static_cast<std::uint32_t>(value & 0x0000'0000'FFFF'FFFF);
			std::uint32_t high = static_cast<std::uint32_t>((value & 0xFFFF'FFFF'0000'0000) >> bitsInBlock);
			if (high > 0) {
				_block.push_back(low);
				_block.push_back(high);
			}
			else if (low > 0) {
				_block.push_back(low);
			}
			else {
				_block.clear();
			}
		}
	}
	void setblock(unsigned i, BlockType value) noexcept {
		if (i >= _block.size()) _block.resize(i+1ull);
		_block[i] = value;
	}
	// Set the i-th byte (counting from the least-significant) of the value
	// while preserving the other bytes within the same limb. Grows the
	// limb vector if needed.
	void setbyte(unsigned i, std::uint8_t byte) noexcept {
		if constexpr (bitsInBlock == 8) {
			setblock(i, static_cast<BlockType>(byte));
		}
		else {
			constexpr unsigned bytesInBlock = sizeof(BlockType);
			unsigned blockIndex      = i / bytesInBlock;
			unsigned positionInBlock = i % bytesInBlock;
			unsigned shiftAmount     = positionInBlock * 8u;
			BlockType byteMask       = static_cast<BlockType>(static_cast<BlockType>(0xFFu) << shiftAmount);
			BlockType existing       = (blockIndex < _block.size()) ? _block[blockIndex] : BlockType{};
			BlockType updated        = static_cast<BlockType>((existing & ~byteMask)
			                         | (static_cast<BlockType>(byte) << shiftAmount));
			setblock(blockIndex, updated);
		}
	}
	einteger& assign(const std::string& txt) {
		if (!parse(txt, *this)) {
			// fwrite rather than %s: std::cerr wrote every byte of txt, embedded NULs
			// included, and stderr is unbuffered, so this is what std::endl flushed
			std::fputs("Unable to parse: ", stderr);
			std::fwrite(txt.data(), 1, txt.size(), stderr);
			std::fputc('\n', stderr);
		}
		return *this;
	}

	// selectors (read-only access to _sign and _block; constexpr-callable
	// on the empty default-constructed state and on any persisted
	// constexpr einteger -- which by definition has empty _block)
	constexpr bool iszero() const noexcept { return (_block.size() == 0 || ((_block.size() == 1) && _block[0] == bt(0))); }
	constexpr bool isone()  const noexcept { return (!_sign && _block.size() == 1 && _block[0] == bt(1)); }
	constexpr bool isodd()  const noexcept { return (_block.size() > 0) ? (_block[0] & 0x1) : false; }
	constexpr bool iseven() const noexcept { return !isodd(); }
	constexpr bool ispos()  const noexcept { return !_sign; }
	constexpr bool isneg()  const noexcept { return _sign; }

	constexpr bool test(unsigned index) const noexcept {
		if (index < nbits()) {
			unsigned blockIndex = index / bitsInBlock;
			unsigned bitIndexInBlock = index % bitsInBlock;
			BlockType data = _block[blockIndex];
			BlockType mask = (0x1u << bitIndexInBlock);
			if (data & mask) return true;
		}
		return false;
	}
	constexpr bool sign()   const noexcept { return _sign; }
	constexpr int scale()   const noexcept { return findMsb(); } // TODO: when value = 0, scale returns -1 which is incorrect

	constexpr BlockType block(unsigned b) const noexcept {
		if (b < _block.size()) return _block[b];
		return static_cast<BlockType>(0u);
	}
	constexpr unsigned limbs() const noexcept { return static_cast<unsigned>(_block.size()); }

	constexpr unsigned nbits() const noexcept { return static_cast<unsigned>(_block.size() * sizeof(BlockType) * 8); }

	// findMsb takes an einteger reference and returns the position of the most significant bit, -1 if v == 0
	constexpr int findMsb() const noexcept {
		int nrBlocks = static_cast<int>(_block.size());
		if (nrBlocks == 0) return -1; // no significant bit found, all bits are zero
		int msb = nrBlocks * static_cast<int>(bitsInBlock);
		for (int b = nrBlocks - 1; b >= 0; --b) {
			// derive mask from the actual block width so this works for
			// uint8_t / uint16_t / uint32_t instantiations (was hardcoded
			// to 0x8000'0000ul, which only worked for uint32_t)
			std::uint64_t segment = static_cast<std::uint64_t>(_block[static_cast<size_t>(b)]);
			std::uint64_t mask = (std::uint64_t(1) << (bitsInBlock - 1));
			for (int i = bitsInBlock - 1; i >= 0; --i) {
				--msb;
				if (segment & mask) return msb;
				mask >>= 1;
			}
		}
		return -1; // no significant bit found, all bits are zero
	}

	// convert to string containing digits number of digits
	std::string str(size_t nrDigits = 0) const {
		return std::string("tbd");
	}

	// Introspection, declared here and defined out-of-line in debug.hpp: both build
	// their text with a stringstream (#1334, the shape blocktriple got in #1388).
	std::string showLimbs() const;       // the binary encodings of the limbs
	std::string showLimbValues() const;  // the limb values as a radix-BlockType number

protected:
	bool                   _sign;   // sign of the number: -1 if true, +1 if false, zero is positive
	std::vector<BlockType> _block;  // building blocks representing a 1's complement magnitude

	// HELPER methods
	// compare_magnitude returns 1 if a > b, 0 if they are equal, and -1 if a < b
	int compare_magnitude(const einteger& a, const einteger& b) {
		unsigned aLimbs = a.limbs();
		unsigned bLimbs = b.limbs();
		if (aLimbs != bLimbs) {
			return (aLimbs > bLimbs ? 1 : -1);  // return 1 if a > b, otherwise -1
		}
		for (int i = static_cast<int>(aLimbs) - 1; i >= 0; --i) {
			BlockType _a = a._block[static_cast<size_t>(i)];
			BlockType _b = b._block[static_cast<size_t>(i)];
			if ( _a != _b) {
				return (_a > _b ? 1 : -1);
			}
		}
		return 0;
	}
	void remove_leading_zeros() {
		unsigned leadingZeroBlocks{ 0 };
		typename std::vector<BlockType>::reverse_iterator rit = _block.rbegin();
		while (rit != _block.rend()) {
			if (*rit == 0) {
				++leadingZeroBlocks;
			}
			else {
				break;
			}
			++rit;
		}
		_block.resize(_block.size() - leadingZeroBlocks);
	}
	
	template<typename SignedInt>
	einteger& convert_signed(SignedInt v) {
		clear();
		if (v != 0) {
			if (v < 0) {
				// negate in unsigned arithmetic: -v overflows for the minimum value, -2^63 (#1878)
				setbits(0ull - static_cast<unsigned long long>(v));
				setsign(true);
			}
			else {
				setbits(static_cast<unsigned long long>(v));
			}
		}
		return *this;
	}

	template<typename UnsignedInt>
	einteger& convert_unsigned(UnsignedInt v) {
		if (0 == v) {
			setzero();
		}
		else {
			setbits(static_cast<unsigned long long>(v));
		}
		return *this;
	}

	template<typename Real>
	einteger& convert_ieee754(Real& rhs) {
#if LONG_DOUBLE_SUPPORT
		if constexpr (std::is_same_v<std::remove_cv_t<Real>, long double>) {
			return convert_long_double(rhs);
		}
#endif
		clear();
		bool s{ false };
		std::uint64_t rawExponent{ 0 };
		std::uint64_t rawFraction{ 0 };
		uint64_t bits{ 0 };
		extractFields(rhs, s, rawExponent, rawFraction, bits);
		if (rawExponent == ieee754_parameter<Real>::eallset) { // nan and inf
			// we can't represent NaNs or Infinities
			return *this;
		}
		int exponent = static_cast<int>(rawExponent) - ieee754_parameter<Real>::bias;
		if (exponent < 0) {
			return *this; // we are zero
		}
		// normal and subnormal handling
		constexpr size_t fbits = ieee754_parameter<Real>::fbits;
		std::uint64_t hiddenBit = (0x1ull << fbits);
		rawFraction |= hiddenBit;
		setbits(rawFraction);
		setsign(s);
		// scale the fraction bits
		*this <<= static_cast<int>(exponent - fbits);
		return *this;
	}

#if LONG_DOUBLE_SUPPORT
	// a long double, truncated toward zero, from all of its significand: extractFields() gives only
	// its leading 64 bits, and 2^100 + 1 on IEEE binary128 came out as 2^100 + 2^37 (#1517)
	einteger& convert_long_double(long double rhs) {
		clear();
		if (rhs != rhs || std::isinf(rhs) || rhs == 0.0l) return *this;  // nan and inf are not representable
		long_double_significand sig(rhs);
		int shift = sig.scale() + 1;  // |rhs| = 0.w0 w1 ... * 2^shift
		if (shift <= 0) return *this;  // |rhs| < 1
		einteger word;
		while (!sig.empty() && shift > 0) {  // the words below 2^0 are truncated away
			*this <<= 64;
			word = static_cast<unsigned long long>(sig.next());
			*this += word;
			shift -= 64;
		}
		if (shift > 0) *this <<= shift;
		else if (shift < 0) *this >>= -shift;
		setsign(sig.negative());
		return *this;
	}
#endif

	template<typename Integer>
	Integer convert_to_native_integer() const noexcept {
		using Unsigned = std::make_unsigned_t<Integer>;
		Unsigned v{ 0 };
		Unsigned m{ 1 };
		const bool neg = sign();
		constexpr Integer kMax = std::numeric_limits<Integer>::max();
		constexpr Integer kMin = std::numeric_limits<Integer>::min();
		constexpr unsigned kDigits = std::numeric_limits<Unsigned>::digits;
		// the largest magnitude that fits: |kMin| == kMax + 1 for a negative value (#1878)
		const Unsigned limit = neg ? static_cast<Unsigned>(static_cast<Unsigned>(kMax) + 1u) : static_cast<Unsigned>(kMax);
		for (unsigned i = 0; i < nbits(); ++i) {
			if (i >= kDigits) {
				if (test(i)) return neg ? kMin : kMax;
				continue;
			}
			if (test(i)) {
				// m > limit first: limit - m would wrap for m == 2^(digits-1) on a positive value
				if (m > limit || v > limit - m) {
					return neg ? kMin : kMax;
				}
				v += m;
			}
			m <<= 1;
		}
		// negate in unsigned arithmetic: -Integer(v) overflows for |kMin|
		return (neg ? static_cast<Integer>(static_cast<Unsigned>(Unsigned(0) - v)) : static_cast<Integer>(v));
	}
	// the nearest Real, ties to even, rounded once. Adding 2^i for each set bit rounded at every add
	// once the value passed 2^digits, so (float)(2^30 + 2^29 + 2^6 + 1) came out 128 too low (#1987).
	// The top digits bits are gathered exactly, rounded with the next bit and a sticky bit of the
	// rest, then scaled; a value beyond the Real's range becomes infinity, as it does for a native
	// integer.
	template<typename Real>
	Real convert_to_native_ieee() const noexcept {
		constexpr int digits = std::numeric_limits<Real>::digits;
		int top = static_cast<int>(nbits()) - 1;
		while (top >= 0 && !test(static_cast<unsigned>(top))) --top;
		if (top < 0) return Real(0);
		// the bits kept: [low, top], at most digits of them, so every partial sum below is exact
		const int low = (top >= digits) ? top - digits + 1 : 0;
		Real significand{ 0 };
		for (int i = top; i >= low; --i) {
			significand = significand * Real(2) + (test(static_cast<unsigned>(i)) ? Real(1) : Real(0));
		}
		if (low > 0) {
			const bool roundBit = test(static_cast<unsigned>(low - 1));
			bool sticky = false;
			for (int i = low - 2; i >= 0 && !sticky; --i) sticky = test(static_cast<unsigned>(i));
			const bool lsb = test(static_cast<unsigned>(low));
			if (roundBit && (sticky || lsb)) significand += Real(1);   // at most 2^digits: still exact
		}
		const Real v = std::ldexp(significand, low);
		return (sign() ? -v : v);
	}

private:

	// the einteger of a floating-point value, as the native constructors make it
	template<typename Real>
	static einteger from_floating(Real v) {
#if LONG_DOUBLE_SUPPORT
		if constexpr (std::is_same_v<Real, long double>) return einteger(v);
		else return einteger(static_cast<double>(v));
#else
		return einteger(static_cast<double>(v));
#endif
	}

	template<typename BBlockType>
	friend constexpr bool operator==(const einteger<BBlockType>&, const einteger<BBlockType>&) noexcept;
	template<typename BBlockType>
	friend bool parse(const std::string&, einteger<BBlockType>&);
};

////////////////////////    einteger functions   /////////////////////////////////

template<typename BlockType>
inline einteger<BlockType> abs(const einteger<BlockType>& a) {
	return (a.isneg()  ? -a : a);
}

////////////////////////    INTEGER operators   /////////////////////////////////

/// string parsing

// The four input grammars parse() accepts, matched by hand.
//
// These were std::regex patterns, compiled on every call. <regex> alone is 78,114
// preprocessed lines and pulls <sstream>, <istream> and <ostream>, and parse() has to
// stay in the core because assign(const std::string&) is built on it (#1334). Each
// matcher accepts exactly the language of the pattern quoted above it under
// std::regex_match -- the WHOLE string, so the patterns without a trailing '$' are
// anchored at both ends too. None of the four needs backtracking: a sign run can never
// swallow the '0' that follows it. conversion/string_parse.cpp checks all four against
// the original std::regex patterns.
namespace einteger_detail {

inline bool is_sign(char c) noexcept { return c == '+' || c == '-'; }
inline bool is_octal_digit(char c) noexcept { return c >= '0' && c <= '7'; }
inline bool is_decimal_digit(char c) noexcept { return c >= '0' && c <= '9'; }
inline bool is_hex_digit(char c) noexcept {
	return is_decimal_digit(c) || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F');
}

// position of the first character past the one optional leading sign. A run of signs used to be
// accepted, and each radix read it differently: "-+5" was 5 and "--5" -5 in decimal, while octal
// "-+05" was -5 (#1988). At most one sign is accepted now, as integer<> and string_parse do.
inline std::string::size_type skip_signs(const std::string& s) noexcept {
	return (!s.empty() && is_sign(s[0])) ? 1 : 0;
}

// the value of a hex digit, which the matchers have already validated
inline unsigned nibble(char c) noexcept {
	if (c >= '0' && c <= '9') return static_cast<unsigned>(c - '0');
	if (c >= 'a' && c <= 'f') return static_cast<unsigned>(c - 'a' + 10);
	return static_cast<unsigned>(c - 'A' + 10);
}

// ^[-+]?0b'*[01][01']*
// The digits after "0b" may carry apostrophes anywhere, but at least one digit: "0b'" was 0 (#2010)
inline bool matches_binary(const std::string& s) noexcept {
	std::string::size_type pos = skip_signs(s);
	if (s.size() - pos < 3 || s[pos] != '0' || s[pos + 1] != 'b') return false;
	bool digit = false;
	for (pos += 2; pos < s.size(); ++pos) {
		if (s[pos] == '0' || s[pos] == '1') digit = true;
		else if (s[pos] != '\'') return false;
	}
	return digit;
}

// ^[-+]?0[0-7]*$
inline bool matches_octal(const std::string& s) noexcept {
	std::string::size_type pos = skip_signs(s);
	if (pos == s.size() || s[pos] != '0') return false;
	for (++pos; pos < s.size(); ++pos) {
		if (!is_octal_digit(s[pos])) return false;
	}
	return true;
}

// ^[-+]?(0|[1-9][0-9]*)$
inline bool matches_decimal(const std::string& s) noexcept {
	std::string::size_type pos = skip_signs(s);
	if (pos == s.size()) return false;
	if (s[pos] == '0') return pos + 1 == s.size();
	if (!is_decimal_digit(s[pos])) return false;
	for (++pos; pos < s.size(); ++pos) {
		if (!is_decimal_digit(s[pos])) return false;
	}
	return true;
}

// ^[-+]?0[xX]'*[0-9a-fA-F][0-9a-fA-F']*
// as binary: apostrophes anywhere after "0x", but at least one digit: "0x'" was 0 (#2010)
inline bool matches_hex(const std::string& s) noexcept {
	std::string::size_type pos = skip_signs(s);
	if (s.size() - pos < 3 || s[pos] != '0' || (s[pos + 1] != 'x' && s[pos + 1] != 'X')) return false;
	bool digit = false;
	for (pos += 2; pos < s.size(); ++pos) {
		if (is_hex_digit(s[pos])) digit = true;
		else if (s[pos] != '\'') return false;
	}
	return digit;
}

// the digits of number from position first on, bitsPerDigit bits each (1 binary, 3 octal, 4 hex),
// written into magnitude from the least significant digit up, a byte at a time; apostrophes are
// skipped, and the caller trims the leading zero limbs. Linear in the length: a shift and an add
// per digit made binary and octal quadratic, with an allocation per digit, 0.032 s for 80,000
// binary digits (#2010).
template<typename Integer>
inline void parse_power_of_two_digits(const std::string& number, std::string::size_type first,
                                      unsigned bitsPerDigit, Integer& magnitude) {
	unsigned accumulator = 0;   // at most 7 + 4 pending bits
	unsigned pending = 0;
	unsigned byteIndex = 0;
	for (std::string::size_type pos = number.size(); pos-- > first; ) {
		const char c = number[pos];
		if (c == '\'') continue;
		accumulator |= nibble(c) << pending;
		pending += bitsPerDigit;
		if (pending >= 8) {
			magnitude.setbyte(byteIndex++, static_cast<uint8_t>(accumulator & 0xFFu));
			accumulator >>= 8;
			pending -= 8;
		}
	}
	if (pending > 0) magnitude.setbyte(byteIndex, static_cast<uint8_t>(accumulator));
}

} // namespace einteger_detail

// read a einteger ASCII format and make a binary einteger out of it
//
// Accepted syntax, the whole string, with at most one leading sign:
//   binary:  ^[-+]?0b'*[01][01']*        (apostrophes separate digit groups; one digit at least)
//   octal:   ^[-+]?0[0-7]*$               (C-style: a leading zero selects octal)
//   decimal: ^[-+]?(0|[1-9][0-9]*)$
//   hex:     ^[-+]?0[xX]'*[0-9a-fA-F][0-9a-fA-F']*
//
// A LEADING ZERO SELECTS OCTAL, however many of them there are. The octal pattern used to require
// the second character to be [1-7], so "0777" parsed as octal 511 while "00777" fell through to
// decimal 777: a caller could not predict the radix of its own input (universal#1370). Decimal
// excludes a leading zero, so "08" and "0749", which are not valid octal and which C rejects, are
// rejected rather than re-read as decimal.
//
// On failure value is left unchanged, as integer<>'s parse leaves it; it used to be zeroed (#1988).
template<typename BlockType>
bool parse(const std::string& number, einteger<BlockType>& value) {
	using Integer = einteger<BlockType>;
	const bool negative = !number.empty() && number[0] == '-';
	const std::string::size_type body = einteger_detail::skip_signs(number);   // first character past the sign
	Integer magnitude;
	magnitude.clear();
	if (einteger_detail::matches_octal(number)) {
		// skip the one radix '0'; each further digit is three bits
		einteger_detail::parse_power_of_two_digits(number, body + 1, 3, magnitude);
	}
	else if (einteger_detail::matches_hex(number)) {
		// skip "0x"; each digit is a nibble
		einteger_detail::parse_power_of_two_digits(number, body + 2, 4, magnitude);
	}
	else if (einteger_detail::matches_decimal(number)) {
		// most significant digits first, nine at a time: value = value * 10^k + chunk. Adding
		// scale * digit from the right with a growing power of ten cost a big-integer multiply per
		// digit, 0.67 s for 40,000 digits (#1988).
		std::string::size_type pos = body;
		while (pos < number.size()) {
			const std::string::size_type len = std::min<std::string::size_type>(9, number.size() - pos);
			long long chunk = 0, scale = 1;
			for (std::string::size_type i = 0; i < len; ++i) {
				chunk = chunk * 10 + (number[pos + i] - '0');
				scale *= 10;
			}
			magnitude *= Integer(scale);
			magnitude += Integer(chunk);
			pos += len;
		}
	}
	else if (einteger_detail::matches_binary(number)) {
		// skip "0b"; each digit is a bit
		einteger_detail::parse_power_of_two_digits(number, body + 2, 1, magnitude);
	}
	else {
		return false;
	}
	// setbyte writes leading zero digits as limbs: "0x0001" left [1, 0], which is not 1 to == and
	// isone() (#1878)
	magnitude.remove_leading_zeros();
	magnitude.setsign(negative && !magnitude.iszero());
	value = magnitude;
	return true;
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// einteger - einteger binary logic operators

// equal: sign-aware (treats +0 == -0 by canonicalizing zero); pre-existing
// implementation ignored sign entirely, so +n == -n returned true.
// Constexpr-callable: pure reads of the digit vector, no allocation.

template<typename BlockType>
constexpr bool operator==(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) noexcept {
	if (lhs.limbs() != rhs.limbs()) {
		return false;
	}
	if (lhs.sign() != rhs.sign()) {
		// keep +0 == -0, but require sign match for non-zero values
		return lhs.iszero() && rhs.iszero();
	}
	for (unsigned i = 0; i < lhs.limbs(); ++i) {
		if (lhs._block[i] != rhs._block[i]) return false;
	}
	return true;
}

template<typename BlockType>
constexpr bool operator!=(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) noexcept {
	return !operator==(lhs, rhs);
}

template<typename BlockType>
constexpr bool operator< (const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) noexcept {
	const bool ls = lhs.sign();
	const bool rs = rhs.sign();
	if (ls != rs) {
		// +0 and -0 are equal, not ordered
		if (lhs.iszero() && rhs.iszero()) return false;
		return ls; // negative < positive
	}
	unsigned ll = lhs.limbs();
	unsigned rl = rhs.limbs();
	// for negatives, larger magnitude means smaller value -- swap the sense
	if (ll != rl) return ls ? (ll > rl) : (ll < rl);
	if (ll == 0) return false; // both empty: equal in magnitude
	for (unsigned b = ll; b-- > 0;) {
		BlockType l = lhs.block(b);
		BlockType r = rhs.block(b);
		if (l == r) continue;
		return ls ? (l > r) : (l < r);
	}
	return false; // lhs and rhs are the same
}

template<typename BlockType>
constexpr bool operator> (const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) noexcept {
	return operator< (rhs, lhs);
}

template<typename BlockType>
constexpr bool operator<=(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) noexcept {
	return operator< (lhs, rhs) || operator==(lhs, rhs);
}

template<typename BlockType>
constexpr bool operator>=(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) noexcept {
	return !operator< (lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// einteger - literal binary logic operators
// equal: precondition is that the byte-storage is properly nulled in all arithmetic paths

template<typename BlockType>
inline bool operator==(const einteger<BlockType>& lhs, long long rhs) {
	return operator==(lhs, einteger<BlockType>(rhs));
}

template<typename BlockType>
inline bool operator!=(const einteger<BlockType>& lhs, long long rhs) {
	return !operator==(lhs, rhs);
}

template<typename BlockType>
inline bool operator< (const einteger<BlockType>& lhs, long long rhs) {
	return operator<(lhs, einteger<BlockType>(rhs));
}

template<typename BlockType>
inline bool operator> (const einteger<BlockType>& lhs, long long rhs) {
	return operator< (einteger<BlockType>(rhs), lhs);
}

template<typename BlockType>
inline bool operator<=(const einteger<BlockType>& lhs, long long rhs) {
	return operator< (lhs, rhs) || operator==(lhs, rhs);
}

template<typename BlockType>
inline bool operator>=(const einteger<BlockType>& lhs, long long rhs) {
	return !operator< (lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - einteger binary logic operators
// precondition is that the byte-storage is properly nulled in all arithmetic paths


template<typename BlockType>
inline bool operator==(long long lhs, const einteger<BlockType>& rhs) {
	return operator==(einteger<BlockType>(lhs), rhs);
}

template<typename BlockType>
inline bool operator!=(long long lhs, const einteger<BlockType>& rhs) {
	return !operator==(lhs, rhs);
}

template<typename BlockType>
inline bool operator< (long long lhs, const einteger<BlockType>& rhs) {
	return operator<(einteger<BlockType>(lhs), rhs);
}

template<typename BlockType>
inline bool operator> (long long lhs, const einteger<BlockType>& rhs) {
	return operator< (rhs, lhs);
}

template<typename BlockType>
inline bool operator<=(long long lhs, const einteger<BlockType>& rhs) {
	return operator< (lhs, rhs) || operator==(lhs, rhs);
}

template<typename BlockType>
inline bool operator>=(long long lhs, const einteger<BlockType>& rhs) {
	return !operator< (lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////

//////////////////////////////////////////////////////////////////////////////////////////////////////
// einteger - einteger binary arithmetic operators

template<typename BlockType>
inline einteger<BlockType> operator+(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) {
	einteger sum = lhs;
	sum += rhs;
	return sum;
}

template<typename BlockType>
inline einteger<BlockType> operator-(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) {
	einteger diff = lhs;
	diff -= rhs;
	return diff;
}

template<typename BlockType>
inline einteger<BlockType> operator*(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) {
	einteger product = lhs;
	product *= rhs;
	return product;
}

template<typename BlockType>
inline einteger<BlockType> operator/(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) {
	einteger ratio = lhs;
	ratio /= rhs;
	return ratio;
}

template<typename BlockType>
inline einteger<BlockType> operator%(const einteger<BlockType>& lhs, const einteger<BlockType>& rhs) {
	einteger remainder = lhs;
	remainder %= rhs;
	return remainder;
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// einteger - native scalar binary arithmetic operators
//
// One overload per operator for every native arithmetic operand type, either side. There were long
// long overloads for all five and an extra unsigned long long one for /, so a / 2 was ambiguous
// between the two and did not compile (#1987). An integer operand converts exactly; a floating-point
// one converts as einteger(double) does, truncating toward zero.

// the einteger value of a native arithmetic operand
template<typename BlockType, typename Scalar>
inline einteger<BlockType> einteger_operand(Scalar v) {
	if constexpr (std::is_floating_point_v<Scalar>) {
#if LONG_DOUBLE_SUPPORT
		if constexpr (std::is_same_v<Scalar, long double>) return einteger<BlockType>(v);
		else return einteger<BlockType>(static_cast<double>(v));
#else
		return einteger<BlockType>(static_cast<double>(v));
#endif
	}
	else if constexpr (std::is_signed_v<Scalar>) {
		return einteger<BlockType>(static_cast<long long>(v));
	}
	else {
		return einteger<BlockType>(static_cast<unsigned long long>(v));
	}
}

// a native arithmetic type other than bool
template<typename Scalar>
inline constexpr bool is_einteger_scalar_v = std::is_arithmetic_v<Scalar> && !std::is_same_v<Scalar, bool>;

#define EINTEGER_SCALAR_OPERATOR(OP)                                                                       \
template<typename BlockType, typename Scalar, std::enable_if_t<is_einteger_scalar_v<Scalar>, int> = 0>   \
inline einteger<BlockType> operator OP(const einteger<BlockType>& lhs, Scalar rhs) {                     \
	return operator OP(lhs, einteger_operand<BlockType>(rhs));                                             \
}                                                                                                          \
template<typename BlockType, typename Scalar, std::enable_if_t<is_einteger_scalar_v<Scalar>, int> = 0>   \
inline einteger<BlockType> operator OP(Scalar lhs, const einteger<BlockType>& rhs) {                     \
	return operator OP(einteger_operand<BlockType>(lhs), rhs);                                             \
}

EINTEGER_SCALAR_OPERATOR(+)
EINTEGER_SCALAR_OPERATOR(-)
EINTEGER_SCALAR_OPERATOR(*)
EINTEGER_SCALAR_OPERATOR(/)
EINTEGER_SCALAR_OPERATOR(%)

#undef EINTEGER_SCALAR_OPERATOR

////////////////////////////////////////////////////////////////////////////////
// integer power

// ipow(a, b): the integer power a^b, exact, by squaring; einteger grows, so it never overflows.
// a^0 == 1 for every a, 0^0 included, as std::pow has it. A negative b gives 1 / a^|b| truncated,
// as einteger division truncates: 1 for a == 1, +-1 for a == -1 by the parity of b, 0 for |a| > 1,
// and einteger's division by zero for a == 0.

// a^-n for n > 0, truncated; odd is the parity of n
template<typename BlockType>
inline einteger<BlockType> ipow_reciprocal(const einteger<BlockType>& a, bool odd) {
	using EInteger = einteger<BlockType>;
	if (a.iszero()) return EInteger(1) / a;   // reports the division by zero
	if (a == 1) return a;
	if (a == -1) return odd ? a : EInteger(1);
	return EInteger(0);
}

template<typename BlockType>
inline einteger<BlockType> ipow(const einteger<BlockType>& a, const einteger<BlockType>& b) {
	using EInteger = einteger<BlockType>;
	if (b.isneg()) return ipow_reciprocal(a, b.isodd());
	EInteger result(1), base(a), exp(b);
	while (!exp.iszero()) {
		if (exp.isodd()) result *= base;
		exp >>= 1;
		if (exp.iszero()) break;   // no square past the last bit
		base *= base;
	}
	return result;
}

template<typename BlockType>
inline einteger<BlockType> ipow(const einteger<BlockType>& a, long long b) {
	using EInteger = einteger<BlockType>;
	if (b < 0) return ipow_reciprocal(a, (b & 1) != 0);
	EInteger result(1), base(a);
	unsigned long long exp = static_cast<unsigned long long>(b);
	while (exp != 0) {
		if (exp & 1u) result *= base;
		exp >>= 1;
		if (exp == 0) break;
		base *= base;
	}
	return result;
}

}} // namespace sw::universal
