#pragma once
// blockdecimal.hpp: signed decimal integer with compact encoding backed by blockbinary
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <string>       // std::string, returned by to_string()
#include <cstdint>
#include <cstdio>       // fprintf(stderr, ...) for the division-by-zero diagnostics (#1334)
#include <iosfwd>       // std::ostream/std::istream, named by the stream-operator friend declarations
#include <type_traits>  // std::is_constant_evaluated
#include <cassert>
#include <limits>

#include <universal/number/shared/decimal_encoding.hpp>
#include <universal/number/shared/decimal_bits.hpp>
#include <universal/internal/blockbinary/blockbinary.hpp>
#include <universal/number/dfloat/dpd_codec.hpp>
#include <universal/internal/blockdecimal/exceptions.hpp>

// blockdecimal exception behavior is configured by the calling number system.
// For example, dfixpnt.hpp sets BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION
// to DFIXPNT_THROW_ARITHMETIC_EXCEPTION before including this header.
// When used standalone, default to a diagnostic on stderr.
#if !defined(BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION)
#define BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

namespace sw { namespace universal {

// blockdecimal: signed decimal integer with compact encoding
//
// ndigits  : number of decimal digits
// encoding : decimal encoding format (BCD, BID, or DPD)
// bt       : block type for underlying blockbinary storage
//
// BCD: 4 bits per digit (nibble access)
// BID: binary integer representation (value stored directly)
// DPD: 10 bits per 3 digits (declet access); one or two leftover digits at the top
//      take 4 bits (a BCD digit) or 7 bits (a DPD group of two digits)
//
// The digit at index 0 is the least significant digit.
// Sign is stored separately (sign-magnitude representation).
template<unsigned _ndigits, DecimalEncoding _encoding = DecimalEncoding::BCD, typename bt = uint8_t>
class blockdecimal {
public:
	static_assert(_ndigits > 0, "blockdecimal requires at least 1 digit");
	// BID encoding stores the magnitude as a binary integer and uses uint64_t
	// for digit access (to_uint64/from_uint64/pow10). This limits BID to 19
	// decimal digits (10^19 - 1 fits in 64 bits). For wider decimal integers,
	// use BCD or DPD encoding, which access digits individually without
	// converting the entire value to a scalar.
	static_assert(_encoding != DecimalEncoding::BID || _ndigits <= 19,
		"blockdecimal BID encoding is limited to 19 digits (uint64_t range); use BCD or DPD for wider types");

	static constexpr unsigned ndigits  = _ndigits;
	static constexpr DecimalEncoding encoding = _encoding;
	using BlockType = bt;

	// compute the number of storage bits based on the encoding
	static constexpr unsigned nbits =
		(encoding == DecimalEncoding::BCD) ? bcd_bits(ndigits) :
		(encoding == DecimalEncoding::BID) ? bid_bits(ndigits) :
		                                     dpd_bits(ndigits);

	using StorageType = blockbinary<nbits, bt, BinaryNumberType::Unsigned>;

	// constructors - trivial default for trivial constructibility
	// NOTE: _negative is NOT initialized here (triviality requirement)
	blockdecimal() = default;
	blockdecimal(const blockdecimal&) = default;
	blockdecimal(blockdecimal&&) = default;
	blockdecimal& operator=(const blockdecimal&) = default;
	blockdecimal& operator=(blockdecimal&&) = default;

	// construct from unsigned native integer
	constexpr blockdecimal(unsigned long long value) : _negative{false}, _block{} { convert_unsigned(value); }

	// construct from signed native integer
	constexpr blockdecimal(int value)       : _negative{false}, _block{} { convert_signed(static_cast<long long>(value)); }
	constexpr blockdecimal(long value)      : _negative{false}, _block{} { convert_signed(static_cast<long long>(value)); }
	constexpr blockdecimal(long long value) : _negative{false}, _block{} { convert_signed(value); }

	// assignment from native integer types
	constexpr blockdecimal& operator=(int rhs)                { return convert_signed(static_cast<long long>(rhs)); }
	constexpr blockdecimal& operator=(long rhs)               { return convert_signed(static_cast<long long>(rhs)); }
	constexpr blockdecimal& operator=(long long rhs)           { return convert_signed(rhs); }
	constexpr blockdecimal& operator=(unsigned int rhs)        { return convert_unsigned(static_cast<unsigned long long>(rhs)); }
	constexpr blockdecimal& operator=(unsigned long rhs)       { return convert_unsigned(static_cast<unsigned long long>(rhs)); }
	constexpr blockdecimal& operator=(unsigned long long rhs)  { return convert_unsigned(rhs); }

	// explicit conversion operators
	constexpr explicit operator long long() const noexcept { return to_long_long(); }
	// For non-negative values, route through to_uint64() to preserve the full
	// 64-bit unsigned range; for negative values, follow the standard 2's
	// complement reinterpretation by going through long long first.  Going
	// through to_long_long() unconditionally would clamp magnitudes above
	// LLONG_MAX -- losing the upper half of the unsigned range.
	constexpr explicit operator unsigned long long() const noexcept {
		return _negative ? static_cast<unsigned long long>(to_long_long()) : to_uint64();
	}
	constexpr explicit operator int() const noexcept { return static_cast<int>(to_long_long()); }
	constexpr explicit operator long() const noexcept { return static_cast<long>(to_long_long()); }
	// Saturate to the destination type's max (instead of truncating, which
	// would silently lose the upper bits) -- matches the behavior of the
	// long/long-long path which clamps via to_long_long().
	constexpr explicit operator unsigned int() const noexcept {
		const auto v = static_cast<unsigned long long>(*this);
		constexpr auto max_v = static_cast<unsigned long long>((std::numeric_limits<unsigned int>::max)());
		return static_cast<unsigned int>(v > max_v ? max_v : v);
	}
	constexpr explicit operator unsigned long() const noexcept {
		const auto v = static_cast<unsigned long long>(*this);
		constexpr auto max_v = static_cast<unsigned long long>((std::numeric_limits<unsigned long>::max)());
		return static_cast<unsigned long>(v > max_v ? max_v : v);
	}
	constexpr explicit operator float() const noexcept { return static_cast<float>(to_double()); }
	constexpr explicit operator double() const noexcept { return to_double(); }

	/////////////////////////////////////////////////////////////////////////
	// digit access (encoding-aware)

	// get digit at position i (0 = least significant)
	constexpr unsigned digit(unsigned i) const {
		// assert(i < ndigits) -- not constexpr-safe; enforced by caller
		if constexpr (encoding == DecimalEncoding::BCD) {
			return extract_nibble(i);
		} else if constexpr (encoding == DecimalEncoding::BID) {
			// one division by 10^i, not i divisions by 10 (#2370)
			return static_cast<unsigned>((to_uint64() / pow10(i)) % 10);
		} else { // DPD
			return dpd_extract_digit(i);
		}
	}

	// set digit at position i (0 = least significant)
	constexpr void setdigit(unsigned i, unsigned d) {
		// assert(i < ndigits && d <= 9) -- not constexpr-safe; enforced by caller
		if constexpr (encoding == DecimalEncoding::BCD) {
			set_nibble(i, d);
		} else if constexpr (encoding == DecimalEncoding::BID) {
			// read-modify-write through uint64_t
			uint64_t val = to_uint64();
			uint64_t p = pow10(i);
			unsigned old_digit = static_cast<unsigned>((val / p) % 10);
			val = val - old_digit * p + d * p;
			from_uint64(val);
		} else { // DPD
			dpd_set_digit(i, d);
		}
	}

	/////////////////////////////////////////////////////////////////////////
	// queries

	constexpr bool iszero() const { return _block.iszero(); }
	constexpr bool sign() const { return _negative; }
	constexpr bool isneg() const { return _negative && !iszero(); }
	constexpr bool ispos() const { return !_negative || iszero(); }

	constexpr void clear() { _negative = false; _block.clear(); }

	constexpr void setsign(bool s) { _negative = s; }
	constexpr void setbits(uint64_t v) { convert_unsigned(v); }

	// set all digits to 9 (max representable value)
	constexpr void maxval() {
		// clear first: BCD and DPD set digits one at a time, which leaves any storage bits
		// above the top digit as they were, and operator== compares whole blocks
		clear();
		if constexpr (encoding == DecimalEncoding::BID) {
			uint64_t max_v = pow10(ndigits) - 1;
			from_uint64(max_v);
		} else {
			for (unsigned i = 0; i < ndigits; ++i) setdigit(i, 9);
		}
	}

	/////////////////////////////////////////////////////////////////////////
	// conversion

	// convert magnitude to uint64_t
	// uint64_t can hold at most 19 decimal digits (9'999'999'999'999'999'999)
	constexpr uint64_t to_uint64() const {
		if constexpr (encoding == DecimalEncoding::BID) {
			return bb_to_uint64();
		} else {
			static_assert(ndigits <= 19,
				"blockdecimal::to_uint64(): ndigits > 19 overflows uint64_t; use to_double() or to_string()");
			uint64_t result = 0;
			uint64_t scale = 1;
			for (unsigned i = 0; i < ndigits; ++i) {
				result += digit(i) * scale;
				scale *= 10;
			}
			return result;
		}
	}

	// convert to long long (signed), clamped to [LLONG_MIN, LLONG_MAX]
	constexpr long long to_long_long() const noexcept {
		uint64_t mag = to_uint64();
		if (_negative) {
			// LLONG_MIN magnitude is LLONG_MAX + 1
			constexpr uint64_t min_mag = static_cast<uint64_t>(std::numeric_limits<long long>::max()) + 1ull;
			if (mag >= min_mag) return std::numeric_limits<long long>::min();
			return -static_cast<long long>(mag);
		}
		if (mag > static_cast<uint64_t>(std::numeric_limits<long long>::max()))
			return std::numeric_limits<long long>::max();
		return static_cast<long long>(mag);
	}

	// convert to double (signed)
	// Horner from the most significant digit: past 308 digits 10^i overflowed to inf and the
	// leading zero digits made 0 * inf = NaN; now a value past double's range is inf (#2053)
	constexpr double to_double() const {
		double result = 0.0;
		for (unsigned i = ndigits; i > 0; --i) {
			result = result * 10.0 + static_cast<double>(digit(i - 1));
		}
		return _negative ? -result : result;
	}

	// convert to string (signed)
	std::string to_string() const {
		std::string s;
		if (_negative && !iszero()) s += '-';
		bool leading = true;
		for (int i = static_cast<int>(ndigits) - 1; i >= 0; --i) {
			unsigned d = digit(static_cast<unsigned>(i));
			if (leading && d == 0 && i > 0) continue;
			leading = false;
			s += static_cast<char>('0' + d);
		}
		return s;
	}

	/////////////////////////////////////////////////////////////////////////
	// unary negation

	constexpr blockdecimal operator-() const {
		blockdecimal tmp(*this);
		if (!tmp.iszero()) tmp._negative = !tmp._negative;
		return tmp;
	}

	/////////////////////////////////////////////////////////////////////////
	// arithmetic operators (sign-magnitude)

	// addition
	constexpr blockdecimal& operator+=(const blockdecimal& rhs) {
		if (_negative != rhs._negative) {
			// different signs: subtract magnitude of rhs
			blockdecimal tmp(rhs);
			tmp._negative = !tmp._negative;
			return operator-=(tmp);
		}
		// same sign: add magnitudes, sign stays the same
		unsigned carry = 0;
		for (unsigned i = 0; i < ndigits; ++i) {
			unsigned sum = digit(i) + rhs.digit(i) + carry;
			if (sum > 9) {
				sum -= 10;
				carry = 1;
			} else {
				carry = 0;
			}
			setdigit(i, sum);
		}
		return *this;
	}

	// subtraction
	constexpr blockdecimal& operator-=(const blockdecimal& rhs) {
		if (_negative != rhs._negative) {
			// different signs: add magnitude of rhs
			blockdecimal tmp(rhs);
			tmp._negative = !tmp._negative;
			return operator+=(tmp);
		}
		// same sign: subtract magnitudes
		int cmp = compare_magnitude(rhs);
		if (cmp == 0) {
			clear();
			return *this;
		}
		if (cmp < 0) {
			// |this| < |rhs|: result = rhs magnitude - this magnitude, flip sign
			blockdecimal tmp(rhs);
			int borrow = 0;
			for (unsigned i = 0; i < ndigits; ++i) {
				int diff = static_cast<int>(tmp.digit(i)) - static_cast<int>(digit(i)) - borrow;
				if (diff < 0) {
					diff += 10;
					borrow = 1;
				} else {
					borrow = 0;
				}
				setdigit(i, static_cast<unsigned>(diff));
			}
			_negative = !_negative;
			if (iszero()) _negative = false;
			return *this;
		}
		// |this| > |rhs|: subtract rhs from this, sign unchanged
		int borrow = 0;
		for (unsigned i = 0; i < ndigits; ++i) {
			int diff = static_cast<int>(digit(i)) - static_cast<int>(rhs.digit(i)) - borrow;
			if (diff < 0) {
				diff += 10;
				borrow = 1;
			} else {
				borrow = 0;
			}
			setdigit(i, static_cast<unsigned>(diff));
		}
		if (iszero()) _negative = false;
		return *this;
	}

	// multiplication: schoolbook digit-by-digit
	constexpr blockdecimal& operator*=(const blockdecimal& rhs) {
		if (iszero() || rhs.iszero()) {
			clear();
			return *this;
		}
		bool resultSign = (_negative != rhs._negative);
		blockdecimal result;
		result.clear();
		for (unsigned i = 0; i < ndigits; ++i) {
			unsigned rd = rhs.digit(i);
			if (rd == 0) continue;
			unsigned carry = 0;
			for (unsigned j = 0; j < ndigits; ++j) {
				if (i + j >= ndigits) break;
				unsigned prod = digit(j) * rd + result.digit(i + j) + carry;
				result.setdigit(i + j, prod % 10);
				carry = prod / 10;
			}
		}
		result._negative = resultSign;
		*this = result;
		return *this;
	}

	// division by single digit (helper) - magnitude only
	// Note: assert(divisor > 0 && divisor <= 9) replaced with comment for constexpr-friendliness.
	constexpr blockdecimal& divide_by(unsigned divisor, unsigned& remainder) {
		// caller-enforced precondition: 0 < divisor <= 9
		remainder = 0;
		for (int i = static_cast<int>(ndigits) - 1; i >= 0; --i) {
			unsigned cur = remainder * 10 + digit(static_cast<unsigned>(i));
			setdigit(static_cast<unsigned>(i), cur / divisor);
			remainder = cur % divisor;
		}
		return *this;
	}

	// long division by another blockdecimal
	constexpr blockdecimal& operator/=(const blockdecimal& rhs) {
		if (rhs.iszero()) {
#if BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION
			throw blockdecimal_divide_by_zero();
#else
			// the diagnostic is not constexpr; suppress at compile time.
			if (!std::is_constant_evaluated()) {
				std::fprintf(stderr, "blockdecimal: division by zero\n");
			}
			return *this;
#endif
		}
		bool resultSign = (_negative != rhs._negative);
		// work with magnitudes
		blockdecimal a(*this); a._negative = false;
		blockdecimal b(rhs);   b._negative = false;
		blockdecimal quotient;
		blockdecimal remainder;
		quotient.clear();
		remainder.clear();
		for (int i = static_cast<int>(ndigits) - 1; i >= 0; --i) {
			for (int j = static_cast<int>(ndigits) - 1; j > 0; --j) {
				remainder.setdigit(static_cast<unsigned>(j), remainder.digit(static_cast<unsigned>(j - 1)));
			}
			remainder.setdigit(0, a.digit(static_cast<unsigned>(i)));
			unsigned q = 0;
			while (!less_than_magnitude(remainder, b)) {
				remainder -= b;
				++q;
			}
			quotient.setdigit(static_cast<unsigned>(i), q);
		}
		quotient._negative = resultSign;
		if (quotient.iszero()) quotient._negative = false;
		*this = quotient;
		return *this;
	}

	constexpr blockdecimal& operator%=(const blockdecimal& rhs) {
		if (rhs.iszero()) {
#if BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION
			throw blockdecimal_divide_by_zero();
#else
			if (!std::is_constant_evaluated()) {
				std::fprintf(stderr, "blockdecimal: division by zero\n");
			}
			return *this;
#endif
		}
		bool remSign = _negative;
		// work with magnitudes
		blockdecimal a(*this); a._negative = false;
		blockdecimal b(rhs);   b._negative = false;
		blockdecimal remainder;
		remainder.clear();
		for (int i = static_cast<int>(ndigits) - 1; i >= 0; --i) {
			for (int j = static_cast<int>(ndigits) - 1; j > 0; --j) {
				remainder.setdigit(static_cast<unsigned>(j), remainder.digit(static_cast<unsigned>(j - 1)));
			}
			remainder.setdigit(0, a.digit(static_cast<unsigned>(i)));
			while (!less_than_magnitude(remainder, b)) {
				remainder -= b;
			}
		}
		remainder._negative = remSign;
		if (remainder.iszero()) remainder._negative = false;
		*this = remainder;
		return *this;
	}

	// multiply by a power of 10 (shift left by decimal positions)
	constexpr void shift_left(unsigned positions) {
		if (positions == 0) return;
		if (positions >= ndigits) { clear(); return; }
		for (int i = static_cast<int>(ndigits) - 1; i >= static_cast<int>(positions); --i) {
			setdigit(static_cast<unsigned>(i), digit(static_cast<unsigned>(i - static_cast<int>(positions))));
		}
		for (unsigned i = 0; i < positions; ++i) {
			setdigit(i, 0);
		}
	}

	// divide by a power of 10 (shift right by decimal positions)
	constexpr void shift_right(unsigned positions) {
		if (positions == 0) return;
		if (positions >= ndigits) { clear(); return; }
		for (unsigned i = 0; i < ndigits - positions; ++i) {
			setdigit(i, digit(i + positions));
		}
		for (unsigned i = ndigits - positions; i < ndigits; ++i) {
			setdigit(i, 0);
		}
	}

	// digit shift operators (matching blockdigit interface)
	constexpr blockdecimal& operator<<=(int shift) {
		// -INT_MIN is not an int: the two operators called each other without end (#2053)
		if (shift == std::numeric_limits<int>::min()) { clear(); return *this; }
		if (shift < 0) return operator>>=(-shift);
		shift_left(static_cast<unsigned>(shift));
		return *this;
	}
	constexpr blockdecimal& operator>>=(int shift) {
		if (shift == std::numeric_limits<int>::min()) { clear(); return *this; }   // every digit shifts out
		if (shift < 0) return operator<<=(-shift);
		shift_right(static_cast<unsigned>(shift));
		if (iszero()) _negative = false;
		return *this;
	}

	/////////////////////////////////////////////////////////////////////////
	// comparison operators (signed)

	friend constexpr bool operator==(const blockdecimal& lhs, const blockdecimal& rhs) {
		if (lhs.iszero() && rhs.iszero()) return true; // +0 == -0
		if (lhs._negative != rhs._negative) return false;
		return lhs._block == rhs._block;
	}
	friend constexpr bool operator!=(const blockdecimal& lhs, const blockdecimal& rhs) {
		return !(lhs == rhs);
	}
	friend constexpr bool operator<(const blockdecimal& lhs, const blockdecimal& rhs) {
		bool lzero = lhs.iszero();
		bool rzero = rhs.iszero();
		if (lzero && rzero) return false;
		if (lhs._negative && !rhs._negative) return !rzero || !lzero;
		if (!lhs._negative && rhs._negative) return false;
		// same sign
		if (!lhs._negative) {
			return less_than_magnitude(lhs, rhs);
		} else {
			return less_than_magnitude(rhs, lhs);
		}
	}
	friend constexpr bool operator>(const blockdecimal& lhs, const blockdecimal& rhs) {
		return rhs < lhs;
	}
	friend constexpr bool operator<=(const blockdecimal& lhs, const blockdecimal& rhs) {
		// NaN-safe form (matches #797 lessons; even though blockdecimal has no NaN, keep the contract uniform).
		return operator<(lhs, rhs) || operator==(lhs, rhs);
	}
	friend constexpr bool operator>=(const blockdecimal& lhs, const blockdecimal& rhs) {
		return operator>(lhs, rhs) || operator==(lhs, rhs);
	}

	/////////////////////////////////////////////////////////////////////////
	// stream I/O

	// declared here -- operator>> writes the private sign -- and defined in iostream.hpp,
	// which is what keeps the stream headers out of this one (#1334, #1473)
	template<unsigned N, DecimalEncoding E, typename B>
	friend std::ostream& operator<<(std::ostream& os, const blockdecimal<N, E, B>& v);
	template<unsigned N, DecimalEncoding E, typename B>
	friend std::istream& operator>>(std::istream& is, blockdecimal<N, E, B>& v);

	// access to underlying bit storage
	const StorageType& bits() const { return _block; }
	StorageType& bits() { return _block; }

private:
	bool _negative;        // sign-magnitude sign bit (NOT initialized by default -- triviality)
	StorageType _block;    // unsigned magnitude

	/////////////////////////////////////////////////////////////////////////
	// conversion helpers

	constexpr blockdecimal& convert_signed(long long rhs) {
		clear();
		if (rhs < 0) {
			_negative = true;
			unsigned long long v;
			if (rhs == std::numeric_limits<long long>::min()) {
				v = static_cast<unsigned long long>(-(rhs + 1)) + 1ull;
			} else {
				v = static_cast<unsigned long long>(-rhs);
			}
			store_magnitude(v);
		} else {
			store_magnitude(static_cast<unsigned long long>(rhs));
		}
		return *this;
	}

	constexpr blockdecimal& convert_unsigned(unsigned long long rhs) {
		clear();
		store_magnitude(rhs);
		return *this;
	}

	constexpr void store_magnitude(unsigned long long value) {
		if constexpr (encoding == DecimalEncoding::BID) {
			// keep the low ndigits decimal digits, as BCD and DPD do: the binary field holds
			// only nbits, so 12345 into 3 BID digits kept 12345 mod 1024 = 57 (#2053)
			if constexpr (ndigits < 20) value %= pow10(ndigits);
			from_uint64(static_cast<uint64_t>(value));
		} else {
			for (unsigned i = 0; i < ndigits && value > 0; ++i) {
				setdigit(i, static_cast<unsigned>(value % 10));
				value /= 10;
			}
		}
	}

	/////////////////////////////////////////////////////////////////////////
	// magnitude comparison (ignoring sign), returns -1, 0, +1
	constexpr int compare_magnitude(const blockdecimal& rhs) const {
		for (int i = static_cast<int>(ndigits) - 1; i >= 0; --i) {
			unsigned ld = digit(static_cast<unsigned>(i));
			unsigned rd = rhs.digit(static_cast<unsigned>(i));
			if (ld < rd) return -1;
			if (ld > rd) return +1;
		}
		return 0;
	}

	/////////////////////////////////////////////////////////////////////////
	// power of 10 helper
	static constexpr uint64_t pow10(unsigned n) {
		uint64_t result = 1;
		for (unsigned i = 0; i < n; ++i) result *= 10;
		return result;
	}

	/////////////////////////////////////////////////////////////////////////
	// blockbinary <-> uint64_t helpers (for BID and DPD)

	// limb by limb, not bit by bit: a BID digit read rebuilt the integer from nbits bit tests, so
	// BID<19,9> addition was 12x BCD's (#2370). The storage has at most 64 bits here (19 digits).
	constexpr uint64_t bb_to_uint64() const {
		constexpr unsigned bitsInBlock = sizeof(bt) * 8u;
		uint64_t value = 0;
		for (unsigned b = 0; b < StorageType::nrBlocks && b * bitsInBlock < 64u; ++b) {
			value |= static_cast<uint64_t>(_block.block(b)) << (b * bitsInBlock);
		}
		if constexpr (nbits < 64) value &= (uint64_t(1) << nbits) - 1u;
		return value;
	}

	constexpr void from_uint64(uint64_t value) {
		constexpr unsigned bitsInBlock = sizeof(bt) * 8u;
		_block.clear();
		if constexpr (nbits < 64) value &= (uint64_t(1) << nbits) - 1u;
		for (unsigned b = 0; b < StorageType::nrBlocks && b * bitsInBlock < 64u; ++b) {
			_block.setblock(b, static_cast<bt>(value >> (b * bitsInBlock)));
		}
	}

	/////////////////////////////////////////////////////////////////////////
	// BCD nibble access helpers

	constexpr unsigned extract_nibble(unsigned digit_pos) const {
		unsigned bit_pos = digit_pos * 4;
		unsigned nibble = 0;
		for (unsigned b = 0; b < 4; ++b) {
			if (_block.test(bit_pos + b))
				nibble |= (1u << b);
		}
		return nibble;
	}

	constexpr void set_nibble(unsigned digit_pos, unsigned value) {
		unsigned bit_pos = digit_pos * 4;
		for (unsigned b = 0; b < 4; ++b) {
			_block.setbit(bit_pos + b, (value >> b) & 1);
		}
	}

	/////////////////////////////////////////////////////////////////////////
	// DPD declet access helpers

	// extract a 10-bit declet starting at bit position 'bit_start'
	constexpr uint16_t extract_declet(unsigned bit_start) const {
		uint16_t declet = 0;
		for (unsigned b = 0; b < 10; ++b) {
			if (bit_start + b < nbits && _block.test(bit_start + b))
				declet |= static_cast<uint16_t>(1u << b);
		}
		return declet;
	}

	// store a 10-bit declet starting at bit position 'bit_start'
	constexpr void store_declet(unsigned bit_start, uint16_t declet) {
		for (unsigned b = 0; b < 10; ++b) {
			if (bit_start + b < nbits)
				_block.setbit(bit_start + b, (declet >> b) & 1);
		}
	}

	// extract 4-bit BCD digit from DPD remainder bits
	constexpr unsigned extract_dpd_remainder_digit(unsigned bit_start) const {
		unsigned val = 0;
		for (unsigned b = 0; b < 4; ++b) {
			if (bit_start + b < nbits && _block.test(bit_start + b))
				val |= (1u << b);
		}
		return val;
	}

	// store 4-bit BCD digit into DPD remainder bits
	constexpr void store_dpd_remainder_digit(unsigned bit_start, unsigned d) {
		for (unsigned b = 0; b < 4; ++b) {
			if (bit_start + b < nbits)
				_block.setbit(bit_start + b, (d >> b) & 1);
		}
	}

	// A two-digit remainder (ndigits % 3 == 2) is one 7-bit DPD group, the width
	// dpd_bits() reserves for it. It used to be two 4-bit nibbles, 8 bits, so bit 3 of
	// the leading digit fell outside the storage and a leading 8 or 9 read back as 0 or
	// 1 (#1480). Returns the group's value, 0-99.
	constexpr unsigned extract_dpd_remainder_pair(unsigned bit_start) const {
		uint16_t bits = 0;
		for (unsigned b = 0; b < 7; ++b) {
			if (bit_start + b < nbits && _block.test(bit_start + b))
				bits |= static_cast<uint16_t>(1u << b);
		}
		return dpd_decode_2digits(bits);
	}

	// store a two-digit value, 0-99, as a 7-bit DPD group
	constexpr void store_dpd_remainder_pair(unsigned bit_start, unsigned value) {
		const uint16_t bits = dpd_encode_2digits(value);
		for (unsigned b = 0; b < 7; ++b) {
			if (bit_start + b < nbits)
				_block.setbit(bit_start + b, (bits >> b) & 1);
		}
	}

	// DPD digit extraction: extract the i-th decimal digit
	constexpr unsigned dpd_extract_digit(unsigned i) const {
		// digits are organized as: groups of 3 from LSB, with remainder at top
		unsigned group = i / 3;
		unsigned pos_in_group = i % 3;  // 0=units, 1=tens, 2=hundreds of the group
		unsigned full_groups = ndigits / 3;
		unsigned remainder_digits = ndigits % 3;

		if (group < full_groups) {
			// this digit is in a full declet
			unsigned bit_start = group * 10;
			uint16_t declet = extract_declet(bit_start);
			unsigned value = dpd_decode(declet); // returns d0*100 + d1*10 + d2
			// d2 = units (pos 0), d1 = tens (pos 1), d0 = hundreds (pos 2)
			if (pos_in_group == 0) return value % 10;
			if (pos_in_group == 1) return (value / 10) % 10;
			return (value / 100) % 10;
		} else {
			// this digit is in the remainder portion
			unsigned rem_pos = i - full_groups * 3;  // position within remainder
			unsigned bit_start = full_groups * 10;
			if (remainder_digits == 1) {
				return extract_dpd_remainder_digit(bit_start);
			} else { // remainder_digits == 2
				unsigned value = extract_dpd_remainder_pair(bit_start);
				return (rem_pos == 0) ? value % 10 : value / 10;
			}
		}
	}

	// DPD digit setting: set the i-th decimal digit
	constexpr void dpd_set_digit(unsigned i, unsigned d) {
		unsigned group = i / 3;
		unsigned pos_in_group = i % 3;
		unsigned full_groups = ndigits / 3;
		unsigned remainder_digits = ndigits % 3;

		if (group < full_groups) {
			unsigned bit_start = group * 10;
			uint16_t declet = extract_declet(bit_start);
			unsigned value = dpd_decode(declet);
			unsigned d2 = value % 10;
			unsigned d1 = (value / 10) % 10;
			unsigned d0 = (value / 100) % 10;
			if (pos_in_group == 0) d2 = d;
			else if (pos_in_group == 1) d1 = d;
			else d0 = d;
			store_declet(bit_start, dpd_encode(d0 * 100 + d1 * 10 + d2));
		} else {
			unsigned rem_pos = i - full_groups * 3;
			unsigned bit_start = full_groups * 10;
			if (remainder_digits == 1) {
				store_dpd_remainder_digit(bit_start, d);
			} else {
				unsigned value = extract_dpd_remainder_pair(bit_start);
				unsigned lo = value % 10, hi = value / 10;
				if (rem_pos == 0) lo = d; else hi = d;
				store_dpd_remainder_pair(bit_start, hi * 10 + lo);
			}
		}
	}

	/////////////////////////////////////////////////////////////////////////
	// magnitude-only comparison (unsigned)

	// digit-by-digit comparison of magnitude (MSD to LSD)
	static constexpr bool less_than_magnitude(const blockdecimal& lhs, const blockdecimal& rhs) {
		if constexpr (encoding == DecimalEncoding::BID) {
			// Compare the binary magnitudes as UNSIGNED integers. blockbinary's operator<
			// reads the top storage bit as a sign bit even for BinaryNumberType::Unsigned
			// (#1479), so every magnitude >= 2^(nbits-1) compared as negative: ordering was
			// wrong for about a quarter of all pairs, and long division exited early (518/52
			// gave 0) or never terminated (1/512) (#1474). BID is limited to 19 digits, so both
			// fit in uint64_t.
			return lhs.bb_to_uint64() < rhs.bb_to_uint64();
		} else {
			for (int i = static_cast<int>(ndigits) - 1; i >= 0; --i) {
				unsigned ld = lhs.digit(static_cast<unsigned>(i));
				unsigned rd = rhs.digit(static_cast<unsigned>(i));
				if (ld < rd) return true;
				if (ld > rd) return false;
			}
			return false; // equal
		}
	}
};

/////////////////////////////////////////////////////////////////////////
// free function: wide multiply returning 2*ndigits result

template<unsigned ndigits, DecimalEncoding encoding, typename bt>
constexpr blockdecimal<2 * ndigits, encoding, bt> wide_mul(
	const blockdecimal<ndigits, encoding, bt>& lhs,
	const blockdecimal<ndigits, encoding, bt>& rhs) {
	blockdecimal<2 * ndigits, encoding, bt> result;
	result.clear();
	for (unsigned i = 0; i < ndigits; ++i) {
		unsigned rd = rhs.digit(i);
		if (rd == 0) continue;
		unsigned carry = 0;
		for (unsigned j = 0; j < ndigits; ++j) {
			unsigned prod = lhs.digit(j) * rd + result.digit(i + j) + carry;
			result.setdigit(i + j, prod % 10);
			carry = prod / 10;
		}
		if (i + ndigits < 2 * ndigits) {
			result.setdigit(i + ndigits, carry);
		}
	}
	// propagate sign: negative if exactly one operand is negative
	if (!result.iszero()) {
		result.setsign(lhs.sign() != rhs.sign());
	}
	return result;
}

/////////////////////////////////////////////////////////////////////////
// binary arithmetic operators

template<unsigned N, DecimalEncoding E, typename BT>
constexpr blockdecimal<N, E, BT> operator+(const blockdecimal<N, E, BT>& lhs, const blockdecimal<N, E, BT>& rhs) {
	blockdecimal<N, E, BT> sum(lhs);
	sum += rhs;
	return sum;
}
template<unsigned N, DecimalEncoding E, typename BT>
constexpr blockdecimal<N, E, BT> operator-(const blockdecimal<N, E, BT>& lhs, const blockdecimal<N, E, BT>& rhs) {
	blockdecimal<N, E, BT> diff(lhs);
	diff -= rhs;
	return diff;
}
template<unsigned N, DecimalEncoding E, typename BT>
constexpr blockdecimal<N, E, BT> operator*(const blockdecimal<N, E, BT>& lhs, const blockdecimal<N, E, BT>& rhs) {
	blockdecimal<N, E, BT> product(lhs);
	product *= rhs;
	return product;
}
template<unsigned N, DecimalEncoding E, typename BT>
constexpr blockdecimal<N, E, BT> operator/(const blockdecimal<N, E, BT>& lhs, const blockdecimal<N, E, BT>& rhs) {
	blockdecimal<N, E, BT> quotient(lhs);
	quotient /= rhs;
	return quotient;
}
template<unsigned N, DecimalEncoding E, typename BT>
constexpr blockdecimal<N, E, BT> operator%(const blockdecimal<N, E, BT>& lhs, const blockdecimal<N, E, BT>& rhs) {
	blockdecimal<N, E, BT> remainder(lhs);
	remainder %= rhs;
	return remainder;
}

// type_tag and to_binary are in manipulators.hpp (#1334, #1473)

}} // namespace sw::universal
