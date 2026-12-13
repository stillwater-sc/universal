#pragma once
#include <universal/utility/exceptions.hpp>  // UNIVERSAL_HAS_EXCEPTIONS (#1925)
// EDECIMAL_THROW_DIVIDE_BY_ZERO: a division or remainder by zero throws
// edecimal_integer_divide_by_zero. edecimal has no NaN to carry the failure in the value, so it
// throws unless the application opts out, by setting this to 0 or, when this is not set,
// EDECIMAL_THROW_ARITHMETIC_EXCEPTION to 0. With it off, x / 0 and x % 0 are 0 and nothing is
// printed (#1894). Decided before the default below, so that an
// EDECIMAL_THROW_ARITHMETIC_EXCEPTION the application set is told apart from that default.
#if !defined(EDECIMAL_THROW_DIVIDE_BY_ZERO)
#if defined(EDECIMAL_THROW_ARITHMETIC_EXCEPTION)
#define EDECIMAL_THROW_DIVIDE_BY_ZERO EDECIMAL_THROW_ARITHMETIC_EXCEPTION
#else
// throw by default, unless the build has exceptions disabled (#1925)
#define EDECIMAL_THROW_DIVIDE_BY_ZERO UNIVERSAL_HAS_EXCEPTIONS
#endif
#endif
// EDECIMAL_THROW_ARITHMETIC_EXCEPTION: throw specific exceptions on the other arithmetic errors,
// left to the application to enable. The default lives here rather than in the edecimal.hpp umbrella,
// so that including core.hpp alone defines it as well (#1436).
#if !defined(EDECIMAL_THROW_ARITHMETIC_EXCEPTION)
// default is to use std::cerr as a signalling error
#define EDECIMAL_THROW_ARITHMETIC_EXCEPTION 0
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

#include <cstdint>       // uint8_t, the digit type
#include <cmath>         // std::isnan/std::isinf in convert_ieee754
#include <cassert>       // assert(), used by findMsd() and the helpers
#include <vector>        // std::vector, the base class
#include <algorithm>     // std::swap / std::equal / std::reverse
#include <utility>       // std::move
#include <iosfwd>        // std::ostream/std::istream in the friend declarations (#1334)
#include <string>        // std::string, used by parse() and operator=(const std::string&)
#include <cstdio>        // fprintf(stderr,...) for the diagnostics
// edecimal_impl.hpp: definition of adaptive precision decimal integer data type
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

// ALPHA feature: occurrence is NOT an official API for any of the Universal number systems
#if !defined(EDECIMAL_OPERATIONS_COUNT)
#define EDECIMAL_OPERATIONS_COUNT 0
#endif
#if EDECIMAL_OPERATIONS_COUNT
#include <ostream>       // printStats() calls ops.report(ostr), which needs the complete type
#include <universal/utility/occurrence.hpp>
#endif

namespace sw { namespace universal {

/// <summary>
/// Adaptive precision decimal integer number type
/// </summary>
/// The digits are managed as a vector with the digit for 10^0 stored at index 0, 10^1 stored at index 1, etc.
class edecimal : public std::vector<uint8_t> {
#if EDECIMAL_OPERATIONS_COUNT
	static bool enableAdd;
	static occurrence<edecimal> ops;
#endif
public:
	// Partial-constexpr surface (issue #746): edecimal inherits from
	// std::vector<uint8_t>, so any non-empty vector escapes constant
	// evaluation under C++20's transient-allocation rules.  The default
	// ctor uses is_constant_evaluated() to keep two parallel invariants:
	// at constant evaluation the vector is empty (canonical constexpr
	// zero, recognized by iszero() via the size() == 0 branch); at
	// runtime push_back(0) restores the historical "size() == 1, [0] == 0"
	// representation that comparison and arithmetic operators rely on.
	// Sign-only selectors/modifiers operate purely on the bool member and
	// are constexpr-clean.  All digit-mutating paths (setzero, setdigit,
	// arithmetic, conversion-out) remain non-constexpr until C++23.
	constexpr edecimal() noexcept : std::vector<uint8_t>(), negative{ false } {
		if (!std::is_constant_evaluated()) {
			push_back(0);
		}
	}

	constexpr edecimal(const edecimal&) = default;
	constexpr edecimal(edecimal&&) = default;

	constexpr edecimal& operator=(const edecimal&) = default;
	constexpr edecimal& operator=(edecimal&&) = default;

	// initializers for native types
	edecimal(char initial_value)                { *this = initial_value; }
	edecimal(short initial_value)               { *this = initial_value; }
	edecimal(int initial_value)                 { *this = initial_value; }
	edecimal(long initial_value)                { *this = initial_value; }
	edecimal(long long initial_value)           { *this = initial_value; }
	edecimal(unsigned char initial_value)       { *this = initial_value; }
	edecimal(unsigned short initial_value)      { *this = initial_value; }
	edecimal(unsigned int initial_value)        { *this = initial_value; }
	edecimal(unsigned long initial_value)       { *this = initial_value; }
	edecimal(unsigned long long initial_value)  { *this = initial_value; }
	edecimal(float initial_value)               { *this = initial_value; }
	edecimal(double initial_value)              { *this = initial_value; }


	// assignment operators for native types
	edecimal& operator=(const std::string& digits) {
		parse(digits);
		return *this;
	}
	edecimal& operator=(char rhs)               { return convert_integer(rhs);}
	edecimal& operator=(short rhs)              { return convert_integer(rhs);}
	edecimal& operator=(int rhs)                { return convert_integer(rhs);}
	edecimal& operator=(long rhs)               { return convert_integer(rhs);}
	edecimal& operator=(long long rhs)          { return convert_integer(rhs);}
	edecimal& operator=(unsigned char rhs)      { return convert_integer(rhs);}
	edecimal& operator=(unsigned short rhs)     { return convert_integer(rhs);}
	edecimal& operator=(unsigned int rhs)       { return convert_integer(rhs);}
	edecimal& operator=(unsigned long rhs)      { return convert_integer(rhs);}
	edecimal& operator=(unsigned long long rhs) { return convert_integer(rhs);}
	edecimal& operator=(float rhs)              { return convert_ieee754(rhs);}
	edecimal& operator=(double rhs)             { return convert_ieee754(rhs);}

#if LONG_DOUBLE_SUPPORT
	edecimal(long double initial_value)         { *this = initial_value; }
	edecimal& operator=(long double rhs)        { return convert_ieee754(rhs); }
#endif

	// arithmetic operators
	edecimal& operator+=(const edecimal& rhs) {
		edecimal _rhs(rhs);   // is this copy necessary? I introduced it to have a place to pad
		if (negative != rhs.negative) {  // different signs
			_rhs.setsign(!rhs.sign());
			return operator-=(_rhs);
		}
		else {
			// same sign implies this->negative is invariant
		}
		size_t l = size();
		size_t r = _rhs.size();
		// zero pad the shorter edecimal
		if (l < r) {
			insert(end(), r - l, 0);
		}
		else {
			_rhs.insert(_rhs.end(), l - r, 0);
		}
		edecimal::iterator lit = begin();
		edecimal::iterator rit = _rhs.begin();
		uint8_t carry = 0;
		for (; lit != end() || rit != _rhs.end(); ++lit, ++rit) {
			*lit += *rit + carry;
			if (*lit > 9) {
				carry = 1;
				*lit -= 10;
			}
			else {
				carry = 0;
			}
		}
		if (carry) push_back(1);
#if EDECIMAL_OPERATIONS_COUNT
		if (enableAdd) ++ops.add;
#endif
		return *this;
	}
	edecimal& operator-=(const edecimal& rhs) {
		edecimal _rhs(rhs);   // is this copy necessary? I introduced it to have a place to pad
		bool sign = this->sign();
		if (negative != rhs.negative) {
			_rhs.setsign(!rhs.sign());
			return operator+=(_rhs);
		}
		// largest value must be subtracted from
		size_t l = size();
		size_t r = _rhs.size();
		// zero pad the shorter edecimal
		if (l < r) {
			insert(end(), r - l, 0);
			std::swap(*this, _rhs);
			sign = !sign;
		}
		else if (r < l) {
			_rhs.insert(_rhs.end(), l - r, 0);
		}
		else {
			// the operands are the same size, thus we need to check their magnitude
			this->setpos();
			_rhs.setpos();
			if (*this < _rhs) {
				std::swap(*this, _rhs);
				sign = !sign;
			}
		}
		edecimal::iterator lit = begin();
		edecimal::iterator rit = _rhs.begin();
		uint8_t borrow = 0;
		for (; lit != end() || rit != _rhs.end(); ++lit, ++rit) {
			if (*rit > *lit - borrow) {
				*lit = static_cast<uint8_t>(10 + *lit - borrow - *rit);
				borrow = 1;
			}
			else {
				*lit = static_cast<uint8_t>(*lit - borrow - *rit);
				borrow = 0;
			}
		}
		if (borrow) std::fprintf(stderr, "can this happen?\n");
		unpad();
		if (this->iszero()) { // special case of zero having positive sign
			this->setpos();
		}
		else {
			this->setsign(sign);
		}
#if EDECIMAL_OPERATIONS_COUNT
		++ops.sub;
#endif
		return *this;
	}
	edecimal& operator*=(const edecimal& rhs) {
		// special case
		if (iszero() || rhs.iszero()) {
			setzero();
#if EDECIMAL_OPERATIONS_COUNT
			++ops.mul;
#endif
			return *this;
		}
		bool signOfFinalResult = (negative != rhs.negative) ? true : false;
		edecimal product;
#if EDECIMAL_OPERATIONS_COUNT
		enableAdd = false;
#endif
		// find the smallest edecimal to minimize the amount of work
		size_t l = size();
		size_t r = rhs.size();
		edecimal::const_iterator sit, bit; // sit = smallest iterator, bit = biggest iterator
		if (l < r) {
			int64_t position = 0;
			for (sit = begin(); sit != end(); ++sit) {
				edecimal partial_sum; partial_sum.clear(); // TODO: this is silly, create and immediately destruct to make the insert work
				partial_sum.insert(partial_sum.end(), r + position, 0);
				edecimal::iterator pit = partial_sum.begin() + position;
				uint8_t carry = 0;
				for (bit = rhs.begin(); bit != rhs.end() && pit != partial_sum.end(); ++bit, ++pit) {
					uint8_t digit = static_cast<uint8_t>(*sit * *bit + carry);
					*pit = static_cast<uint8_t>(digit % 10);
					carry = static_cast<uint8_t>(digit / 10);
				}
				if (carry) partial_sum.push_back(carry);
				product += partial_sum;
				//				std::cout << "partial sum " << partial_sum << " intermediate product " << product << std::endl;
				++position;
			}
		}
		else {
			int64_t position = 0;
			for (sit = rhs.begin(); sit != rhs.end(); ++sit) {
				edecimal partial_sum; partial_sum.clear(); // TODO: this is silly, create and immediately destruct to make the insert work
				partial_sum.insert(partial_sum.end(), l + position, 0);
				edecimal::iterator pit = partial_sum.begin() + position;
				uint8_t carry = 0;
				for (bit = begin(); bit != end() && pit != partial_sum.end(); ++bit, ++pit) {
					uint8_t digit = static_cast<uint8_t>(*sit * *bit + carry);
					*pit = static_cast<uint8_t>(digit % 10);
					carry = static_cast<uint8_t>(digit / 10);
				}
				if (carry) partial_sum.push_back(carry);
				product += partial_sum;
				//				std::cout << "partial sum " << partial_sum << " intermediate product " << product << std::endl;
				++position;
			}
		}
		product.unpad();
		*this = product;
		setsign(signOfFinalResult);
#if EDECIMAL_OPERATIONS_COUNT
		enableAdd = true;
		++ops.mul;
#endif
		return *this;
	}
	edecimal& operator/=(const edecimal& rhs) {
		*this = quotient(*this, rhs);
#if EDECIMAL_OPERATIONS_COUNT
		++ops.div;
#endif
		return *this;
	}
	edecimal& operator%=(const edecimal& rhs) {
		*this = remainder(*this, rhs);
#if EDECIMAL_OPERATIONS_COUNT
		++ops.rem;
#endif
		return *this;
	}
	edecimal& operator<<=(int shift) {
		if (shift == 0) return *this;
		if (shift < 0) {
			return operator>>=(-shift);
		}
		// zero stays a single digit: padding it gave 0000, which compared unequal to 0 (#1989)
		if (iszero()) return *this;
		// one insert for all the new low-order digits, not one per digit
		this->insert(this->begin(), static_cast<size_t>(shift), uint8_t{ 0 });
		return *this;
	}
	edecimal& operator>>=(int shift) {
		if (shift == 0) return *this;
		if (shift < 0) {
			return operator<<=(-shift);
		}
		if (signed(size()) <= shift) {
			this->setzero();
		}
		else {
			this->erase(this->begin(), this->begin() + shift);
		}
		return *this;
	}

	// unitary operators
	edecimal operator-() const {
		edecimal tmp(*this);
		// zero has no negative form: -0 compared unequal to 0 (#1989)
		if (!tmp.iszero()) tmp.setsign(!tmp.sign());
		return tmp;
	}
	edecimal operator++(int) { // postfix
		edecimal tmp(*this);
		edecimal one;
		one.setdigit(1);
		*this += one;
		return tmp;
	}
	edecimal& operator++() { // prefix
		edecimal one;
		one.setdigit(1);
		*this += one;
		return *this;
	}
	edecimal operator--(int) { // postfix
		edecimal tmp(*this);
		edecimal one;
		one.setdigit(1);
		*this -= one;
		return tmp;
	}
	edecimal& operator--() { // prefix
		edecimal one;
		one.setdigit(1);
		*this -= one;
		return *this;
	}

	// conversion operators: Maybe remove explicit, MTL compiles, but we have lots of double computation then
	explicit operator unsigned short()     const noexcept { return to_ushort(); }
	explicit operator unsigned int()       const noexcept { return to_uint(); }
	explicit operator unsigned long()      const noexcept { return to_ulong(); }
	explicit operator unsigned long long() const noexcept { return to_ulong_long(); }
	explicit operator short()              const noexcept { return to_short(); }
	explicit operator int()                const noexcept { return to_int(); }
	explicit operator long()               const noexcept { return to_long(); }
	explicit operator long long()          const noexcept { return to_long_long(); }
	explicit operator float()              const noexcept { return to_float(); }
	explicit operator double()             const noexcept { return to_double(); }
	explicit operator long double()        const noexcept { return to_long_double(); }

	// selectors
	// iszero() is constexpr-callable on the default-constructed (empty) state;
	// once any digit-mutating op runs, the vector heap-escapes and constexpr
	// usage is no longer permitted on the resulting object (C++20).
	constexpr bool iszero() const noexcept {
		if (size() == 0) return true;
		for (auto d : *this) {
			if (d != 0) return false;
		}
		return true;
	}
	constexpr bool sign() const noexcept { return negative; }
	constexpr bool isneg() const noexcept { return negative; }   // <  0
	constexpr bool ispos() const noexcept { return !negative; }  // >= 0

	// modifiers
	inline void setzero() { clear(); push_back(0); negative = false; }
	constexpr void setsign(bool sign) noexcept { negative = sign; }
	constexpr void setneg() noexcept { negative = true; }
	constexpr void setpos() noexcept { negative = false; }
	inline void setdigit(uint8_t d, bool sign = false) {
		assert(d <= 9); // test argument assumption
		clear();
		push_back(d);
		negative = sign && d != 0;   // no negative zero (#1989)
	}
	inline void setbits(uint64_t v) { *this = v; } // API to be consistent with the other number systems

	// remove any leading zeros from a edecimal representation
	void unpad() {
		int n = (int)size();
		for (int i = n - 1; i > 0; --i) {
			if (operator[](static_cast<size_t>(i)) == 0) {
				pop_back();
			}
			else {
				return;  // found the most significant digit
			}
		}
	}

	// read an ASCII decimal literal and make an edecimal value out of it.
	// Accepts integer, decimal-point, and scientific-notation forms:
	//   "42"          -> 42
	//   "-1000"       -> -1000
	//   "3.14e2"      -> 314
	//   "1.5e10"      -> 15'000'000'000
	//   "-3.14e+200"  -> -314 * 10^198
	// Rejects forms whose effective exponent is negative -- those carry
	// fractional digits that cannot be represented exactly as an integer.
	//   "3.14"        -> rejected (would lose the .14)
	//   "1.5e-100"    -> rejected
	bool parse(const std::string& _digits) {
		// Defensive cap on the resulting digit count.  scan_decimal_float
		// returns an int32 exponent, so an input like "1e2000000000" would
		// otherwise expand to two billion zeros (~2 GB of vector storage)
		// inside a parse call.  This bound caps the post-expansion size at
		// ~1 MiB of digit storage and keeps parse a cheap operation.  The
		// limit is far above any practical decimal literal a user would
		// type by hand or generate from a roundtrip.
		constexpr std::size_t MAX_DIGITS = 1u << 20;  // 1,048,576

		std::string digits(_digits);
		trim(digits);
		if (digits.empty()) return false;

		auto scan = sw::universal::string_parse::scan_decimal_float(digits);
		if (!scan.valid) return false;

		// Combined significand digits are the integer part followed by the
		// fractional part; the decimal point's position shifts the exponent.
		std::int64_t eff_exp = static_cast<std::int64_t>(scan.exp10)
		                     - static_cast<std::int64_t>(scan.frac_part.size());
		if (eff_exp < 0) return false;

		// Total digit count after expansion = int + frac + eff_exp trailing
		// zeros.  Reject if this would exceed the cap.  Use uint64 math so
		// the sum cannot overflow when eff_exp approaches INT32_MAX.
		std::uint64_t total_digits = static_cast<std::uint64_t>(scan.int_part.size())
		                           + static_cast<std::uint64_t>(scan.frac_part.size())
		                           + static_cast<std::uint64_t>(eff_exp);
		if (total_digits > MAX_DIGITS) return false;

		clear();
		reserve(static_cast<std::size_t>(total_digits));
		// Push significand digits in high-to-low order (matches the
		// pre-existing pattern), then reverse so _digits[0] holds 10^0.
		for (char c : scan.int_part)  push_back(static_cast<std::uint8_t>(c - '0'));
		for (char c : scan.frac_part) push_back(static_cast<std::uint8_t>(c - '0'));
		// Trailing zeros from the exponent: "1.5e10" with eff_exp = 9
		// becomes "15" + 9 zeros = "15000000000".
		insert(end(), static_cast<std::size_t>(eff_exp), std::uint8_t{0});

		// Empty significand (defensive; scan_decimal_float requires at least
		// one digit somewhere, so this shouldn't fire on valid output).
		if (empty()) push_back(0);

		std::reverse(begin(), end());
		// Strip high-order zeros so "0042" / "0.0042e4" stay normalized,
		// and any all-zero representation collapses to a single [0].
		unpad();
		setsign(scan.negative);
		// No negative zero: "-0", "-0.0e5", etc. all parse to +0.
		if (size() == 1 && operator[](0) == 0) setpos();
		return true;
	}

#if EDECIMAL_OPERATIONS_COUNT
	// reset the operation statistics
	void resetStats() {
		ops.reset();
	}
	void printStats(std::ostream& ostr) {
		ops.report(ostr);
	}
#endif

protected:
	// HELPER methods

	// conversion functions
	inline short              to_short()       const noexcept { return short(to_long_long()); }
	inline int                to_int()         const noexcept { return static_cast<int>(to_long_long()); }
	inline long               to_long()        const noexcept { return static_cast<long>(to_long_long()); }
	// the value modulo 2^64 is exact for every edecimal that fits 64 bits, signed or unsigned, and
	// wraps beyond: the accumulation is in unsigned arithmetic, where overflow is defined. A signed
	// long long accumulator overflowed (UB) on the magnitude 2^63 of INT64_MIN and on any value
	// above LLONG_MAX, so neither INT64_MIN nor a large unsigned value converted (#1908).
	inline unsigned long long to_ulong_long()  const noexcept {
		// Horner's method: accumulate from most-significant digit
		unsigned long long v = 0;
		for (edecimal::const_reverse_iterator rit = this->rbegin(); rit != this->rend(); ++rit) {
			v = v * 10u + static_cast<unsigned long long>(*rit);
		}
		return sign() ? 0ull - v : v;
	}
	// the same value as a long long: C++20 defines the unsigned-to-signed conversion as modular
	inline long long          to_long_long()   const noexcept { return static_cast<long long>(to_ulong_long()); }
	inline unsigned short     to_ushort()      const noexcept { return static_cast<unsigned short>(to_ulong_long()); }
	inline unsigned int       to_uint()        const noexcept { return static_cast<unsigned int>(to_ulong_long()); }
	inline unsigned long      to_ulong()       const noexcept { return static_cast<unsigned long>(to_ulong_long()); }
	inline float              to_float()       const noexcept {
		return static_cast<float>(to_double());
	}
	inline double             to_double()      const noexcept {
		// Accumulate via long double Horner's method to minimize
		// floating-point rounding error for large integers (fixes issue #205)
		return static_cast<double>(to_long_double());
	}
	inline long double        to_long_double() const noexcept {
		// Horner's method: accumulate from most-significant digit
		long double ld = 0.0l;
		for (edecimal::const_reverse_iterator rit = this->rbegin(); rit != this->rend(); ++rit) {
			ld = ld * 10.0l + *rit;
		}
		return sign() ? -ld : ld;
	}

	// Convert integer types to a edecimal representation
// TODO: needs SFINAE enable_if to constrain it to native integer types
	template<typename Ty>
	edecimal& convert_integer(Ty v) {
		using namespace std;
		//cout << numeric_limits<Ty>::digits << " max value " << numeric_limits<Ty>::max() << endl;
		bool sign = false;
		setzero(); // initialize the edecimal value to 0
		if (v == 0) return *this;
		// the magnitude in the unsigned type: negating a signed v overflowed (UB) for the minimum,
		// whose magnitude, 2^63 for INT64_MIN, has no signed representation (#1908)
		using Unsigned = std::make_unsigned_t<Ty>;
		Unsigned u = static_cast<Unsigned>(v);
		if constexpr (numeric_limits<Ty>::is_signed) {
			if (v < 0) {
				sign = true; // negative number
				u = static_cast<Unsigned>(Unsigned(0) - u);
			}
		}
		// IMPORTANT: can't use initializer or assignment operator as it would yield 
		// an infinite loop calling convert_integer. So we need to construct the
		// edecimal from first principals
		edecimal base; // can't use base(1) semantics here as it would cause an infinite loop
		base.clear();
		base.push_back(1);
		while (u) { // minimum loop iterations; exits when no bits left
			if (u & Unsigned(1)) {
				*this += base;
			}
			base += base;
			u = static_cast<Unsigned>(u >> 1);
		}
		// lastly, set the sign
		setsign(sign);
		return *this;
	}
	template<typename Ty>
	edecimal& convert_ieee754(Ty rhs) {
#if LONG_DOUBLE_SUPPORT
		if constexpr (std::is_same_v<Ty, long double>) {
			return convert_long_double(rhs);
		}
#endif
		clear();
		// edecimal has no NaN or infinity: both convert to 0, as they do for einteger, erational and
		// the long double path below. Before #1989 the bits of inf were read as a finite value (2^128
		// for float, 2^1024 for double) and NaN became a large positive value.
		if (std::isnan(rhs) || std::isinf(rhs) || (rhs <= 0.5 && rhs >= -0.5)) {
			return *this = 0;
		}
		else {
			// The magnitude is built positive and the sign applied at the end: setting negative here,
			// before the += below built the value, dropped it, so -2.5 converted to 2 and -3 to 3.
			const bool isNegative = (rhs < -0.5);
			negative = false;

			bool s{ false };
			uint64_t unbiasedExponent{ 0 };
			uint64_t fraction{ 0 };
			uint64_t bits{ 0 };
			extractFields(rhs, s, unbiasedExponent, fraction, bits);
			// TODO: subnormals

			fraction |= (1ull << ieee754_parameter<Ty>::fbits); // add in the hidden bit
			// scale up by fbits, convert, and then scale back
			uint64_t mask = 0x1;
			edecimal base; // can't use base(1) semantics here as it would cause an infinite loop
			base[0] = 1;
//			int i = 0;
			while (fraction) { // minimum loop iterations; exits when no bits left
//				std::cout << std::setw(3) << i++ << "  base : " << base << '\n';
				if (fraction & mask) {
					*this += base;
				}
				base += base;
				fraction >>= 1;
			}
//			std::cout << "upconversion : " << *this << " : final bit value: " << base << '\n';
			int scale = static_cast<int>(unbiasedExponent) - ieee754_parameter<Ty>::bias; // original scale of the number
			int upScale = ieee754_parameter<Ty>::fbits;
			int correction = upScale - scale;
//			std::cout << "correction = " << correction << " scale = " << scale << " upscale = " << upScale << '\n';
			if (correction >= 0) {
				edecimal downConvert;
				downConvert[0] = 1;
				for (int i = 0; i < correction; ++i) downConvert += downConvert;
//				std::cout << "downConvert : " << downConvert << '\n';
				// divide the factor out
				*this /= downConvert;
			}
			else {
				edecimal upConvert;
				upConvert[0] = 1;
				for (int i = 0; i < -correction; ++i) upConvert += upConvert;
//				std::cout << "upConvert : " << upConvert << '\n';
				// multiply to add the missing factor
				*this *= upConvert;
			}
			if (!iszero()) negative = isNegative;
		}
		return *this;
	}

#if LONG_DOUBLE_SUPPORT
	// a long double from all of its significand, truncated toward zero as the path above does:
	// extractFields() gives only its leading 64 bits, and 2^100 + 1 on IEEE binary128 came out as
	// 2^100 + 2^37 (#1517)
	edecimal& convert_long_double(long double rhs) {
		clear();
		if (rhs != rhs || std::isinf(rhs) || (rhs <= 0.5l && rhs >= -0.5l)) return *this = 0;
		long_double_significand sig(rhs);
		int shift = sig.scale() + 1;  // |rhs| = 0.w0 w1 ... * 2^shift
		edecimal two64(4294967296ull);
		two64 *= two64;
		edecimal magnitude(0ull);
		while (!sig.empty() && shift > 0) {  // the words below 2^0 are truncated away
			magnitude *= two64;
			magnitude += edecimal(static_cast<unsigned long long>(sig.next()));
			shift -= 64;
		}
		edecimal power(1ull), two(2ull);  // 2^|shift|
		for (int k = (shift < 0 ? -shift : shift); k > 0; k >>= 1) {
			if (k & 1) power *= two;
			two *= two;
		}
		if (shift >= 0) magnitude *= power;
		else magnitude /= power;
		*this = magnitude;
		if (!iszero()) negative = sig.negative();
		return *this;
	}
#endif

private:
	// sign-magnitude number: indicate if number is positive or negative
	bool negative;

	friend std::ostream& operator<<(std::ostream& ostr, const edecimal& d);
	friend std::istream& operator>>(std::istream& istr, edecimal& d);

	// edecimal - edecimal logic operators
	friend bool operator==(const edecimal& lhs, const edecimal& rhs);
	friend bool operator!=(const edecimal& lhs, const edecimal& rhs);
	friend bool operator<(const edecimal& lhs, const edecimal& rhs);
	friend bool operator>(const edecimal& lhs, const edecimal& rhs);
	friend bool operator<=(const edecimal& lhs, const edecimal& rhs);
	friend bool operator>=(const edecimal& lhs, const edecimal& rhs);
};

////////////////// helper functions

// find the order of the most significant digit, precondition edecimal is unpadded
inline int findMsd(const edecimal& v) {
	int msd = int(v.size()) - 1;
	if (msd == 0 && v == 0) return -1; // no significant digit found, all digits are zero
	assert(v.at(static_cast<size_t>(msd)) != 0); // indicates the edecimal wasn't unpadded
	return msd;
}


////////////////// DECIMAL operators

/// edecimal binary arithmetic operators

// binary addition of edecimal numbers
inline edecimal operator+(const edecimal& lhs, const edecimal& rhs) {
	edecimal sum = lhs;
	sum += rhs;
	return sum;
}
// binary subtraction of edecimal numbers
inline edecimal operator-(const edecimal& lhs, const edecimal& rhs) {
	edecimal diff = lhs;
	diff -= rhs;
	return diff;
}
// binary mulitplication of edecimal numbers
inline edecimal operator*(const edecimal& lhs, const edecimal& rhs) {
	edecimal mul = lhs;
	mul *= rhs;
	return mul;
}
// binary division of edecimal numbers
inline edecimal operator/(const edecimal& lhs, const edecimal& rhs) {
	edecimal ratio = lhs;
	ratio /= rhs;
	return ratio;
}
// binary remainder of edecimal numbers
inline edecimal operator%(const edecimal& lhs, const edecimal& rhs) {
	edecimal remainder = lhs;
	remainder %= rhs;
	return remainder;
}
// binary left shift
inline edecimal operator<<(const edecimal& lhs, int shift) {
	edecimal d(lhs);
	return d <<= shift;
}
// binary right shift
inline edecimal operator>>(const edecimal& lhs, int shift) {
	edecimal d(lhs);
	return d >>= shift;
}
/// logic operators

	// edecimal - edecimal logic operators
// equality test
inline bool operator==(const edecimal& lhs, const edecimal& rhs) {
	if (lhs.size() != rhs.size()) return false;
	bool areEqual = std::equal(lhs.begin(), lhs.end(), rhs.begin()) && lhs.sign() == rhs.sign();
	return areEqual;
}
// inequality test
inline bool operator!=(const edecimal& lhs, const edecimal& rhs) {
	return !operator==(lhs, rhs);
}
// less-than test
inline bool operator<(const edecimal& lhs, const edecimal& rhs) {
	if (lhs.sign() != rhs.sign()) {
		return lhs.sign() ? true : false;
	}

	// signs are the same
	// this logic assumes that there is no padding in the operands
	size_t l = lhs.size();
	size_t r = rhs.size();
	if (l < r) return lhs.sign() ? false : true;
	if (l > r) return lhs.sign() ? true : false;
	// numbers are the same size, need to compare magnitude
	edecimal::const_reverse_iterator ritl = lhs.rbegin();
	edecimal::const_reverse_iterator ritr = rhs.rbegin();
	for (; ritl != lhs.rend() || ritr != rhs.rend(); ++ritl, ++ritr) {
		if (*ritl < *ritr) return lhs.sign() ? false : true;
		if (*ritl > *ritr) return lhs.sign() ? true : false;
		// if the digits are equal we need to check the next set
	}
	// at this point we know the two operands are the same
	return false;
}
// greater-than test
inline bool operator>(const edecimal& lhs, const edecimal& rhs) {
	return operator<(rhs, lhs);
}
// less-or-equal test
inline bool operator<=(const edecimal& lhs, const edecimal& rhs) {
	return operator<(lhs, rhs) || operator==(lhs, rhs);
}
// greater-or-equal test
inline bool operator>=(const edecimal& lhs, const edecimal& rhs) {
	return !operator<(lhs, rhs);
}

// edecimal - long logic operators
inline bool operator==(const edecimal& lhs, long rhs) {
	return lhs == edecimal(rhs);
}
inline bool operator!=(const edecimal& lhs, long rhs) {
	return !operator==(lhs, edecimal(rhs));
}
inline bool operator< (const edecimal& lhs, long rhs) {
	return operator<(lhs, edecimal(rhs));
}
inline bool operator> (const edecimal& lhs, long rhs) {
	return operator< (edecimal(rhs), lhs);
}
inline bool operator<=(const edecimal& lhs, long rhs) {
	return operator< (lhs, edecimal(rhs)) || operator==(lhs, edecimal(rhs));
}
inline bool operator>=(const edecimal& lhs, long rhs) {
	return !operator<(lhs, edecimal(rhs));
}

// long - edecimal logic operators
inline bool operator==(long lhs, const edecimal& rhs) {
	return edecimal(lhs) == rhs;
}
inline bool operator!=(long lhs, const edecimal& rhs) {
	return !operator==(edecimal(lhs), rhs);
}
inline bool operator< (long lhs, const edecimal& rhs) {
	return operator<(edecimal(lhs), rhs);
}
inline bool operator> (long lhs, const edecimal& rhs) {
	return operator< (rhs, edecimal(lhs));   // it was lhs < rhs: 3 > edecimal(5) was true (#2207)
}
inline bool operator<=(long lhs, const edecimal& rhs) {
	return operator< (edecimal(lhs), rhs) || operator==(edecimal(lhs), rhs);
}
inline bool operator>=(long lhs, const edecimal& rhs) {
	return !operator<(edecimal(lhs), rhs);
}

///////////////////////////////////////////////////////////////////////
// 
// find largest multiplier of rhs being less or equal to lhs by subtraction; assumes 0*rhs <= lhs <= 9*rhs 
inline edecimal findLargestMultiple(const edecimal& lhs, const edecimal& rhs) {
	// check argument assumption	assert(0 <= lhs && lhs >= 9 * rhs);
	edecimal remainder = lhs;
	remainder.setpos();
	edecimal multiplier;
	multiplier.setdigit(0);
	for (int i = 0; i <= 11; ++i) {  // function works for 9 into 99, just as an aside
		if (remainder > 0) {
			remainder -= rhs;
			++multiplier;
		}
		else {
			if (remainder < 0) {  // we went too far
				--multiplier;
			}
			// else implies remainder is 0										
			break;
		}
	}
	return multiplier;
}


///////////////////////
// decintdiv_t for edecimal to capture quotient and remainder during long division
struct decintdiv {
	edecimal quot; // quotient
	edecimal rem;  // remainder
};

// divide integer edecimal a and b and return result argument
inline decintdiv decint_divide(const edecimal& _a, const edecimal& _b) {
	if (_b.iszero()) {
#if EDECIMAL_THROW_DIVIDE_BY_ZERO
		throw edecimal_integer_divide_by_zero{};
#else
		// opted out of the exception: the long division below must not run with a zero
		// divisor, so quotient and remainder are 0
		decintdiv zeroed;
		zeroed.quot = 0;
		zeroed.rem = 0;
		return zeroed;
#endif // EDECIMAL_THROW_DIVIDE_BY_ZERO
	}
	// generate the absolute values to do long division 
	bool a_negative = _a.sign();
	bool b_negative = _b.sign();
	bool result_negative = (a_negative ^ b_negative);
	edecimal a(_a); a.setpos();
	edecimal b(_b); b.setpos();
	decintdiv divresult;
	if (a < b) {
		divresult.quot = 0;
		divresult.rem = _a; // a % b = a when a / b = 0
		return divresult; // a / b = 0 when b > a
	}
	// initialize the long division
	edecimal accumulator = a;
	// prepare the subtractand
	edecimal subtractand = b;
	int msd_b = findMsd(b);
	int msd_a = findMsd(a);
	int shift = msd_a - msd_b;
	subtractand <<= shift;
	// long division: the quotient digits come out most significant first, so collect them and
	// store them reversed once, instead of inserting each one at the front of the quotient
	std::vector<uint8_t> qdigits;
	qdigits.reserve(static_cast<size_t>(shift) + 1);
	for (int i = shift; i >= 0; --i) {
		if (subtractand <= accumulator) {
			edecimal multiple = findLargestMultiple(accumulator, subtractand);
			accumulator -= multiple * subtractand;
			qdigits.push_back(static_cast<uint8_t>(int(multiple)));
		}
		else {
			qdigits.push_back(0);
		}
		subtractand >>= 1;
		if (subtractand == 0) break;
	}
	// least significant digit first, then moved into the quotient's digit vector: no copy. (An
	// assign() from reverse iterators drew a gcc 13 -Wstringop-overflow false positive, an error
	// under -Werror in the noexceptions build.)
	std::reverse(qdigits.begin(), qdigits.end());
	static_cast<std::vector<uint8_t>&>(divresult.quot) = std::move(qdigits);
	if (result_negative) {
		divresult.quot.setneg();   // |a| >= |b| here, so the quotient is not zero
	}
	// the remainder takes the sign of the dividend; the negation leaves the zero remainder of an
	// exact division positive (-6 % 3 was -0, which compared unequal to 0, #1989)
	if (_a < 0) {
		divresult.rem = -accumulator;
	}
	else {
		divresult.rem = accumulator;
	}
	divresult.quot.unpad();
	divresult.rem.unpad();
	return divresult;
}

// return quotient of a edecimal integer division
inline edecimal quotient(const edecimal& _a, const edecimal& _b) {
	return decint_divide(_a, _b).quot;
}
// return remainder of a edecimal integer division
inline edecimal remainder(const edecimal& _a, const edecimal& _b) {
	return decint_divide(_a, _b).rem;
}

}} // namespace sw::universal

