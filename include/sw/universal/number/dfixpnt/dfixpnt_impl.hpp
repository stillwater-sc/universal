#pragma once
// dfixpnt_impl.hpp: implementation of a decimal fixed-point number type
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <array>
#include <string>       // std::string: assign() and to_string() stay in the core
#include <cstdint>
#include <cmath>
#include <cassert>
#include <limits>
#include <type_traits>

// supporting types and functions
#include <universal/number/shared/specific_value_encoding.hpp>
#include <universal/number/shared/decimal_encoding.hpp>
#include <universal/number/shared/decimal_bits.hpp>
#include <universal/number/shared/integer_cast.hpp>   // the integer-cast rule (#2104)
#include <universal/utility/directives.hpp>           // LONG_DOUBLE_SUPPORT

// exceptions
#include <universal/number/dfixpnt/exceptions.hpp>

////////////////////////////////////////////////////////////////////////////////////////
///  BEHAVIORAL COMPILATION SWITCHES
///
/// These default here rather than in the dfixpnt.hpp umbrella, so that a translation unit
/// which includes core.hpp directly gets the same defaults (#1334, #1436). They MUST stay
/// above the blockdecimal include below: the blockdecimal building block reads its own
/// BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION, and dfixpnt forwards its choice to it.
/// Defining either macro before any dfixpnt header still wins.
#if !defined(DFIXPNT_THROW_ARITHMETIC_EXCEPTION)
// default is to write a diagnostic to stderr for signalling an error
#define DFIXPNT_THROW_ARITHMETIC_EXCEPTION 0
#if !defined(BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION)
#define BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION 0
#endif
#else
// for the blockdecimal building block assume the same behavior as requested for dfixpnt
#if !defined(BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION)
#define BLOCKDECIMAL_THROW_ARITHMETIC_EXCEPTION DFIXPNT_THROW_ARITHMETIC_EXCEPTION
#endif
#endif
#include <universal/utility/exceptions_check.hpp>  // reject a throw switch without exceptions (#1925)

// the building block
#include <universal/internal/blockdecimal/blockdecimal.hpp>

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {

// arithmetic policy constants (same as fixpnt, constexpr bool with internal linkage)
// Modulo and Saturate are already defined in fixpnt_impl.hpp; guard against redefinition
#ifndef SW_UNIVERSAL_MODULO_SATURATE_DEFINED
#define SW_UNIVERSAL_MODULO_SATURATE_DEFINED
constexpr bool Modulo   = true;
constexpr bool Saturate = !Modulo;
#endif

// dfixpnt: a signed decimal fixed-point number
//
// _ndigits  : total number of decimal digits
// _radix    : number of fractional digits (digits after the decimal point)
// _encoding : decimal encoding format (BCD default)
// _arithmetic : Modulo (true) or Saturate (false) overflow behavior
// bt        : block type for underlying storage
//
// Value = (-1)^sign * _block * 10^(-radix)
// Example: dfixpnt<8,3> has 8 total digits, 3 fractional -> range +/-99999.999
template<unsigned _ndigits, unsigned _radix,
         DecimalEncoding _encoding = DecimalEncoding::BCD,
         bool _arithmetic = Modulo, typename bt = uint8_t>
class dfixpnt {
public:
	static_assert(_ndigits > 0, "dfixpnt requires at least 1 digit");
	static_assert(_ndigits >= _radix, "dfixpnt: ndigits must be >= radix (fractional digits)");

	static constexpr unsigned  ndigits    = _ndigits;
	static constexpr unsigned  radix      = _radix;
	static constexpr unsigned  idigits    = ndigits - radix;  // integer digits
	static constexpr DecimalEncoding encoding = _encoding;
	static constexpr bool      arithmetic = _arithmetic;
	using BlockType = bt;

	// constructors - trivial for trivial constructibility
	dfixpnt() = default;
	dfixpnt(const dfixpnt&) = default;
	dfixpnt(dfixpnt&&) = default;
	dfixpnt& operator=(const dfixpnt&) = default;
	dfixpnt& operator=(dfixpnt&&) = default;

	// specific value constructor
	constexpr dfixpnt(const SpecificValue code) : _sign{ false }, _block{} {
		switch (code) {
		case SpecificValue::infpos:
		case SpecificValue::maxpos:
			maxpos();
			break;
		case SpecificValue::minpos:
			minpos();
			break;
		case SpecificValue::qnan:
		case SpecificValue::snan:
		case SpecificValue::nar:
		case SpecificValue::zero:
		default:
			zero();
			break;
		case SpecificValue::minneg:
			minneg();
			break;
		case SpecificValue::infneg:
		case SpecificValue::maxneg:
			maxneg();
			break;
		}
	}

	// constructors from native integer types
	constexpr dfixpnt(signed char iv)        : _sign{false}, _block{} { *this = static_cast<long long>(iv); }
	constexpr dfixpnt(short iv)              : _sign{false}, _block{} { *this = static_cast<long long>(iv); }
	constexpr dfixpnt(int iv)                : _sign{false}, _block{} { *this = static_cast<long long>(iv); }
	constexpr dfixpnt(long iv)               : _sign{false}, _block{} { *this = static_cast<long long>(iv); }
	constexpr dfixpnt(long long iv)          : _sign{false}, _block{} { *this = iv; }
	constexpr dfixpnt(char iv)               : _sign{false}, _block{} { *this = static_cast<long long>(iv); }
	constexpr dfixpnt(unsigned short iv)     : _sign{false}, _block{} { *this = static_cast<unsigned long long>(iv); }
	constexpr dfixpnt(unsigned int iv)       : _sign{false}, _block{} { *this = static_cast<unsigned long long>(iv); }
	constexpr dfixpnt(unsigned long iv)      : _sign{false}, _block{} { *this = static_cast<unsigned long long>(iv); }
	constexpr dfixpnt(unsigned long long iv) : _sign{false}, _block{} { *this = iv; }

	// constructors from floating-point types
	constexpr dfixpnt(float iv)  : _sign{false}, _block{} { *this = static_cast<double>(iv); }
	// C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
	// carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
	template<stdfloat_type Real>
	constexpr dfixpnt(Real v) : dfixpnt(static_cast<stdfloat_carrier_t<Real>>(v)) {}
	template<stdfloat_type Real>
	constexpr dfixpnt& operator=(Real v) { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
	template<stdfloat_type Real> requires stdfloat_convertible<dfixpnt, Real, false>
	explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
	constexpr dfixpnt(double iv) : _sign{false}, _block{} { *this = iv; }
#if LONG_DOUBLE_SUPPORT
	constexpr dfixpnt(long double iv) : _sign{false}, _block{} { *this = iv; }
#endif

	/////////////////////////////////////////////////////////////////////////
	// assignment operators for native types

	constexpr dfixpnt& operator=(long long rhs) {
		clear();
		uint64_t value;
		if (rhs < 0) {
			_sign = true;
			// avoid -LLONG_MIN signed overflow: compute unsigned magnitude safely
			value = static_cast<uint64_t>(-(rhs + 1)) + 1ull;
		} else {
			_sign = false;
			value = static_cast<uint64_t>(rhs);
		}
		// the integer portion starts at digit position 'radix'
		for (unsigned i = 0; i < idigits && value > 0; ++i) {
			_block.setdigit(radix + i, static_cast<unsigned>(value % 10));
			value /= 10;
		}
		saturate_integer_overflow(value != 0);
		return *this;
	}

	constexpr dfixpnt& operator=(unsigned long long rhs) {
		clear();
		_sign = false;
		uint64_t value = rhs;
		for (unsigned i = 0; i < idigits && value > 0; ++i) {
			_block.setdigit(radix + i, static_cast<unsigned>(value % 10));
			value /= 10;
		}
		saturate_integer_overflow(value != 0);
		return *this;
	}

	// a double is exactly m * 2^e, so it has a finite decimal expansion: the result is that value rounded
	// once to radix fraction digits, to nearest with ties away from zero, on the magnitude. A magnitude of
	// 10^idigits or more saturates to all nines with the sign, as does an infinity; NaN gives 0. The digits
	// come from exact decimal arithmetic on m * 10^radix (doubling it e times, or halving it -e times with
	// the dropped bits kept for the rounding), not from a double product, which rounds once v * 10^radix
	// reaches 2^53 (#2076).
	constexpr dfixpnt& operator=(double rhs) {
		clear();
		// std::isnan is not constexpr in C++20; use a NaN-safe equivalent
		// (NaN is the only value not equal to itself).
		if (rhs != rhs || rhs == 0.0) return *this;
		const bool negative = (rhs < 0.0);
		if (negative) rhs = -rhs;
		if (rhs > std::numeric_limits<double>::max()) return saturated(negative);   // an infinity

		const dyadic d = decompose(rhs);
		if (assign_dyadic_fast(d, negative)) return *this;
		return assign_dyadic(d, negative);
	}

#if LONG_DOUBLE_SUPPORT
	// a long double exactly, rounded half away from zero as a double is, digit by digit from its
	// significand (a value a double holds gives what the double conversion gives)
	constexpr dfixpnt& operator=(long double rhs) {
		clear();
		if (rhs != rhs || rhs == 0.0L) return *this;
		const bool negative = (rhs < 0.0L);
		if (negative) rhs = -rhs;
		if (rhs > std::numeric_limits<long double>::max()) return saturated(negative);   // an infinity
		constexpr long double two63 = 9223372036854775808.0L;   // 2^63
		constexpr long double two64 = 2.0L * two63;
		constexpr long double two32 = 4294967296.0L;
		int e = 0;
		while (rhs >= two64 * two32) { rhs /= two32; e += 32; }
		while (rhs >= two64) { rhs *= 0.5L; ++e; }
		while (rhs < two63 / two32) { rhs *= two32; e -= 32; }
		while (rhs < two63) { rhs *= 2.0L; --e; }
		// the significand in 64-bit chunks, most significant first, every bit of it, then rounded once:
		// x87 (64 bits) takes one chunk, binary128 (113) two. A sticky bit kept only the top 64 bits, so
		// dfixpnt<21,20>(1 + 2^-65 L) was 1.00000000000000000011. An IBM double-double holds its low
		// double up to ~2100 bits below the high one: a sticky bit at any fixed position can sit above
		// a fine decimal grid (1 + 2^-200 into dfixpnt<46,45>), and a decimal half-unit is not dyadic,
		// so only the whole low part rounds correctly (CodeRabbit on #2258).
		long_decimal_work w{};
		long double rest = rhs;                                    // [2^63, 2^64)
		for (unsigned chunk = 0; chunk < long_double_chunks; ++chunk) {
			const std::uint64_t c = static_cast<std::uint64_t>(rest);   // the next 64 bits
			rest -= static_cast<long double>(c);                   // exact: [0, 1)
			if (chunk > 0) {
				for (int k = 0; k < 64; ++k) double_digits(w);
				e -= 64;
			}
			add_at_radix(w, c);
			if (rest == 0.0L) break;
			rest *= two64;
		}
		return round_work(w, e, negative);
	}
#endif

	constexpr dfixpnt& operator=(signed char rhs)        { return *this = static_cast<long long>(rhs); }
	constexpr dfixpnt& operator=(short rhs)              { return *this = static_cast<long long>(rhs); }
	constexpr dfixpnt& operator=(int rhs)                { return *this = static_cast<long long>(rhs); }
	constexpr dfixpnt& operator=(long rhs)               { return *this = static_cast<long long>(rhs); }
	constexpr dfixpnt& operator=(char rhs)               { return *this = static_cast<long long>(rhs); }
	constexpr dfixpnt& operator=(unsigned short rhs)     { return *this = static_cast<unsigned long long>(rhs); }
	constexpr dfixpnt& operator=(unsigned int rhs)       { return *this = static_cast<unsigned long long>(rhs); }
	constexpr dfixpnt& operator=(unsigned long rhs)      { return *this = static_cast<unsigned long long>(rhs); }
	constexpr dfixpnt& operator=(float rhs)              { return *this = static_cast<double>(rhs); }

	/////////////////////////////////////////////////////////////////////////
	// conversion operators

	// Integer casts follow the library's integer-cast rule (shared/integer_cast.hpp, #2104), as
	// fixpnt's do (#2111): truncate toward zero, saturate past the range to +-max(), an unsigned
	// type to [0, max() - 1], a negative value to 0. They wrapped: int(5000000000) was 705032704,
	// and a negative value cast to unsigned long long was 2^64 - |x| (#2258).
	constexpr explicit operator signed char() const        { return to_integer<signed char>(); }
	constexpr explicit operator short() const              { return to_integer<short>(); }
	constexpr explicit operator int() const                { return to_integer<int>(); }
	constexpr explicit operator long() const               { return to_integer<long>(); }
	constexpr explicit operator long long() const          { return to_integer<long long>(); }
	constexpr explicit operator char() const               { return to_integer<char>(); }
	constexpr explicit operator unsigned char() const      { return to_integer<unsigned char>(); }
	constexpr explicit operator unsigned short() const     { return to_integer<unsigned short>(); }
	constexpr explicit operator unsigned int() const       { return to_integer<unsigned int>(); }
	constexpr explicit operator unsigned long() const      { return to_integer<unsigned long>(); }
	constexpr explicit operator unsigned long long() const { return to_integer<unsigned long long>(); }
	// correctly rounded, to nearest with ties to even; float is rounded once, not through double
	constexpr explicit operator float() const { return static_cast<float>(to_binary<24, -126, 127>()); }
	constexpr explicit operator double() const { return to_double(); }
#if LONG_DOUBLE_SUPPORT
	// to a long double: the correctly rounded double, so it carries double's precision (#2258: there was
	// no conversion, so generic code that casts to long double did not compile). Past double's range,
	// where a long double with a wider exponent range still holds the value, digit by digit in long
	// double, each step rounded once: 10^309 was an infinity on x87 (CodeRabbit on #2258).
	constexpr explicit operator long double() const {
		const double d = to_double();
		if constexpr (std::numeric_limits<long double>::max_exponent > std::numeric_limits<double>::max_exponent) {
			const bool outside = (d > std::numeric_limits<double>::max()) || (d < -std::numeric_limits<double>::max()) ||
			                     (d < std::numeric_limits<double>::min() && d > -std::numeric_limits<double>::min());
			if (outside && !_block.iszero()) {
				long double ip = 0.0L, fp = 0.0L;
				for (unsigned i = ndigits; i > radix; --i) ip = 10.0L * ip + static_cast<long double>(_block.digit(i - 1));
				for (unsigned i = 0; i < radix; ++i) fp = (fp + static_cast<long double>(_block.digit(i))) / 10.0L;
				const long double v = ip + fp;
				return _sign ? -v : v;
			}
		}
		return static_cast<long double>(d);
	}
#endif

	/////////////////////////////////////////////////////////////////////////
	// arithmetic operators

	// prefix increment and decrement: x +- 1 in a magnitude one digit wider, then Saturate clamps and
	// Modulo keeps the low digits, as += does. With no integer digits (dfixpnt<3,3>) 1 itself is past
	// the range, but x +- 1 need not be: ++(-0.5) is 0.5. They were no-ops there (#2258).
	constexpr dfixpnt& operator++() { step_by_one(false); return *this; }
	// postfix increment
	constexpr dfixpnt operator++(int) {
		dfixpnt tmp(*this);
		++(*this);
		return tmp;
	}
	// prefix decrement
	constexpr dfixpnt& operator--() { step_by_one(true); return *this; }
	// postfix decrement
	constexpr dfixpnt operator--(int) {
		dfixpnt tmp(*this);
		--(*this);
		return tmp;
	}

	// unary negation
	constexpr dfixpnt operator-() const {
		dfixpnt result(*this);
		if (!result.iszero()) result._sign = !result._sign;
		return result;
	}

	// addition
	constexpr dfixpnt& operator+=(const dfixpnt& rhs) {
		if (_sign == rhs._sign) {
			// same sign: add the magnitudes one digit wider, so the carry out of the top digit is
			// kept; then Saturate clamps and Modulo drops it (#2112: blockdecimal += dropped it, so
			// the Saturate clamp never fired and 99.99 + 1 was 0.99)
			blockdecimal<ndigits + 1, DecimalEncoding::BCD, bt> sum, addend;
			sum.clear();
			addend.clear();
			for (unsigned i = 0; i < ndigits; ++i) {
				sum.setdigit(i, _block.digit(i));
				addend.setdigit(i, rhs._block.digit(i));
			}
			sum += addend;
			set_magnitude(sum, _sign);
		} else {
			// different signs: subtract smaller magnitude from larger
			if (_block < rhs._block) {
				// |rhs| > |this|: result takes rhs sign
				auto tmp = rhs._block;
				tmp -= _block;
				_block = tmp;
				_sign = rhs._sign;
			} else if (rhs._block < _block) {
				// |this| > |rhs|: result keeps this sign
				_block -= rhs._block;
			} else {
				// equal magnitudes: result is +0
				clear();
			}
		}
		return *this;
	}

	// subtraction
	constexpr dfixpnt& operator-=(const dfixpnt& rhs) {
		dfixpnt neg(rhs);
		if (!neg.iszero()) neg._sign = !neg._sign;
		return *this += neg;
	}

	// multiplication
	constexpr dfixpnt& operator*=(const dfixpnt& rhs) {
		bool result_sign = _sign != rhs._sign;

		// wide multiply: 2*ndigits product, built in BCD as += and /= build theirs. In the operand's
		// encoding, BID's 19-digit limit failed to compile from 10 digits up (#2258)
		blockdecimal<ndigits, DecimalEncoding::BCD, bt> a, b;
		a.clear();
		b.clear();
		for (unsigned i = 0; i < ndigits; ++i) {
			a.setdigit(i, _block.digit(i));
			b.setdigit(i, rhs._block.digit(i));
		}
		auto wide_result = wide_mul(a, b);

		// the product has 2*radix fractional digits; we need to shift right by 'radix'
		// to get back to ndigits.radix format, rounding half away from zero on the magnitude, as
		// the conversions do (#2112, decided; it truncated): the first dropped digit decides
		const bool roundUp = (radix > 0) && wide_result.digit(radix > 0 ? radix - 1 : 0) >= 5;
		wide_result.shift_right(radix);
		if (roundUp) increment(wide_result);   // below 10^(2 ndigits - radix): no carry out

		set_magnitude(wide_result, result_sign);   // Saturate clamps, Modulo keeps the low digits
		return *this;
	}

	// division
	constexpr dfixpnt& operator/=(const dfixpnt& rhs) {
		if (rhs.iszero()) {
#if DFIXPNT_THROW_ARITHMETIC_EXCEPTION
			throw dfixpnt_divide_by_zero();
#else
			// the fixpnt rule (#1894, #2152): Saturate gives maxpos or maxneg by the dividend's sign,
			// Modulo gives 0, and nothing is printed. It returned the dividend unchanged and wrote a
			// line to stderr.
			if constexpr (arithmetic) {
				setzero();
			}
			else {
				if (_sign) maxneg(); else maxpos();
			}
			return *this;
#endif
		}
		bool result_sign = _sign != rhs._sign;

		// upscale the dividend by 10^(radix + 1): the quotient then carries one digit below the
		// result's lsb, and with ties away from zero that digit alone decides the rounding (a
		// fraction of 1/2 or more is a digit of 5 or more), as the conversions do (#2112, decided;
		// it truncated). The width holds every quotient, so Saturate sees an overflow (it wrapped).
		constexpr unsigned W = 2 * ndigits + 1;
		blockdecimal<W, DecimalEncoding::BCD, bt> scaled_dividend, divisor;
		scaled_dividend.clear();
		divisor.clear();
		for (unsigned i = 0; i < ndigits; ++i) {
			scaled_dividend.setdigit(i + radix + 1, _block.digit(i));
			divisor.setdigit(i, rhs._block.digit(i));
		}

		// long division
		scaled_dividend /= divisor;
		const bool roundUp = scaled_dividend.digit(0) >= 5;
		scaled_dividend.shift_right(1);
		if (roundUp) increment(scaled_dividend);   // at most 10^(ndigits + radix): no carry out

		set_magnitude(scaled_dividend, result_sign);   // Saturate clamps, Modulo keeps the low digits
		return *this;
	}

private:
	// x + 1 (down = false) or x - 1 (down = true), from the magnitudes one digit wider
	constexpr void step_by_one(bool down) {
		blockdecimal<ndigits + 1, DecimalEncoding::BCD, bt> a, one;
		a.clear();
		one.clear();
		for (unsigned i = 0; i < ndigits; ++i) a.setdigit(i, _block.digit(i));
		one.setdigit(radix, 1);                              // radix <= ndigits: inside the wider magnitude
		if (_sign == down) {                                 // x and the step have one sign: |x| + 1
			a += one;
			set_magnitude(a, _sign);
		}
		else if (a < one) {                                  // the step crosses zero: 1 - |x|, of the step's sign
			one -= a;
			set_magnitude(one, down);
		}
		else {                                               // |x| - 1, of x's sign
			a -= one;
			set_magnitude(a, _sign);
		}
	}

	// a magnitude of up to W digits into this dfixpnt with the given sign: past ndigits digits,
	// Saturate clamps to all nines and Modulo keeps the low ndigits (#2112). Zero is +0.
	template<unsigned W, DecimalEncoding E>
	constexpr void set_magnitude(const blockdecimal<W, E, bt>& m, bool negative) {
		bool overflow = false;
		for (unsigned i = ndigits; i < W; ++i) {
			if (m.digit(i) != 0) { overflow = true; break; }
		}
		_block.clear();
		if (overflow && !arithmetic) {
			_block.maxval();
		}
		else {
			for (unsigned i = 0; i < ndigits && i < W; ++i) _block.setdigit(i, m.digit(i));
		}
		_sign = negative && !_block.iszero();
	}
	// add 1 to a magnitude
	template<unsigned W, DecimalEncoding E>
	static constexpr void increment(blockdecimal<W, E, bt>& m) {
		for (unsigned i = 0; i < W; ++i) {
			const unsigned d = m.digit(i);
			if (d < 9) { m.setdigit(i, d + 1); return; }
			m.setdigit(i, 0);
		}
	}
	// an integer with digits left over past idigits: Saturate clamps to all nines with the sign,
	// as operator=(double) does; Modulo keeps the low digits (#2112: both wrapped). Zero is +0.
	constexpr void saturate_integer_overflow(bool overflow) {
		if constexpr (!arithmetic) {
			if (overflow) _block.maxval();
		}
		if (_block.iszero()) _sign = false;
	}

public:
	/////////////////////////////////////////////////////////////////////////
	// digit access (public for manipulators)

	constexpr unsigned digit(unsigned i) const { return _block.digit(i); }
	constexpr void setdigit(unsigned i, unsigned d) { _block.setdigit(i, d); }

	/////////////////////////////////////////////////////////////////////////
	// queries

	constexpr bool iszero() const { return _block.iszero(); }
	constexpr bool sign() const { return _sign; }
	constexpr bool ispos() const { return !_sign && !iszero(); }
	constexpr bool isneg() const { return _sign; }
	constexpr bool isinteger() const {
		for (unsigned i = 0; i < radix; ++i) {
			if (_block.digit(i) != 0) return false;
		}
		return true;
	}

	/////////////////////////////////////////////////////////////////////////
	// modifiers

	constexpr void setsign(bool s) { _sign = s; }

	constexpr void clear() {
		_sign = false;
		_block.clear();
	}
	constexpr void setzero() { clear(); }

	// set to specific extremes
	constexpr dfixpnt& zero() {
		clear();
		return *this;
	}
	constexpr dfixpnt& minpos() {
		clear();
		_block.setdigit(0, 1);
		return *this;
	}
	constexpr dfixpnt& maxpos() {
		clear();
		_block.maxval();
		return *this;
	}
	constexpr dfixpnt& minneg() {
		clear();
		_sign = true;
		_block.setdigit(0, 1);
		return *this;
	}
	constexpr dfixpnt& maxneg() {
		clear();
		_sign = true;
		_block.maxval();
		return *this;
	}

	/////////////////////////////////////////////////////////////////////////
	// string I/O

	// is str a decimal: an optional sign, then digits with at most one '.', and at least one digit
	static constexpr bool is_decimal_text(const std::string& str) {
		std::size_t pos = (!str.empty() && (str[0] == '-' || str[0] == '+')) ? 1 : 0;
		bool digit = false, dot = false;
		for (; pos < str.size(); ++pos) {
			const char c = str[pos];
			if (c >= '0' && c <= '9') digit = true;
			else if (c == '.' && !dot) dot = true;
			else return false;
		}
		return digit;
	}

	// parse a decimal string like "123.456" or "-0.01". Malformed text leaves 0 (#2112: any
	// character was taken as a digit, so "abc" was 123.00); parse() reports it.
	dfixpnt& assign(const std::string& str) {
		clear();
		if (!is_decimal_text(str)) return *this;

		size_t pos = 0;
		if (str[0] == '-') {
			_sign = true;
			pos = 1;
		} else if (str[0] == '+') {
			pos = 1;
		}

		// find decimal point
		size_t dot_pos = str.find('.', pos);

		// parse integer part
		std::string int_part;
		if (dot_pos != std::string::npos) {
			int_part = str.substr(pos, dot_pos - pos);
		} else {
			int_part = str.substr(pos);
		}

		// parse fractional part
		std::string frac_part;
		if (dot_pos != std::string::npos) {
			frac_part = str.substr(dot_pos + 1);
		}

		// fill integer digits (from LSD to MSD)
		for (int i = static_cast<int>(int_part.size()) - 1, d = 0; i >= 0 && d < static_cast<int>(idigits); --i, ++d) {
			unsigned digit_val = static_cast<unsigned>(int_part[static_cast<size_t>(i)] - '0');
			_block.setdigit(radix + static_cast<unsigned>(d), digit_val);
		}
		// a nonzero integer digit past idigits: Saturate clamps, Modulo drops it (#2112: Saturate
		// assign("123.45") into dfixpnt<4,2> was 23.45; CodeRabbit on #2119)
		bool integerOverflow = false;
		for (std::size_t i = 0; i + idigits < int_part.size(); ++i) {
			if (int_part[i] != '0') { integerOverflow = true; break; }
		}
		if constexpr (!arithmetic) {
			if (integerOverflow) {
				_block.maxval();
				return *this;   // the sign is kept; maxval is not zero
			}
		}

		// fill fractional digits (from MSD to LSD)
		for (unsigned i = 0; i < radix && i < frac_part.size(); ++i) {
			unsigned digit_val = static_cast<unsigned>(frac_part[i] - '0');
			_block.setdigit(radix - 1 - i, digit_val);
		}
		// excess fraction digits round half away from zero, as the conversion from a double and * and
		// / do (USER decision on #2152): the first dropped digit decides. Text truncated, so
		// assign("0.999") on dfixpnt<4,2> was 0.99 while dfixpnt(0.999) was 1.00. The carry can pass
		// the integer digits: Saturate clamps, Modulo drops it.
		if (frac_part.size() > radix && frac_part[radix] >= '5') {
			blockdecimal<ndigits + 1, DecimalEncoding::BCD, bt> m;
			m.clear();
			for (unsigned i = 0; i < ndigits; ++i) m.setdigit(i, _block.digit(i));
			increment(m);
			const bool negative = _sign;
			set_magnitude(m, negative);
		}

		if (_block.iszero()) _sign = false;
		return *this;
	}

	// convert to string with decimal point
	std::string to_string() const {
		std::string s;
		if (_sign) s += '-';

		// integer part
		bool leading = true;
		for (int i = static_cast<int>(ndigits) - 1; i >= static_cast<int>(radix); --i) {
			unsigned d = _block.digit(static_cast<unsigned>(i));
			if (leading && d == 0 && i > static_cast<int>(radix)) continue;
			leading = false;
			s += static_cast<char>('0' + d);
		}
		if (leading) s += '0'; // all integer digits were zero

		if (radix > 0) {
			s += '.';
			for (int i = static_cast<int>(radix) - 1; i >= 0; --i) {
				s += static_cast<char>('0' + _block.digit(static_cast<unsigned>(i)));
			}
		}
		return s;
	}

	/////////////////////////////////////////////////////////////////////////
	// stream I/O

	// operator<< and operator>> are in iostream.hpp: they need only the public to_string()
	// and assign(), so they are free function templates, not friends (#1334)

	/////////////////////////////////////////////////////////////////////////
	// comparison operators

	friend constexpr bool operator==(const dfixpnt& lhs, const dfixpnt& rhs) {
		if (lhs.iszero() && rhs.iszero()) return true; // +0 == -0
		if (lhs._sign != rhs._sign) return false;
		return lhs._block == rhs._block;
	}
	friend constexpr bool operator!=(const dfixpnt& lhs, const dfixpnt& rhs) {
		return !(lhs == rhs);
	}
	friend constexpr bool operator<(const dfixpnt& lhs, const dfixpnt& rhs) {
		if (lhs.iszero() && rhs.iszero()) return false;
		if (lhs._sign && !rhs._sign) return true;   // neg < pos
		if (!lhs._sign && rhs._sign) return false;   // pos > neg
		if (!lhs._sign) {
			// both positive: compare magnitudes
			return lhs._block < rhs._block;
		}
		// both negative: larger magnitude is smaller value
		return rhs._block < lhs._block;
	}
	friend constexpr bool operator>(const dfixpnt& lhs, const dfixpnt& rhs) {
		return rhs < lhs;
	}
	friend constexpr bool operator<=(const dfixpnt& lhs, const dfixpnt& rhs) {
		// dfixpnt has no NaN, but follow the #797 NaN-safe pattern for uniformity.
		return operator<(lhs, rhs) || operator==(lhs, rhs);
	}
	friend constexpr bool operator>=(const dfixpnt& lhs, const dfixpnt& rhs) {
		return operator>(lhs, rhs) || operator==(lhs, rhs);
	}

	// access to internal block (for testing/debug)
	constexpr const blockdecimal<ndigits, _encoding, bt>& block() const { return _block; }

private:
	bool _sign;
	blockdecimal<ndigits, _encoding, bt> _block;

	// Convert to long long (truncates fractional part), clamped to
	// [LLONG_MIN, LLONG_MAX].  The previous LSD-first accumulator with
	// scale *= 10 overflowed long long for idigits >= 19 (10^19 already
	// exceeds LLONG_MAX) -- UB at runtime, hard compile error in a
	// constant expression.  Switch to MSD-first Horner with per-step
	// overflow detection in unsigned long long, then clamp on cast.
	// Matches blockdecimal::to_long_long.
	// the integer part, truncated toward zero, by the integer-cast rule: past 64 bits or the
	// type's range it saturates, and a negative value into an unsigned type is 0
	template<typename Integer>
	constexpr Integer to_integer() const {
		std::uint64_t mag = 0;
		bool overflow = false;
		for (unsigned i = ndigits; i > radix; --i) {           // most significant digit first
			const unsigned d = _block.digit(i - 1);
			if (mag > (std::numeric_limits<std::uint64_t>::max() - d) / 10u) { overflow = true; break; }
			mag = 10u * mag + d;
		}
		return integer_from_magnitude<Integer>(_sign, overflow, mag);
	}

	// convert to double, correctly rounded
	constexpr double to_double() const { return to_binary<53, -1022, 1023>(); }

	// Exact decimal arithmetic for the conversions to and from binary floating-point (#2076). The work
	// register holds ndigits + 20 digits, least significant first: room for m * 10^radix with m < 2^53
	// (16 digits above the radix), for a carry, and for a 63-bit integer part above the radix.
	static constexpr unsigned work_digits = ndigits + 20u;
	using decimal_work = std::array<std::uint8_t, work_digits>;
	// for a long double: room for every chunk of its significand above the radix, 20 digits a chunk.
	// x87 and binary128 hold at most 128 contiguous bits; any other long double (IBM double-double)
	// may spread its bits over its whole exponent range
	static constexpr unsigned long_double_chunks =
		(std::numeric_limits<long double>::digits <= 64) ? 1u :
		(std::numeric_limits<long double>::digits == 113) ? 2u :
		static_cast<unsigned>(std::numeric_limits<long double>::max_exponent - std::numeric_limits<long double>::min_exponent +
		                      std::numeric_limits<long double>::digits) / 64u + 2u;
	using long_decimal_work = std::array<std::uint8_t, work_digits + 20u * long_double_chunks>;

	// a finite positive double as m * 2^e with an integer m in [2^52, 2^53). A product with a power of two
	// is exact while it stays a normal double, and a doubling is always exact, subnormals included.
	struct dyadic { std::uint64_t m; int e; };
	static constexpr dyadic decompose(double v) {
		constexpr double two52 = 4503599627370496.0;       // 2^52
		constexpr double two53 = 9007199254740992.0;       // 2^53
		constexpr double two32 = 4294967296.0;              // 2^32
		int e = 0;
		while (v >= two53 * two32) { v /= two32; e += 32; } // stays >= 2^53: exact
		while (v >= two53) { v *= 0.5; ++e; }
		while (v < two52 / two32) { v *= two32; e -= 32; }  // stays < 2^52: exact
		while (v < two52) { v *= 2.0; --e; }
		return { static_cast<std::uint64_t>(v), e };
	}

	// m 2^e, digit by digit: m in decimal at the radix, then doubled e times or halved -e times, the
	// last bit dropped deciding the rounding, half away from zero
	constexpr dfixpnt& assign_dyadic(const dyadic& d, bool negative) {
		decimal_work w{};
		add_at_radix(w, d.m);                               // m < 2^64: at most 20 digits, above the radix
		return round_work(w, d.e, negative);
	}

	// w 2^e, with w an integer held at the radix: doubled e times or halved -e times, the last bit
	// dropped deciding the rounding, half away from zero
	template<std::size_t W>
	constexpr dfixpnt& round_work(std::array<std::uint8_t, W>& w, int e, bool negative) {
		if (e >= 0) {
			if (beyond_storage(w)) return saturated(negative);
			for (int k = 0; k < e; ++k) {
				double_digits(w);
				if (beyond_storage(w)) return saturated(negative);
			}
		}
		else {
			bool half = false;                              // the last bit dropped: the rounding bit
			for (int k = 0; k < -e; ++k) {
				if (all_zero(w)) { half = false; break; }   // only zeros are left to drop
				half = halve_digits(w);
			}
			if (half) {                                     // ties away from zero: the sticky bits do not matter
				for (std::size_t i = 0; i < W; ++i) {
					if (w[i] < 9u) { ++w[i]; break; }
					w[i] = 0;
				}
			}
			if (beyond_storage(w)) return saturated(negative);   // halving could leave it above storage
		}
		for (unsigned i = 0; i < ndigits; ++i) _block.setdigit(i, w[i]);
		_sign = negative && !_block.iszero();               // a magnitude that rounds to 0 is +0
		return *this;
	}

	// v * 2^k, exactly, for a result that is representable: every intermediate keeps the bits of v, and its
	// last bit weighs no less than the result's
	static constexpr double scale2(double v, int k) {
		constexpr double two32 = 4294967296.0;
		for (; k >= 32; k -= 32) v *= two32;
		for (; k <= -32; k += 32) v /= two32;
		for (; k > 0; --k) v *= 2.0;
		for (; k < 0; ++k) v *= 0.5;
		return v;
	}

	// The fast paths (#2098). m 2^e 10^radix = m 5^radix 2^(e + radix), and N 10^-radix = N / (5^radix
	// 2^radix): with 5^radix below 2^63 (radix <= 27) and the integers involved within 64 bits, both
	// conversions are a 64 x 64 -> 128-bit product or a 128 / 64-bit quotient, with the same exact
	// result as the digit-serial arithmetic below, which is O(bits x digits) and remains for the rest.
	struct u128 { std::uint64_t hi; std::uint64_t lo; };
	static constexpr u128 mul64(std::uint64_t a, std::uint64_t b) {
		const std::uint64_t a0 = a & 0xFFFFFFFFull, a1 = a >> 32;
		const std::uint64_t b0 = b & 0xFFFFFFFFull, b1 = b >> 32;
		const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
		const std::uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFull) + (p10 & 0xFFFFFFFFull);
		return { p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32), (mid << 32) | (p00 & 0xFFFFFFFFull) };
	}
	static constexpr std::uint64_t pow5(unsigned k) {
		std::uint64_t v = 1;
		for (unsigned i = 0; i < k; ++i) v *= 5u;
		return v;
	}
	static constexpr unsigned bitlength(std::uint64_t v) {
		unsigned b = 0;
		for (; v != 0; v >>= 1) ++b;
		return b;
	}
	// (hi 2^64 + lo) / d and its remainder. Pre: hi < d < 2^63, so the quotient fits 64 bits
	static constexpr std::uint64_t div128(std::uint64_t hi, std::uint64_t lo, std::uint64_t d, std::uint64_t& rem) {
		std::uint64_t r = hi, q = 0;
		for (int i = 63; i >= 0; --i) {
			r = (r << 1) | ((lo >> i) & 1u);
			q <<= 1;
			if (r >= d) { r -= d; q |= 1u; }
		}
		rem = r;
		return q;
	}
	static constexpr std::uint64_t pow10(unsigned k) {
		std::uint64_t v = 1;
		for (unsigned i = 0; i < k; ++i) v *= 10u;
		return v;
	}

	// m 2^e rounded to radix fraction digits, ties away from zero, when the scaled value fits 64 bits;
	// false leaves the conversion to the digit-serial path
	constexpr bool assign_dyadic_fast(const dyadic& d, bool negative) {
		if constexpr (radix > 27u) {
			(void)d; (void)negative;
			return false;
		}
		else {
			const u128 P = mul64(d.m, pow5(radix));            // m 5^radix, below 2^116
			const int k = d.e + static_cast<int>(radix);        // the value is P 2^k
			std::uint64_t N = 0;
			if (k >= 0) {
				if (P.hi != 0 || k >= 64 || (k > 0 && (P.lo >> (64 - k)) != 0)) return false;
				N = P.lo << k;
			}
			else {
				const int sh = -k;
				if (sh >= 128) N = 0;                           // below 2^-11: rounds to 0
				else {                                          // sh >= 1: the bit at 2^(sh - 1) rounds
					bool half = false;
					if (sh >= 64) {
						N = (sh == 64) ? P.hi : (P.hi >> (sh - 64));
						half = (((sh == 64) ? (P.lo >> 63) : (P.hi >> (sh - 65))) & 1u) != 0;
					}
					else {
						if ((P.hi >> sh) != 0) return false;
						N = (P.lo >> sh) | (P.hi << (64 - sh));
						half = ((P.lo >> (sh - 1)) & 1u) != 0;
					}
					// the carry out of 64 bits is unreachable from a double (#2133): it needs
					// floor(P / 2^sh) == 2^64 - 1 with the round bit set, P in
					// [(2^65 - 1) 2^(sh - 1), 2^65 2^(sh - 1)), and an exhaustive search over every
					// radix <= 27 and every sh finds no P = m 5^radix with m < 2^53 there. The guard
					// stays, as the digit-serial path is correct for any input.
					if (half) { ++N; if (N == 0) return false; }
				}
			}
			if constexpr (ndigits < 20u) {
				if (N >= pow10(ndigits)) { saturated(negative); return true; }
			}
			for (unsigned i = 0; i < ndigits && N != 0; ++i) {
				_block.setdigit(i, static_cast<unsigned>(N % 10u));
				N /= 10u;
			}
			_sign = negative && !_block.iszero();
			return true;
		}
	}

	// the magnitude as (Q + f) 2^-s with Q in [2^62, 2^63), sticky = (f != 0), when it has at most 19
	// digits; false leaves it to the digit-serial path
	constexpr bool scaled_fast(std::uint64_t& Q, int& s, bool& sticky) const {
		if constexpr (radix > 27u) {
			(void)Q; (void)s; (void)sticky;
			return false;
		}
		else {
			std::uint64_t N = 0;
			for (unsigned i = ndigits; i-- > 0;) {
				const unsigned dg = _block.digit(i);
				if (N == 0 && dg == 0) continue;
				if (N > (0xFFFFFFFFFFFFFFFFull - dg) / 10u) return false;
				N = 10u * N + dg;
			}
			const std::uint64_t D = pow5(radix);
			int t = 62 + static_cast<int>(bitlength(D)) - static_cast<int>(bitlength(N));
			for (int pass = 0; pass < 2; ++pass, ++t) {
				std::uint64_t hi = 0, lo = 0;
				bool lost = false;
				if (t >= 64) { hi = N << (t - 64); lo = 0; if (t > 64 && (N >> (128 - t)) != 0) return false; }
				else if (t > 0) { hi = N >> (64 - t); lo = N << t; }
				else if (t == 0) { lo = N; }
				else { lo = N >> (-t); lost = (N & ((1ull << (-t)) - 1u)) != 0; }
				std::uint64_t rem = 0;
				const std::uint64_t q = div128(hi, lo, D, rem);
				if (q >= (1ull << 62) || pass == 1) {
					Q = q;
					s = t + static_cast<int>(radix);
					sticky = lost || rem != 0;
					return true;
				}
			}
			return false;
		}
	}

	template<std::size_t W>
	static constexpr bool all_zero(const std::array<std::uint8_t, W>& w) {
		for (std::size_t i = 0; i < W; ++i) if (w[i] != 0) return false;
		return true;
	}
	// a magnitude of 10^ndigits or more
	template<std::size_t W>
	static constexpr bool beyond_storage(const std::array<std::uint8_t, W>& w) {
		for (std::size_t i = ndigits; i < W; ++i) if (w[i] != 0) return true;
		return false;
	}
	// w += m 10^radix, for a w whose digits from radix + 20 up leave room for the carry
	template<std::size_t W>
	static constexpr void add_at_radix(std::array<std::uint8_t, W>& w, std::uint64_t m) {
		unsigned carry = 0;
		for (std::size_t i = radix; i < W && (m != 0 || carry != 0); ++i) {
			const unsigned v = w[i] + static_cast<unsigned>(m % 10u) + carry;
			w[i] = static_cast<std::uint8_t>(v % 10u);
			carry = v / 10u;
			m /= 10u;
		}
	}
	template<std::size_t W>
	static constexpr void double_digits(std::array<std::uint8_t, W>& w) {
		unsigned carry = 0;
		for (std::size_t i = 0; i < W; ++i) {
			const unsigned v = 2u * w[i] + carry;
			w[i] = static_cast<std::uint8_t>(v % 10u);
			carry = v / 10u;
		}
	}
	// w = floor(w / 2); returns the bit dropped
	template<std::size_t W>
	static constexpr bool halve_digits(std::array<std::uint8_t, W>& w) {
		unsigned rem = 0;
		for (std::size_t i = W; i-- > 0;) {
			const unsigned v = 10u * rem + w[i];
			w[i] = static_cast<std::uint8_t>(v / 2u);
			rem = v % 2u;
		}
		return rem != 0;
	}
	// the digits from position radix up, as an integer, when there are at most 19 of them
	static constexpr std::uint64_t integer_part(const decimal_work& w) {
		std::uint64_t v = 0;
		for (unsigned i = work_digits; i-- > radix;) v = 10u * v + w[i];
		return v;
	}
	static constexpr unsigned top_digit(const decimal_work& w) {      // the index of the highest nonzero digit
		for (unsigned i = work_digits; i-- > 0;) if (w[i] != 0) return i;
		return 0;
	}

	constexpr dfixpnt& saturated(bool negative) {
		clear();
		for (unsigned i = 0; i < ndigits; ++i) _block.setdigit(i, 9);
		_sign = negative;
		return *this;
	}

	// The value rounded to nearest, ties to even, into a binary format with p significand bits, normal
	// exponents emin .. emax and subnormals below 2^emin; returned as the double that holds it exactly, or
	// an infinity beyond the format's largest value. The magnitude N 10^-radix is scaled by a power of two
	// into an integer Q in [2^62, 2^63) plus a fraction, exactly, in decimal: N is doubled s times, or its
	// integer part halved; then Q is rounded to the format's grid with the fraction as sticky bits.
	template<unsigned p, int emin, int emax>
	constexpr double to_binary() const {
		static_assert(p >= 2u && p <= 53u && emin >= -1022 && emax <= 1023, "to_binary: a format a double holds");
		if (_block.iszero()) return 0.0;
		std::uint64_t Q = 0;
		int s = 0;                                          // the magnitude is (Q + fraction) * 2^-s
		bool sticky = false;
		if (!scaled_fast(Q, s, sticky)) {
			decimal_work w{};
			for (unsigned i = 0; i < ndigits; ++i) w[i] = static_cast<std::uint8_t>(_block.digit(i));
			constexpr std::uint64_t two62 = 1ull << 62;
			constexpr std::uint64_t two63 = 1ull << 63;
			if (top_digit(w) >= radix + 19u || integer_part(w) >= two63) {
				// at least 2^63: drop the fraction digits, then halve the integer part below 2^63
				for (unsigned i = 0; i < radix; ++i) {
					if (w[i] != 0) sticky = true;
					w[i] = 0;
				}
				while (top_digit(w) >= radix + 19u || integer_part(w) >= two63) {
					decimal_work q{};                           // halve the integer part, which starts at radix
					unsigned rem = 0;
					for (unsigned i = work_digits; i-- > radix;) {
						const unsigned v = 10u * rem + w[i];
						q[i] = static_cast<std::uint8_t>(v / 2u);
						rem = v % 2u;
					}
					if (rem != 0) sticky = true;
					w = q;
					--s;
				}
			}
			else {
				// below 2^63: double until the integer part reaches 2^62
				while (integer_part(w) < two62) {
					double_digits(w);
					++s;
				}
				for (unsigned i = 0; i < radix; ++i) if (w[i] != 0) { sticky = true; break; }
			}
			Q = integer_part(w);                                // in [2^62, 2^63)
		}
		const int E = 62 - s;                               // the exponent of the leading bit
		if (E > emax) return _sign ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity();
		const int lsb = ((E > emin) ? E : emin) - static_cast<int>(p) + 1;   // the weight of the format's last bit
		const int shift = lsb + s;                          // the bits of Q below that weight, at least 9
		std::uint64_t R = 0;
		if (shift <= 63) {
			R = Q >> shift;
			const bool round = ((Q >> (shift - 1)) & 1u) != 0;
			const bool rest = sticky || (Q & ((1ull << (shift - 1)) - 1u)) != 0;
			if (round && (rest || (R & 1u) != 0)) ++R;
		}
		// else Q 2^-s is below half of the smallest subnormal: it rounds to 0
		if (R == 0) return _sign ? -0.0 : 0.0;
		int top = lsb;                                      // the exponent of R's leading bit
		for (std::uint64_t r = R; r > 1u; r >>= 1) ++top;
		if (top > emax) return _sign ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity();
		const double v = scale2(static_cast<double>(R), lsb);   // R <= 2^p: exact
		return _sign ? -v : v;
	}
};

/////////////////////////////////////////////////////////////////////////
// binary arithmetic operators (non-member)

template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt>
operator+(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& lhs,
          const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& rhs) {
	dfixpnt<ndigits, radix, encoding, arithmetic, bt> result(lhs);
	result += rhs;
	return result;
}

template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt>
operator-(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& lhs,
          const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& rhs) {
	dfixpnt<ndigits, radix, encoding, arithmetic, bt> result(lhs);
	result -= rhs;
	return result;
}

template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt>
operator*(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& lhs,
          const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& rhs) {
	dfixpnt<ndigits, radix, encoding, arithmetic, bt> result(lhs);
	result *= rhs;
	return result;
}

template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt>
operator/(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& lhs,
          const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& rhs) {
	dfixpnt<ndigits, radix, encoding, arithmetic, bt> result(lhs);
	result /= rhs;
	return result;
}

// parse a decimal string into v: true on success; on malformed text v is left unchanged (#2112)
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt>
bool parse(const std::string& number, dfixpnt<ndigits, radix, encoding, arithmetic, bt>& v) {
	using D = dfixpnt<ndigits, radix, encoding, arithmetic, bt>;
	if (!D::is_decimal_text(number)) return false;
	v.assign(number);
	return true;
}

}} // namespace sw::universal
