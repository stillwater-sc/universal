#pragma once
// microfloat_impl.hpp: definition of the microfloat number system for MX/OCP element types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <string>
#include <iosfwd>       // std::ostream/std::istream in the stream-operator declarations (#1334)
#include <string>       // std::string, returned by the text layer's builders
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>
#include <type_traits>

#include <universal/utility/bit_cast.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>
#include <universal/number/shared/nan_encoding.hpp>
#include <universal/number/shared/infinite_encoding.hpp>
#include <universal/number/shared/integer_cast.hpp>
#include <universal/number/microfloat/microfloat_fwd.hpp>
#include <universal/number/microfloat/exceptions.hpp>

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {

// microfloat: a lightweight floating-point type for MX/OCP block formats
// Template parameters:
//   _nbits       - total number of bits (4, 6, or 8)
//   _es          - number of exponent bits
//   _hasInf      - whether the type supports IEEE-like infinity
//   _hasNaN      - whether the type supports NaN encoding
//   _isSaturating - whether overflow saturates to maxpos/maxneg
template<unsigned _nbits, unsigned _es, bool _hasInf, bool _hasNaN, bool _isSaturating>
class microfloat {
	static_assert(_nbits <= 8, "microfloat is limited to 8 bits");
	static_assert(_es < _nbits, "exponent bits must be less than total bits");
	static_assert(_es >= 1, "need at least 1 exponent bit");

	// HELPER methods

	// the IEEE-like infinity encoding: all-ones exponent, zero fraction.
	// Only meaningful when hasInf; setinf() and setoverflow() both reach it.
	constexpr void set_infinite_encoding(bool sign) noexcept {
		_bits = exponent_mask;
		if (sign) _bits |= sign_mask;
		_bits &= bitmask;
	}

	// Every source is rounded once (#2098 sweep, #2096). A double, a long double or a wide integer
	// is first narrowed to float with round-to-odd: float keeps 24 bits, at least two more than any
	// microfloat significand, so the RNE in from_float() then rounds as if from the source itself.
	// A plain cast rounded to nearest twice: e4m3(1.0625 + 1e-12) came out 1.0, not 1.125.
	template<typename SignedInt,
		typename = typename std::enable_if< std::is_integral<SignedInt>::value, SignedInt >::type>
	constexpr microfloat& convert_signed(SignedInt v) noexcept {
		const bool negative = (v < 0);
		const std::uint64_t u = static_cast<std::uint64_t>(static_cast<long long>(v));   // two's complement
		const float f = odd_float_from_uint64(negative ? (0ull - u) : u);
		from_float(negative ? -f : f);
		return *this;
	}
	template<typename UnsignedInt,
		typename = typename std::enable_if< std::is_integral<UnsignedInt>::value, UnsignedInt >::type>
	constexpr microfloat& convert_unsigned(UnsignedInt v) noexcept {
		if constexpr (std::is_signed_v<UnsignedInt>) {   // operator=(char) lands here, and char may be signed
			return convert_signed(v);
		}
		else {
			from_float(odd_float_from_uint64(static_cast<std::uint64_t>(v)));
			return *this;
		}
	}
	template<typename Real,
		typename = typename std::enable_if< std::is_floating_point<Real>::value, Real >::type>
	constexpr microfloat& convert_ieee754(Real rhs) noexcept {
		if constexpr (sizeof(Real) <= sizeof(float)) {
			from_float(static_cast<float>(rhs));
		}
		else {
			from_float(odd_float(rhs));
		}
		return *this;
	}

	// |u| as a float, rounded to odd: the top 24 bits, with the bits below folded into the last one
	static constexpr float odd_float_from_uint64(std::uint64_t u) noexcept {
		if (u < (1ull << 24)) return static_cast<float>(u);   // exact
		unsigned b = 0;
		for (std::uint64_t t = u; t != 0; t >>= 1) ++b;
		const unsigned shift = b - 24u;
		std::uint64_t top = u >> shift;
		if ((u & ((1ull << shift) - 1u)) != 0) top |= 1u;
		float f = static_cast<float>(top);                      // exact, below 2^24
		for (unsigned i = 0; i < shift; ++i) f *= 2.0f;         // exact
		return f;
	}

	// a wider binary float as a float, rounded to odd. NaN and inf are cast: their payload and sign
	// are what from_float() reads. Past 2^127 every microfloat has overflowed, and below float's
	// normal range every microfloat value rounds to zero, so those ends are clamped and cast.
	template<typename Real>
	static constexpr float odd_float(Real v) noexcept {
		// NaN, inf and both zeros are cast: -0 < 0 is false, so the sign test below would lose -0
		if (v != v || v == Real(0) || v == std::numeric_limits<Real>::infinity() || v == -std::numeric_limits<Real>::infinity()) return static_cast<float>(v);
		const bool negative = (v < Real(0));
		const Real a = negative ? -v : v;
		if (a > Real(0x1p127)) return negative ? -0x1p127f : 0x1p127f;
		if (a < Real(0x1p-126)) return negative ? -0.0f : 0.0f;
		float f = static_cast<float>(a);                        // to nearest
		if (static_cast<Real>(f) > a) f = sw::bit_cast<float>(sw::bit_cast<std::uint32_t>(f) - 1u);   // toward zero
		if (static_cast<Real>(f) != a) f = sw::bit_cast<float>(sw::bit_cast<std::uint32_t>(f) | 1u);  // inexact: odd
		return negative ? -f : f;
	}

	// the magnitude bits of maxpos: the last finite encoding
	static constexpr uint8_t maxpos_magnitude() noexcept {
		if constexpr (hasNaN && hasInf) return static_cast<uint8_t>(((max_exp_code - 1u) << fbits) | fraction_mask);
		else if constexpr (hasNaN && !hasInf) return static_cast<uint8_t>(exponent_mask | (fraction_mask - 1u));
		else return static_cast<uint8_t>(bitmask >> 1);
	}

public:
	static constexpr unsigned nbits  = _nbits;
	static constexpr unsigned es     = _es;
	static constexpr unsigned fbits  = nbits - 1u - es;   // fraction bits (without hidden bit)
	static constexpr int      bias   = (1 << (es - 1)) - 1;
	static constexpr bool     hasInf = _hasInf;
	static constexpr bool     hasNaN = _hasNaN;
	static constexpr bool     isSaturating = _isSaturating;
	static constexpr uint8_t  bitmask = static_cast<uint8_t>((1u << nbits) - 1u);

	// derived constants
	static constexpr uint8_t  sign_mask = static_cast<uint8_t>(1u << (nbits - 1u));
	static constexpr uint8_t  exponent_mask = static_cast<uint8_t>(((1u << es) - 1u) << fbits);
	static constexpr uint8_t  fraction_mask = static_cast<uint8_t>((1u << fbits) - 1u);
	static constexpr unsigned max_exp_code = (1u << es) - 1u;

	microfloat() = default;

	constexpr microfloat(const microfloat&) = default;
	constexpr microfloat(microfloat&&) = default;

	constexpr microfloat& operator=(const microfloat&) = default;
	constexpr microfloat& operator=(microfloat&&) = default;

	// specific value constructor
	constexpr microfloat(const SpecificValue code) noexcept : _bits{} {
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
			setzero();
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

	// initializers for native types
	constexpr microfloat(signed char iv)                    noexcept : _bits{} { *this = iv; }
	constexpr microfloat(short iv)                          noexcept : _bits{} { *this = iv; }
	constexpr microfloat(int iv)                            noexcept : _bits{} { *this = iv; }
	constexpr microfloat(long iv)                           noexcept : _bits{} { *this = iv; }
	constexpr microfloat(long long iv)                      noexcept : _bits{} { *this = iv; }
	constexpr microfloat(char iv)                           noexcept : _bits{} { *this = iv; }
	constexpr microfloat(unsigned short iv)                 noexcept : _bits{} { *this = iv; }
	constexpr microfloat(unsigned int iv)                   noexcept : _bits{} { *this = iv; }
	constexpr microfloat(unsigned long iv)                  noexcept : _bits{} { *this = iv; }
	constexpr microfloat(unsigned long long iv)             noexcept : _bits{} { *this = iv; }
	constexpr explicit microfloat(float iv)                 noexcept : _bits{} { *this = iv; }
	// C++23 <stdfloat>: std::float16_t, bfloat16_t, float32_t and float64_t through their exact native
	// carrier, so the value rounds once, as from float or double (#2266, universal/native/stdfloat.hpp)
	template<stdfloat_type Real>
	explicit constexpr microfloat(Real v) noexcept : microfloat(static_cast<stdfloat_carrier_t<Real>>(v)) {}
	template<stdfloat_type Real>
	constexpr microfloat& operator=(Real v) noexcept { return *this = static_cast<stdfloat_carrier_t<Real>>(v); }
	template<stdfloat_type Real> requires stdfloat_convertible<microfloat, Real, true>
	explicit constexpr operator Real() const { return to_stdfloat<Real>(*this); }
	constexpr explicit microfloat(double iv)                noexcept : _bits{} { *this = iv; }

	// assignment operators for native types
	constexpr microfloat& operator=(signed char rhs)        noexcept { return convert_signed(rhs); }
	constexpr microfloat& operator=(short rhs)              noexcept { return convert_signed(rhs); }
	constexpr microfloat& operator=(int rhs)                noexcept { return convert_signed(rhs); }
	constexpr microfloat& operator=(long rhs)               noexcept { return convert_signed(rhs); }
	constexpr microfloat& operator=(long long rhs)          noexcept { return convert_signed(rhs); }
	constexpr microfloat& operator=(char rhs)               noexcept { return convert_unsigned(rhs); }
	constexpr microfloat& operator=(unsigned short rhs)     noexcept { return convert_unsigned(rhs); }
	constexpr microfloat& operator=(unsigned int rhs)       noexcept { return convert_unsigned(rhs); }
	constexpr microfloat& operator=(unsigned long rhs)      noexcept { return convert_unsigned(rhs); }
	constexpr microfloat& operator=(unsigned long long rhs) noexcept { return convert_unsigned(rhs); }
	constexpr microfloat& operator=(float rhs)              noexcept { return convert_ieee754(rhs); }
	constexpr microfloat& operator=(double rhs)             noexcept { return convert_ieee754(rhs); }

	// conversion operators
	constexpr explicit operator float()                       const noexcept { return to_float(); }
	constexpr explicit operator double()                      const noexcept { return static_cast<double>(to_float()); }
	// Integer casts follow the rule in shared/integer_cast.hpp (#2104): truncate toward zero,
	// saturate to +/-max() (an unsigned type to [0, max() - 1]), and NaN gives the integer NaR
	// (min(), max() for an unsigned type).  The float is exact for every microfloat value.  They
	// were static_casts of the float, undefined behaviour for NaN, inf and every value that did
	// not fit: short(e5m2 57344), (signed char)e4m3(448), unsigned(e4m3(-1)).
	constexpr explicit operator signed char()                 const noexcept { return to_integer<signed char>(); }
	constexpr explicit operator short()                       const noexcept { return to_integer<short>(); }
	constexpr explicit operator int()                         const noexcept { return to_integer<int>(); }
	constexpr explicit operator long()                        const noexcept { return to_integer<long>(); }
	constexpr explicit operator long long()                   const noexcept { return to_integer<long long>(); }
	constexpr explicit operator char()                        const noexcept { return to_integer<char>(); }
	constexpr explicit operator unsigned short()              const noexcept { return to_integer<unsigned short>(); }
	constexpr explicit operator unsigned int()                const noexcept { return to_integer<unsigned int>(); }
	constexpr explicit operator unsigned long()               const noexcept { return to_integer<unsigned long>(); }
	constexpr explicit operator unsigned long long()          const noexcept { return to_integer<unsigned long long>(); }
	template<typename Integer>
	constexpr Integer to_integer() const noexcept { return integer_from_native<Integer>(to_float()); }

#if LONG_DOUBLE_SUPPORT
	constexpr explicit microfloat(long double iv)           noexcept : _bits{} { *this = iv; }
	constexpr microfloat& operator=(long double rhs)        noexcept { return convert_ieee754(rhs); }
	constexpr explicit operator long double()                 const noexcept { return static_cast<long double>(to_float()); }
#endif

	// prefix operators
	constexpr microfloat operator-() const noexcept {
		microfloat tmp;
		tmp.setbits(_bits ^ sign_mask);
		return tmp;
	}

	// Step to the next encoding up. -0 steps like +0, to +minpos, and the steps stop at the last
	// finite value: ++maxpos is maxpos, and inf and NaN do not move. The walk went from -0 nowhere and
	// from maxpos into the inf and NaN encodings (e5m2 0x7B -> 0x7C).
	constexpr microfloat& operator++() noexcept {
		const uint8_t magnitude = _bits & static_cast<uint8_t>(~sign_mask);
		if (magnitude > maxpos_magnitude()) return *this;     // inf or NaN
		if (_bits & sign_mask) {
			if (magnitude == 0u) _bits = 0x01u;                // -0 -> +minpos
			else if (magnitude == 1u) _bits = 0;               // minneg -> +0
			else --_bits;
		}
		else if (magnitude < maxpos_magnitude()) {
			++_bits;
		}
		return *this;
	}
	constexpr microfloat operator++(int) noexcept {
		microfloat tmp(*this);
		operator++();
		return tmp;
	}
	// the mirror image: +0 and -0 step to -minpos, and the steps stop at maxneg
	constexpr microfloat& operator--() noexcept {
		const uint8_t magnitude = _bits & static_cast<uint8_t>(~sign_mask);
		if (magnitude > maxpos_magnitude()) return *this;     // inf or NaN
		if (_bits & sign_mask) {
			if (magnitude < maxpos_magnitude()) ++_bits;       // -0 -> -minpos as well
		}
		else if (magnitude == 0u) {
			_bits = static_cast<uint8_t>(sign_mask | 0x01u);  // +0 -> -minpos
		}
		else {
			--_bits;
		}
		return *this;
	}
	constexpr microfloat operator--(int) noexcept {
		microfloat tmp(*this);
		operator--();
		return tmp;
	}

	// arithmetic operators
	constexpr microfloat& operator+=(const microfloat& rhs) {
		float result = to_float() + rhs.to_float();
		from_float(result);
		return *this;
	}
	constexpr microfloat& operator-=(const microfloat& rhs) {
		float result = to_float() - rhs.to_float();
		from_float(result);
		return *this;
	}
	constexpr microfloat& operator*=(const microfloat& rhs) {
		float result = to_float() * rhs.to_float();
		from_float(result);
		return *this;
	}
	constexpr microfloat& operator/=(const microfloat& rhs) {
		float result = to_float() / rhs.to_float();
		from_float(result);
		return *this;
	}

	// modifiers
	constexpr void clear() noexcept { _bits = 0; }
	constexpr void setzero() noexcept { clear(); }

	constexpr void setnan(int NaNType = NAN_TYPE_SIGNALLING) noexcept {
		if constexpr (hasNaN) {
			if constexpr (nbits == 8 && es == 4) {
				// e4m3: NaN encodings are 0x7F (positive) and 0xFF (negative)
				// S.1111.111 pattern
				_bits = (NaNType == NAN_TYPE_SIGNALLING) ? 0xFFu : 0x7Fu;
			}
			else {
				// e5m2 (IEEE-like): all-ones exponent with non-zero fraction
				// quiet NaN: fraction MSB = 1, signaling NaN: fraction MSB = 0 with non-zero fraction
				if (NaNType == NAN_TYPE_SIGNALLING) {
					_bits = static_cast<uint8_t>(sign_mask | exponent_mask | 0x01u);
				}
				else {
					_bits = static_cast<uint8_t>(exponent_mask | (1u << (fbits - 1u)));
				}
			}
		}
		else {
			// no NaN support: set to zero
			_bits = 0;
		}
		_bits &= bitmask;
	}

	// set the NaN encoding, carrying the sign of the source.  Both e4m3 and
	// e5m2 have signed NaN encodings, and OCP OFP8 requires a NaN produced by
	// conversion to keep its sign: -NaN must land on 0xFF, not 0x7F.
	constexpr void setnan(int NaNType, bool sign) noexcept {
		setnan(NaNType);
		if constexpr (hasNaN) {
			if (sign) _bits = static_cast<uint8_t>((_bits | sign_mask) & bitmask);
		}
	}

	// The overflow policy, in one place.  The same decision is needed for a
	// finite value that rounds past maxpos and for an infinite source in a
	// format that has no infinity, and the three copies it used to be written
	// in did not agree (universal#1302):
	//
	//   isSaturating  -> maxpos / maxneg
	//   hasInf        -> +-inf
	//   hasNaN        -> NaN with the sign preserved.  This is the OCP OFP8
	//                    E4M3 rule ("fn" = finite, NaN signals overflow), and
	//                    it is what e4m3fn / JAX / PyTorch / ml_dtypes do.
	//   neither       -> maxpos / maxneg, the only thing the format can say.
	//
	// The last case used to be zero, which turned an overflow into the most
	// benign value in the format.
	constexpr void setoverflow(bool sign) noexcept {
		if constexpr (isSaturating) {
			if (sign) maxneg(); else maxpos();
		}
		else if constexpr (hasInf) {
			set_infinite_encoding(sign);
		}
		else if constexpr (hasNaN) {
			setnan(NAN_TYPE_QUIET, sign);
		}
		else {
			if (sign) maxneg(); else maxpos();
		}
	}

	constexpr void setinf(bool sign = false) noexcept {
		if constexpr (hasInf) {
			set_infinite_encoding(sign);
		}
		else {
			// no infinity in this format: say whatever it can say about a
			// value beyond maxpos
			setoverflow(sign);
		}
	}

	constexpr void setbit(unsigned i, bool v = true) noexcept {
		if (i < nbits) {
			uint8_t bit = static_cast<uint8_t>(1u << i);
			if (v) {
				_bits |= bit;
			}
			else {
				_bits &= static_cast<uint8_t>(~bit);
			}
			_bits &= bitmask;
		}
	}
	constexpr void setbits(unsigned value) noexcept { _bits = static_cast<uint8_t>(value & bitmask); }

	constexpr microfloat& minpos() noexcept { _bits = 0x01u; return *this; }

	constexpr microfloat& maxpos() noexcept {
		if constexpr (hasNaN && hasInf) {
			// e5m2: all-ones exponent is Inf/NaN, so max normal = exponent_mask - 1 step
			// max = S.11110.11 = 0x7B
			_bits = static_cast<uint8_t>(exponent_mask - (1u << fbits) + fraction_mask + (1u << fbits));
			// Actually: max normal for e5m2: exp=11110, frac=11 -> 0b0.11110.11 = 0x7B
			_bits = static_cast<uint8_t>((max_exp_code - 1u) << fbits | fraction_mask);
		}
		else if constexpr (hasNaN && !hasInf) {
			// e4m3: NaN is all-ones exp + all-ones fraction, max = all-ones exp + (fraction_mask - 1)
			// max = 0b0.1111.110 = 0x7E
			_bits = static_cast<uint8_t>(exponent_mask | (fraction_mask - 1u));
		}
		else {
			// No NaN, no Inf: all encodings are valid numbers
			// max = 0.111...1 (all bits except sign set)
			_bits = static_cast<uint8_t>(bitmask >> 1);
		}
		return *this;
	}

	constexpr microfloat& zero() noexcept { _bits = 0x00u; return *this; }

	constexpr microfloat& minneg() noexcept { _bits = static_cast<uint8_t>(sign_mask | 0x01u); return *this; }

	constexpr microfloat& maxneg() noexcept {
		maxpos();
		_bits |= sign_mask;
		_bits &= bitmask;
		return *this;
	}

	// selectors
	constexpr bool iszero() const noexcept {
		return (_bits == 0x00u) || (_bits == sign_mask);
	}
	constexpr bool isone() const noexcept {
		// 1.0 = sign=0, exponent=bias, fraction=0
		uint8_t one_encoding = static_cast<uint8_t>(static_cast<unsigned>(bias) << fbits);
		return _bits == one_encoding;
	}
	constexpr bool isodd() const noexcept { return (_bits & 0x01u); }
	constexpr bool iseven() const noexcept { return !isodd(); }
	constexpr bool ispos() const noexcept { return !isneg(); }
	constexpr bool isneg() const noexcept { return (_bits & sign_mask) != 0; }

	constexpr bool isnan(int NaNType = NAN_TYPE_EITHER) const noexcept {
		if constexpr (!hasNaN) return false;

		if constexpr (nbits == 8 && es == 4 && !hasInf && hasNaN) {
			// e4m3: NaN is S.1111.111 -> encodings 0x7F and 0xFF
			bool isNaN = (_bits & 0x7Fu) == 0x7Fu;
			if (NaNType == NAN_TYPE_EITHER) return isNaN;
			if (NaNType == NAN_TYPE_SIGNALLING) return isNaN && ((_bits & sign_mask) != 0);
			if (NaNType == NAN_TYPE_QUIET) return isNaN && ((_bits & sign_mask) == 0);
			return false;
		}
		else {
			// IEEE-like (e5m2): NaN = all-ones exponent + non-zero fraction
			uint8_t exp = (_bits & exponent_mask);
			uint8_t frac = (_bits & fraction_mask);
			bool isNaN = (exp == exponent_mask) && (frac != 0);
			if (NaNType == NAN_TYPE_EITHER) return isNaN;
			bool isQuietNaN = isNaN && ((frac & (1u << (fbits - 1u))) != 0);
			bool isSignalNaN = isNaN && ((frac & (1u << (fbits - 1u))) == 0);
			if (NaNType == NAN_TYPE_QUIET) return isQuietNaN;
			if (NaNType == NAN_TYPE_SIGNALLING) return isSignalNaN;
			return false;
		}
	}

	constexpr bool isinf(int InfType = INF_TYPE_EITHER) const noexcept {
		if constexpr (!hasInf) return false;

		// IEEE-like: all-ones exponent + zero fraction
		uint8_t exp = (_bits & exponent_mask);
		uint8_t frac = (_bits & fraction_mask);
		bool inf = (exp == exponent_mask) && (frac == 0);
		if (!inf) return false;
		bool negative = isneg();
		if (InfType == INF_TYPE_EITHER) return true;
		if (InfType == INF_TYPE_NEGATIVE) return negative;
		if (InfType == INF_TYPE_POSITIVE) return !negative;
		return false;
	}

	constexpr bool   sign()   const noexcept { return isneg(); }
	constexpr int    scale()  const noexcept {
		int e = static_cast<int>((_bits & exponent_mask) >> fbits);
		return e - bias;
	}
	constexpr uint8_t bits()  const noexcept { return _bits; }

	constexpr bool test(unsigned bitIndex) const noexcept { return at(bitIndex); }
	constexpr bool at(unsigned bitIndex) const noexcept {
		if (bitIndex < nbits) {
			return (_bits & (1u << bitIndex)) != 0;
		}
		return false;
	}
	constexpr uint8_t nibble(unsigned n) const noexcept {
		if (n < 2) {
			return static_cast<uint8_t>((_bits >> (n * 4u)) & 0x0Fu);
		}
		return 0;
	}
	constexpr uint8_t exponent() const noexcept {
		return static_cast<uint8_t>((_bits & exponent_mask) >> fbits);
	}
	constexpr uint8_t fraction() const noexcept {
		return static_cast<uint8_t>(_bits & fraction_mask);
	}

	// Constexpr-safe ldexp emulation: x * 2^exp via power-of-2 multiplication.
	// For microfloat the |exp| range is small (at most |bias - 1|, which for
	// e5m2 is 14, for e4m3 is 6), so the linear loop is well-bounded.
	// Used only on the constexpr code path; runtime keeps std::ldexp.
	static constexpr float cx_ldexp(float x, int exp) noexcept {
		if (exp >= 0) {
			for (int i = 0; i < exp; ++i) x *= 2.0f;
		}
		else {
			for (int i = 0; i < -exp; ++i) x *= 0.5f;
		}
		return x;
	}

	// Convert to float.
	// Constexpr-safe via std::is_constant_evaluated() dispatch: at runtime
	// we use std::ldexp (fast, exact); at constant evaluation we substitute
	// cx_ldexp (a power-of-2 loop).  Both produce bit-identical results
	// because the 2.0/0.5 multiplications are exactly representable in
	// IEEE 754 float.
	constexpr float to_float() const noexcept {
		if (iszero()) return isneg() ? -0.0f : 0.0f;
		if constexpr (hasNaN) {
			if (isnan()) return std::numeric_limits<float>::quiet_NaN();
		}
		if constexpr (hasInf) {
			if (isinf()) {
				return isneg() ? -std::numeric_limits<float>::infinity()
				               :  std::numeric_limits<float>::infinity();
			}
		}

		bool     s = isneg();
		unsigned e = exponent();
		unsigned f = fraction();

		float value;
		if (e == 0) {
			// subnormal: value = (-1)^s * 2^(1-bias) * (0.fraction)
			float frac = static_cast<float>(f) / static_cast<float>(1u << fbits);
			if (std::is_constant_evaluated()) {
				value = cx_ldexp(frac, 1 - bias);
			}
			else {
				value = std::ldexp(frac, 1 - bias);
			}
		}
		else {
			// normal: value = (-1)^s * 2^(e-bias) * (1.fraction)
			float frac = 1.0f + static_cast<float>(f) / static_cast<float>(1u << fbits);
			if (std::is_constant_evaluated()) {
				value = cx_ldexp(frac, static_cast<int>(e) - bias);
			}
			else {
				value = std::ldexp(frac, static_cast<int>(e) - bias);
			}
		}
		return s ? -value : value;
	}

	// Constexpr-safe extraction of an IEEE 754 float's sign / biased
	// exponent / fraction fields via sw::bit_cast.  Used only on the
	// constexpr code path; runtime uses std::signbit / std::frexp etc.
	struct float_fields { bool sign; int rawExp; uint32_t rawFrac; };
	static_assert(sizeof(float) == sizeof(uint32_t) && std::numeric_limits<float>::is_iec559,
		"microfloat constexpr conversion requires IEEE 754 binary32 float layout "
		"(1 sign / 8 exp / 23 fraction bits).  On platforms where float is not "
		"32-bit IEC 559 the constexpr path's bit-field positions would be wrong; "
		"the runtime path (std::frexp / std::signbit) remains portable.");
	static constexpr float_fields extract_float_fields(float v) noexcept {
		uint32_t bits_u = sw::bit_cast<uint32_t>(v);
		return float_fields{
			(bits_u >> 31) != 0u,
			static_cast<int>((bits_u >> 23) & 0xFFu),
			bits_u & 0x7FFFFFu
		};
	}

	// Convert from float with RNE rounding.
	// Constexpr-safe via std::is_constant_evaluated() dispatch:
	//   * at runtime  -- std::signbit / std::isinf / std::frexp / std::ldexp
	//   * at constexpr -- IEEE 754 field extraction via sw::bit_cast,
	//                     plus cx_ldexp for the subnormal divisor
	// Both paths converge on the same RNE-rounded encoding.
	constexpr void from_float(float v) noexcept {
		// The sign is extracted before the NaN test: a NaN source carries a
		// sign too, and OCP OFP8 requires the converted NaN to keep it.
		bool s;
		bool is_nan;
		bool is_inf;
		if (std::is_constant_evaluated()) {
			float_fields ff = extract_float_fields(v);
			s = ff.sign;
			is_nan = (ff.rawExp == 0xFF) && (ff.rawFrac != 0u);
			is_inf = (ff.rawExp == 0xFF) && (ff.rawFrac == 0u);
		}
		else {
			s = std::signbit(v);
			is_nan = (v != v);
			is_inf = std::isinf(v);
		}

		if (is_nan) {
			if constexpr (hasNaN) {
				setnan(NAN_TYPE_QUIET, s);
			}
			else {
				setzero();
			}
			return;
		}
		if (s) v = -v;

		if (is_inf) {
			// An infinite source is not an arithmetic overflow, but where the
			// format has no infinity the answer is the same question: what can
			// it say about a value beyond maxpos.
			if constexpr (hasInf) {
				setinf(s);
			}
			else {
				setoverflow(s);
			}
			return;
		}

		if (v == 0.0f) {
			// Preserve the sign bit for signed zero -- microfloat models
			// +0 / -0 distinctly (iszero() accepts both encodings, unary -
			// flips the sign on zero, to_float() emits the matching float
			// sign).  Pre-fix code unconditionally collapsed -0.0f to +0,
			// breaking the round-trip contract.  CodeRabbit catch on PR #811.
			_bits = s ? sign_mask : 0x00u;
			return;
		}

		// There is deliberately no pre-clamp against maxpos here.  The rounding
		// below already decides the top of the range correctly -- it rounds to
		// nearest-even against the format's exponent range and reports overflow
		// through biased_exp -- and a pre-clamp can only get that wrong.  The
		// one that used to sit here answered maxpos for every value above
		// maxpos, so e4m3 saturated where OCP requires NaN, and answered inf
		// for every value above maxpos in e5m2, where 57344 < v < 61440 must
		// round back down to maxpos.  61440 itself is the tie, and it rounds
		// the other way: the even candidate is 2^16, which e5m2 cannot
		// represent, so that one really is infinity (universal#1302).

		// Extract exponent and fraction from the float value.
		// frexp returns frac in [0.5, 1.0), exp such that v = frac * 2^exp.
		// At constant evaluation we substitute IEEE 754 bit-extraction,
		// which yields the same (frac, exp) for normal floats:
		//   frac    = (1 + rawFrac/2^23) / 2     in [0.5, 1)
		//   exp     = rawExp - 127 + 1            (frexp adds 1 to make
		//                                          frac < 1)
		// For subnormal floats the bit-extraction would need a leading-zero
		// scan; subnormals here are within microfloat's subnormal range only
		// when the source float is itself subnormal -- a rare path.  We
		// route the constexpr subnormal-float case through the existing
		// ldexp-based subnormal branch by computing exp via the raw
		// exponent and frac via shifted mantissa, exactly as the runtime
		// std::frexp does.
		int exp;
		float frac;
		if (std::is_constant_evaluated()) {
			float_fields ff = extract_float_fields(v);
			if (ff.rawExp == 0) {
				// Source is a subnormal float.  Reconstruct via cx_ldexp
				// to match std::frexp semantics: find the leading 1 of
				// rawFrac, shift to align as 0.5, set exp accordingly.
				// rawFrac > 0 here (zero already handled).
				int leading = 22;  // top fraction bit index
				while (leading >= 0 && ((ff.rawFrac >> leading) & 1u) == 0u) --leading;
				int shift = 22 - leading;
				uint32_t aligned = ff.rawFrac << shift;
				// aligned now has its top bit at position 22, representing
				// the implicit leading 1 of a frexp-style mantissa.
				// frac = aligned / 2^23 + 0.5; equivalently aligned has
				// bit 22 set, lower 22 bits are the fractional part.
				// Construct frac directly via float bit pattern: exp_field=126
				// (which gives 2^-1 = 0.5), mantissa = aligned bits 21..0
				// shifted into the 23-bit field.
				uint32_t frac_bits = (uint32_t(126) << 23) | (aligned & 0x7FFFFFu);
				frac = sw::bit_cast<float>(frac_bits);
				exp = -126 - shift + 1;  // frexp's exp for subnormal source
			}
			else {
				// Normal float: frexp(v) = ((1 + rawFrac/2^23) / 2, rawExp - 127 + 1)
				// Construct frac with exp_field=126 (-> 2^-1 = 0.5 base),
				// mantissa = rawFrac.  This equals (1 + rawFrac/2^23)/2
				// bit-exactly.
				uint32_t frac_bits = (uint32_t(126) << 23) | ff.rawFrac;
				frac = sw::bit_cast<float>(frac_bits);
				exp = ff.rawExp - 127 + 1;
			}
		}
		else {
			frac = std::frexp(v, &exp);
		}
		// We want: v = 1.mantissa * 2^(exp-1)
		// so our biased_exp = exp - 1 + bias
		exp -= 1; // now v = (2*frac) * 2^exp, and 2*frac in [1.0, 2.0)
		float significand = 2.0f * frac; // in [1.0, 2.0)

		int biased_exp = exp + bias;

		if (biased_exp <= 0) {
			// Subnormal range
			// subnormal: v = f * 2^(1-bias) where f = 0.mantissa in [0, 1)
			float subnormal_divisor;
			if (std::is_constant_evaluated()) {
				subnormal_divisor = cx_ldexp(1.0f, 1 - bias);
			}
			else {
				subnormal_divisor = std::ldexp(1.0f, 1 - bias);
			}
			float subnormal_frac = v / subnormal_divisor;
			// subnormal_frac is in [0, 1)
			// Quantize to fbits bits with RNE
			float scaled = subnormal_frac * static_cast<float>(1u << fbits);
			unsigned f_int = rne_round(scaled);
			if (f_int >= (1u << fbits)) {
				// Rounded up to smallest normal
				biased_exp = 1;
				f_int = 0;
				_bits = static_cast<uint8_t>((static_cast<unsigned>(biased_exp) << fbits) | f_int);
			}
			else {
				_bits = static_cast<uint8_t>(f_int);
			}
		}
		else {
			// Normal range
			// significand is in [1.0, 2.0), we need the fractional part
			float mantissa = significand - 1.0f; // in [0, 1)
			float scaled = mantissa * static_cast<float>(1u << fbits);
			unsigned f_int = rne_round(scaled);
			if (f_int >= (1u << fbits)) {
				// Carry into exponent
				f_int = 0;
				biased_exp += 1;
			}
			// Check for overflow after rounding.  What overflow *is* depends on
			// which encodings the format reserves; what to do about it is the
			// single policy in setoverflow().
			bool overflow;
			if constexpr (hasNaN && hasInf) {
				// e5m2: the all-ones exponent is Inf/NaN, so the last normal
				// biased exponent is max_exp_code - 1
				overflow = (static_cast<unsigned>(biased_exp) >= max_exp_code);
			}
			else if constexpr (hasNaN && !hasInf) {
				// e4m3: the all-ones exponent is normal except for the
				// all-ones fraction, which is NaN
				overflow = (static_cast<unsigned>(biased_exp) > max_exp_code)
					|| (static_cast<unsigned>(biased_exp) == max_exp_code && f_int >= fraction_mask);
			}
			else {
				// no NaN, no Inf: every encoding is a number
				overflow = (static_cast<unsigned>(biased_exp) > max_exp_code);
			}
			if (overflow) {
				setoverflow(s);
				return;
			}
			_bits = static_cast<uint8_t>((static_cast<unsigned>(biased_exp) << fbits) | f_int);
		}

		if (s) _bits |= sign_mask;
		_bits &= bitmask;
	}

protected:
	uint8_t _bits;

private:
	// Round-to-nearest-even helper
	static constexpr unsigned rne_round(float v) noexcept {
		unsigned truncated = static_cast<unsigned>(v);
		float remainder = v - static_cast<float>(truncated);
		if (remainder > 0.5f) return truncated + 1u;
		if (remainder < 0.5f) return truncated;
		// Exactly 0.5: round to even
		return (truncated & 1u) ? truncated + 1u : truncated;
	}

	// microfloat - microfloat logic comparisons
	template<unsigned n, unsigned e, bool i, bool na, bool s>
	friend constexpr bool operator==(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs);

	// microfloat - literal logic comparisons
	template<unsigned n, unsigned e, bool i, bool na, bool s>
	friend constexpr bool operator==(microfloat<n,e,i,na,s> lhs, float rhs);

	// literal - microfloat logic comparisons
	template<unsigned n, unsigned e, bool i, bool na, bool s>
	friend constexpr bool operator==(float lhs, microfloat<n,e,i,na,s> rhs);
};

////////////////////////    functions   /////////////////////////////////

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> abs(microfloat<n,e,i,na,s> a) {
	return (a.isneg() ? -a : a);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// microfloat - microfloat binary logic operators

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator==(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	if (lhs.isnan() || rhs.isnan()) return false;
	// +0 == -0
	if (lhs.iszero() && rhs.iszero()) return true;
	return lhs._bits == rhs._bits;
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator!=(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	return !operator==(lhs, rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	if (lhs.isnan() || rhs.isnan()) return false;
	return (float(lhs) - float(rhs)) < 0;
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	return operator<(rhs, lhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<=(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	return operator<(lhs, rhs) || operator==(lhs, rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>=(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	// Cannot just be `!operator<`: operator< returns false for any NaN
	// operand, so negating it would yield true for NaN >= x.  Build from
	// operator> and operator==, both of which return false on NaN.
	return operator>(lhs, rhs) || operator==(lhs, rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// microfloat - literal binary logic operators
//
// All overloads short-circuit a float NaN operand BEFORE narrowing to
// microfloat.  For instantiations with hasNaN == false, from_float(NaN)
// collapses to zero, which would erase the IEEE 754 NaN-comparison
// contract (the "all relational ops false / != true" rule) -- mf == NaN
// would silently become mf == 0.  CodeRabbit catch on PR #811.

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator==(microfloat<n,e,i,na,s> lhs, float rhs) {
	if (rhs != rhs) return false;  // float NaN: == always false
	return operator==(lhs, microfloat<n,e,i,na,s>(rhs));
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator!=(microfloat<n,e,i,na,s> lhs, float rhs) {
	if (rhs != rhs) return true;   // float NaN: != always true
	return !operator==(lhs, microfloat<n,e,i,na,s>(rhs));
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<(microfloat<n,e,i,na,s> lhs, float rhs) {
	if (rhs != rhs) return false;  // float NaN: ordering always false
	return operator<(lhs, microfloat<n,e,i,na,s>(rhs));
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>(microfloat<n,e,i,na,s> lhs, float rhs) {
	if (rhs != rhs) return false;
	return operator<(microfloat<n,e,i,na,s>(rhs), lhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<=(microfloat<n,e,i,na,s> lhs, float rhs) {
	if (rhs != rhs) return false;
	return operator<(lhs, microfloat<n,e,i,na,s>(rhs)) || operator==(lhs, microfloat<n,e,i,na,s>(rhs));
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>=(microfloat<n,e,i,na,s> lhs, float rhs) {
	if (rhs != rhs) return false;
	// NaN-safe via operator> + operator== (see microfloat-microfloat
	// operator>= for the !operator< trap rationale).
	return operator>(lhs, microfloat<n,e,i,na,s>(rhs)) || operator==(lhs, microfloat<n,e,i,na,s>(rhs));
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - microfloat binary logic operators (symmetric NaN-safety)

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator==(float lhs, microfloat<n,e,i,na,s> rhs) {
	if (lhs != lhs) return false;
	return operator==(microfloat<n,e,i,na,s>(lhs), rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator!=(float lhs, microfloat<n,e,i,na,s> rhs) {
	if (lhs != lhs) return true;
	return !operator==(microfloat<n,e,i,na,s>(lhs), rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<(float lhs, microfloat<n,e,i,na,s> rhs) {
	if (lhs != lhs) return false;
	return operator<(microfloat<n,e,i,na,s>(lhs), rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>(float lhs, microfloat<n,e,i,na,s> rhs) {
	if (lhs != lhs) return false;
	return operator<(rhs, microfloat<n,e,i,na,s>(lhs));
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<=(float lhs, microfloat<n,e,i,na,s> rhs) {
	if (lhs != lhs) return false;
	return operator<(microfloat<n,e,i,na,s>(lhs), rhs) || operator==(microfloat<n,e,i,na,s>(lhs), rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>=(float lhs, microfloat<n,e,i,na,s> rhs) {
	if (lhs != lhs) return false;
	// NaN-safe (see microfloat-microfloat operator>= for the rationale).
	return operator>(microfloat<n,e,i,na,s>(lhs), rhs) || operator==(microfloat<n,e,i,na,s>(lhs), rhs);
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// microfloat - microfloat binary arithmetic operators

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator+(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	microfloat<n,e,i,na,s> sum = lhs;
	sum += rhs;
	return sum;
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator-(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	microfloat<n,e,i,na,s> diff = lhs;
	diff -= rhs;
	return diff;
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator*(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	microfloat<n,e,i,na,s> mul = lhs;
	mul *= rhs;
	return mul;
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator/(microfloat<n,e,i,na,s> lhs, microfloat<n,e,i,na,s> rhs) {
	microfloat<n,e,i,na,s> ratio = lhs;
	ratio /= rhs;
	return ratio;
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// microfloat - literal binary arithmetic operators

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator+(microfloat<n,e,i,na,s> lhs, float rhs) {
	return operator+(lhs, microfloat<n,e,i,na,s>(rhs));
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator-(microfloat<n,e,i,na,s> lhs, float rhs) {
	return operator-(lhs, microfloat<n,e,i,na,s>(rhs));
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator*(microfloat<n,e,i,na,s> lhs, float rhs) {
	return operator*(lhs, microfloat<n,e,i,na,s>(rhs));
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator/(microfloat<n,e,i,na,s> lhs, float rhs) {
	return operator/(lhs, microfloat<n,e,i,na,s>(rhs));
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// literal - microfloat binary arithmetic operators

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator+(float lhs, microfloat<n,e,i,na,s> rhs) {
	return operator+(microfloat<n,e,i,na,s>(lhs), rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator-(float lhs, microfloat<n,e,i,na,s> rhs) {
	return operator-(microfloat<n,e,i,na,s>(lhs), rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator*(float lhs, microfloat<n,e,i,na,s> rhs) {
	return operator*(microfloat<n,e,i,na,s>(lhs), rhs);
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator/(float lhs, microfloat<n,e,i,na,s> rhs) {
	return operator/(microfloat<n,e,i,na,s>(lhs), rhs);
}

}} // namespace sw::universal
