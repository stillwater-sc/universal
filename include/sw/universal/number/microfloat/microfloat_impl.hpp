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
#include <universal/number/microfloat/exact_mixed.hpp>   // exact double and integer operands (#2371)

#include <universal/native/stdfloat.hpp>  // C++23 <stdfloat> construction and conversion (#2266)

namespace sw { namespace universal {

// microfloat: a lightweight floating-point type for MX/OCP block formats
// Template parameters:
//   _nbits       - total number of bits (4, 6, or 8)
//   _es          - number of exponent bits
//   _hasInf      - whether the type supports IEEE-like infinity
//   _hasNaN      - whether the type supports NaN encoding
//   _isSaturating - whether overflow saturates to maxpos/maxneg
// the decoded value of every encoding, built at compile time (#2358); defined after the class
template<typename Microfloat> struct microfloat_decode_table;

template<unsigned _nbits, unsigned _es, bool _hasInf, bool _hasNaN, bool _isSaturating>
class microfloat {
	static_assert(_nbits <= 8, "microfloat is limited to 8 bits");
	static_assert(_es < _nbits, "exponent bits must be less than total bits");
	static_assert(_es >= 1, "need at least 1 exponent bit");
	// IEEE-like inf and NaN both live in the all-ones exponent: inf takes the zero fraction and NaN
	// needs a nonzero one, so the format needs at least one fraction bit
	static_assert(!(_hasInf && _hasNaN) || (_nbits - 1u - _es) >= 1u,
		"a microfloat with both inf and NaN needs at least one fraction bit");

	// HELPER methods

	// the IEEE-like infinity encoding: all-ones exponent, zero fraction.
	// Only meaningful when hasInf; setinf() and setoverflow() both reach it.
	constexpr void set_infinite_encoding(bool sign) noexcept {
		_bits = hasNaN ? exponent_mask : top_magnitude;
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
		else if constexpr (top_special) return static_cast<uint8_t>(top_magnitude - 1u);
		else return top_magnitude;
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

	// Where the special encodings live (#2358). With both inf and NaN the format is IEEE-like: the
	// all-ones exponent holds inf (zero fraction) and NaN (nonzero fraction). With only one of them,
	// the format follows OCP E4M3 "fn": that one special value is the all-ones magnitude, and every
	// other encoding is a number, so maxpos sits just below it. With neither, every encoding is a
	// number. Generic configurations used to mix the rules: microfloat<6,3,false,true,false> took
	// maxpos from the fn rule and isnan from the IEEE rule, so its maxpos was a NaN.
	static constexpr bool     top_special = (_hasInf != _hasNaN);
	static constexpr uint8_t  top_magnitude = static_cast<uint8_t>(bitmask >> 1);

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
			if constexpr (!hasInf) {
				// the fn rule: NaN is the all-ones magnitude, S.1111.111 in e4m3 (0x7F and 0xFF)
				_bits = (NaNType == NAN_TYPE_SIGNALLING) ? static_cast<uint8_t>(sign_mask | top_magnitude) : top_magnitude;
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
		// e5m2: 0x7B (the exponent below inf/NaN, all-ones fraction); e4m3: 0x7E (just below the
		// NaN at 0x7F); no NaN, no inf: 0.111...1
		_bits = maxpos_magnitude();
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
		if constexpr (!hasNaN) {
			return false;
		}
		else if constexpr (!hasInf) {
			// the fn rule: NaN is the all-ones magnitude, S.1111.111 in e4m3 (0x7F and 0xFF)
			bool isNaN = (_bits & top_magnitude) == top_magnitude;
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

		bool inf;
		if constexpr (!hasNaN) {
			// inf without NaN: inf is the all-ones magnitude, the mirror of the fn rule
			inf = (_bits & top_magnitude) == top_magnitude;
		}
		else {
			// IEEE-like: all-ones exponent + zero fraction
			uint8_t exp = (_bits & exponent_mask);
			uint8_t frac = (_bits & fraction_mask);
			inf = (exp == exponent_mask) && (frac == 0);
		}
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
	// It builds the decode table and the subnormal divisor at compile time.
	static constexpr float cx_ldexp(float x, int exp) noexcept {
		if (exp >= 0) {
			for (int i = 0; i < exp; ++i) x *= 2.0f;
		}
		else {
			for (int i = 0; i < -exp; ++i) x *= 0.5f;
		}
		return x;
	}

	// Convert to float. At run time this is a lookup in a table of every encoding's value, built at
	// compile time by decode_value() (#2358): the ldexp call per decode cost about 12x the lookup, and
	// every arithmetic operator decodes both operands. At constant evaluation it decodes directly.
	constexpr float to_float() const noexcept {
		if (std::is_constant_evaluated()) return decode_value();
		return microfloat_decode_table<microfloat>::values[_bits & bitmask];
	}

	// The value of this encoding, computed from its fields. cx_ldexp multiplies by 2 or 1/2, which is
	// exact in float, so the result is the exact value.
	constexpr float decode_value() const noexcept {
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
			value = cx_ldexp(frac, 1 - bias);
		}
		else {
			// normal: value = (-1)^s * 2^(e-bias) * (1.fraction)
			float frac = 1.0f + static_cast<float>(f) / static_cast<float>(1u << fbits);
			value = cx_ldexp(frac, static_cast<int>(e) - bias);
		}
		return s ? -value : value;
	}

	// Constexpr-safe extraction of an IEEE 754 float's sign / biased
	// exponent / fraction fields via sw::bit_cast, for from_float().
	struct float_fields { bool sign; int rawExp; uint32_t rawFrac; };
	static_assert(sizeof(float) == sizeof(uint32_t) && std::numeric_limits<float>::is_iec559,
		"microfloat conversion requires IEEE 754 binary32 float layout "
		"(1 sign / 8 exp / 23 fraction bits): from_float() reads the float's fields.");
	static constexpr float_fields extract_float_fields(float v) noexcept {
		uint32_t bits_u = sw::bit_cast<uint32_t>(v);
		return float_fields{
			(bits_u >> 31) != 0u,
			static_cast<int>((bits_u >> 23) & 0xFFu),
			bits_u & 0x7FFFFFu
		};
	}

	// Convert from float with RNE rounding, from the float's IEEE 754 fields (sw::bit_cast), at run
	// time and at constant evaluation alike; the subnormal divisor is a compile-time constant.
	constexpr void from_float(float v) noexcept {
		// The sign is extracted before the NaN test: a NaN source carries a
		// sign too, and OCP OFP8 requires the converted NaN to keep it.
		// The fields come from the float's bits, at run time as at constant evaluation (#2358):
		// the frexp/ldexp path it replaced gave the same encodings and cost twice as much.
		const float_fields source = extract_float_fields(v);
		const bool s = source.sign;
		const bool is_nan = (source.rawExp == 0xFF) && (source.rawFrac != 0u);
		const bool is_inf = (source.rawExp == 0xFF) && (source.rawFrac == 0u);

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

		// Round in integers, from the float's fields (#2358). v = m * 2^(E - 23), with m the
		// 24-bit significand. For a normal float E is the binade; a subnormal float lies below
		// 2^-126, far under every microfloat's smallest subnormal, so it rounds to zero either way.
		const float_fields ff = extract_float_fields(v);
		const uint32_t m = (ff.rawExp == 0) ? ff.rawFrac : (ff.rawFrac | 0x800000u);
		const int E = (ff.rawExp == 0) ? -126 : ff.rawExp - 127;
		int biased_exp = E + bias;

		if (biased_exp <= 0) {
			// Subnormal range: the encoding is v / 2^(1 - bias - fbits) rounded to an integer; the
			// carry out of the subnormals, 1 << fbits, is the smallest normal's encoding
			const int shift = (23 - static_cast<int>(fbits)) + (1 - biased_exp);
			_bits = static_cast<uint8_t>(rne_shift(m, shift));
		}
		else {
			// Normal range: keep fbits of the fraction; a carry to 2^(fbits+1) moves up a binade. With
			// no fraction bits the two candidates of a tie are 2^E and 2^(E+1), whose encodings differ
			// in the exponent field: the even one is the even exponent field (#2371, decided: ties to
			// even, as the reference does; every fbits == 0 tie went down)
			uint32_t q = rne_shift(m, 23 - static_cast<int>(fbits), (fbits > 0u) ? -1 : (biased_exp & 1));
			if (q >= (2u << fbits)) {
				q >>= 1;
				biased_exp += 1;
			}
			const unsigned f_int = q - (1u << fbits);
			// Check for overflow after rounding.  What overflow *is* depends on
			// which encodings the format reserves; what to do about it is the
			// single policy in setoverflow().
			bool overflow;
			if constexpr (hasNaN && hasInf) {
				// e5m2: the all-ones exponent is Inf/NaN, so the last normal
				// biased exponent is max_exp_code - 1
				overflow = (static_cast<unsigned>(biased_exp) >= max_exp_code);
			}
			else if constexpr (top_special) {
				// e4m3: the all-ones exponent is normal except for the
				// all-ones fraction, which is the one special value (NaN, or inf
				// in a format with inf and no NaN). Without fraction bits the
				// whole top exponent is that special value.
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
	// m / 2^shift rounded to nearest, ties to even, for m < 2^24 and shift >= 1. The tie looks at the
	// encoding's last bit: q's last bit (oddOverride < 0), or, when q holds only the hidden bit
	// (fbits == 0), the last bit of the exponent field the caller passes in oddOverride.
	static constexpr uint32_t rne_shift(uint32_t m, int shift, int oddOverride = -1) noexcept {
		if (shift >= 25) return 0u;                       // m / 2^shift < 1/2
		const uint32_t q = m >> shift;
		const uint32_t remainder = m & ((1u << shift) - 1u);
		const uint32_t half = 1u << (shift - 1);
		const bool odd = (oddOverride < 0) ? (q & 1u) != 0u : oddOverride != 0;
		return (remainder > half || (remainder == half && odd)) ? q + 1u : q;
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

template<unsigned nbits, unsigned es, bool hasInf, bool hasNaN, bool isSaturating>
struct microfloat_decode_table<microfloat<nbits, es, hasInf, hasNaN, isSaturating>> {
	using Microfloat = microfloat<nbits, es, hasInf, hasNaN, isSaturating>;
	struct table { float v[1u << nbits]; };
	static constexpr table build() noexcept {
		table t{};
		for (unsigned code = 0; code < (1u << nbits); ++code) {
			Microfloat a{};
			a.setbits(code);
			t.v[code] = a.decode_value();
		}
		return t;
	}
	static constexpr table data = build();
	static constexpr const float* values = data.v;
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
// Exact (#2358, the rule posit took in #2323): every microfloat value is exact in float, so the
// comparison is float(lhs) <op> rhs, with IEEE semantics for NaN, inf and -0. The literal used to
// be rounded into the microfloat first, so values that differ compared equal (e4m3(1) == 1.01f),
// and a saturating or fn format made maxpos equal to, or unordered with, every larger number
// (e2m1(6) == 100.0f, e4m3(448) < 1000.0f was false).

// The ordered operators test for NaN first. MSVC's constant evaluator (19.4x) returns true for
// 1.0f < NaN and 1.0f <= NaN, while x != x is right for a NaN.
namespace microfloat_detail {
inline constexpr bool unordered(float a, float b) noexcept { return a != a || b != b; }
}

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator==(microfloat<n,e,i,na,s> lhs, float rhs) { return lhs.to_float() == rhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator!=(microfloat<n,e,i,na,s> lhs, float rhs) { return lhs.to_float() != rhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<(microfloat<n,e,i,na,s> lhs, float rhs) {
	const float l = lhs.to_float();
	return !microfloat_detail::unordered(l, rhs) && l < rhs;
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>(microfloat<n,e,i,na,s> lhs, float rhs) {
	const float l = lhs.to_float();
	return !microfloat_detail::unordered(l, rhs) && l > rhs;
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<=(microfloat<n,e,i,na,s> lhs, float rhs) {
	const float l = lhs.to_float();
	return !microfloat_detail::unordered(l, rhs) && l <= rhs;
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>=(microfloat<n,e,i,na,s> lhs, float rhs) {
	const float l = lhs.to_float();
	return !microfloat_detail::unordered(l, rhs) && l >= rhs;
}

// literal - microfloat binary logic operators

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator==(float lhs, microfloat<n,e,i,na,s> rhs) { return lhs == rhs.to_float(); }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator!=(float lhs, microfloat<n,e,i,na,s> rhs) { return lhs != rhs.to_float(); }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<(float lhs, microfloat<n,e,i,na,s> rhs) { return rhs > lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>(float lhs, microfloat<n,e,i,na,s> rhs) { return rhs < lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<=(float lhs, microfloat<n,e,i,na,s> rhs) { return rhs >= lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>=(float lhs, microfloat<n,e,i,na,s> rhs) { return rhs <= lhs; }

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
//
// The literal is not rounded into the microfloat first (#2358): e4m3(-448) + 500.0f was NaN, since
// 500 overflows e4m3, where the sum is 52. The operation runs in double and rounds once. A sum or
// product of a microfloat and a float is exact in double near every microfloat rounding boundary,
// and a quotient that is not exact stays well clear of the boundaries, so the double result rounds
// to the microfloat as the exact result would (the double goes through the same round-to-odd
// narrowing as any double source).

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator+(microfloat<n,e,i,na,s> lhs, float rhs) {
	return microfloat<n,e,i,na,s>(static_cast<double>(lhs.to_float()) + static_cast<double>(rhs));
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator-(microfloat<n,e,i,na,s> lhs, float rhs) {
	return microfloat<n,e,i,na,s>(static_cast<double>(lhs.to_float()) - static_cast<double>(rhs));
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator*(microfloat<n,e,i,na,s> lhs, float rhs) {
	return microfloat<n,e,i,na,s>(static_cast<double>(lhs.to_float()) * static_cast<double>(rhs));
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator/(microfloat<n,e,i,na,s> lhs, float rhs) {
	return microfloat<n,e,i,na,s>(static_cast<double>(lhs.to_float()) / static_cast<double>(rhs));
}

// literal - microfloat binary arithmetic operators

template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator+(float lhs, microfloat<n,e,i,na,s> rhs) {
	return microfloat<n,e,i,na,s>(static_cast<double>(lhs) + static_cast<double>(rhs.to_float()));
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator-(float lhs, microfloat<n,e,i,na,s> rhs) {
	return microfloat<n,e,i,na,s>(static_cast<double>(lhs) - static_cast<double>(rhs.to_float()));
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator*(float lhs, microfloat<n,e,i,na,s> rhs) {
	return microfloat<n,e,i,na,s>(static_cast<double>(lhs) * static_cast<double>(rhs.to_float()));
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr microfloat<n,e,i,na,s> operator/(float lhs, microfloat<n,e,i,na,s> rhs) {
	return microfloat<n,e,i,na,s>(static_cast<double>(lhs) / static_cast<double>(rhs.to_float()));
}

//////////////////////////////////////////////////////////////////////////////////////////////////////
// microfloat - double and microfloat - integer operators (#2371)
//
// There were only float overloads, so a double or an integer operand was converted to float first:
// e4m3fn(1) == 1.0000000001 was true, and e4m3fn(1) + (0.0625 + 2^-40) was 1.0, not 1.125. A
// comparison is exact, with IEEE semantics for NaN and inf; an arithmetic result is exact, rounded
// once (microfloat_detail::exact_op, in exact_mixed.hpp). bool is an integer here, and long double
// has overloads of its own: with only float and double, both would be ambiguous.

namespace microfloat_detail {
template<typename T>
concept integer_operand = (std::is_integral_v<T> && sizeof(T) <= 8)   // exact up to 64 bits: a wider
                                                                     // integer (__int128) does not compile
	|| (std::is_enum_v<T> && std::is_convertible_v<T, long long> && sizeof(T) <= 8);   // an unscoped enum, as
	                                                                  // its underlying integer; it took the float
	                                                                  // overloads, which double and long double
	                                                                  // made ambiguous

// is x finite: no x - x, whose NaN for an infinity ends a constant evaluation
inline constexpr bool finite(double x) noexcept {
	return x == x && x != std::numeric_limits<double>::infinity() && x != -std::numeric_limits<double>::infinity();
}
inline constexpr bool finite(long double x) noexcept {
	return x == x && x != std::numeric_limits<long double>::infinity() && x != -std::numeric_limits<long double>::infinity();
}

// the ordering of x and an integer: -1, 0, 1, or 2 when x is NaN
template<typename Integer>
inline constexpr int compare_integer(double x, Integer v) noexcept {
	if (x != x) return 2;
	if (x == std::numeric_limits<double>::infinity()) return 1;
	if (x == -std::numeric_limits<double>::infinity()) return -1;
	return compare(dyadic_of(x), dyadic_of_integer(v));
}

template<typename Microfloat, typename Integer>
inline constexpr Microfloat integer_op(char op, double x, Integer v, bool integerFirst) noexcept {
	const dyadic dv = dyadic_of_integer(v);
	const double y = static_cast<double>(v);              // for NaN, inf and zero only: exact there
	const dyadic dx = finite(x) ? dyadic_of(x) : dyadic{};
	return Microfloat(integerFirst ? exact_op(op, y, dv, x, dx) : exact_op(op, x, dx, y, dv));
}
template<typename Microfloat>
inline constexpr Microfloat double_op(char op, double x, double y) noexcept {
	auto dy = [](double v) { return finite(v) ? dyadic_of(v) : dyadic{}; };
	return Microfloat(exact_op(op, x, dy(x), y, dy(y)));
}
// x op v for a long double v, in 128 bits (exact_mixed.hpp). A finite v can lie past double's range,
// so exact_op_wide, which reads its double operands only for NaN, inf and zero, gets +-1 for it.
inline constexpr double long_double_proxy(long double v) noexcept {
	if (!finite(v) || v == 0.0L) return static_cast<double>(v);
	return v < 0.0L ? -1.0 : 1.0;
}
template<typename Microfloat>
inline constexpr Microfloat long_double_op(char op, double x, long double v, bool longDoubleFirst) noexcept {
	const wide wx = finite(x) ? wide_of(dyadic_of(x)) : wide{};
	const wide wv = finite(v) ? wide_of_long_double(v) : wide{};
	const double y = long_double_proxy(v);
	return Microfloat(longDoubleFirst ? exact_op_wide(op, y, wv, x, wx) : exact_op_wide(op, x, wx, y, wv));
}
// the ordering of x and v: -1, 0, 1, or 2 when either is NaN
inline constexpr int compare_long_double(double x, long double v) noexcept {
	if (x != x || v != v) return 2;
	if (!finite(x) || !finite(v)) {
		const long double lx = static_cast<long double>(x);
		return lx < v ? -1 : (lx == v ? 0 : 1);
	}
	return compare_wide(wide_of(dyadic_of(x)), wide_of_long_double(v));
}
}

// comparisons with a double: every microfloat value is exact in double
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator==(microfloat<n,e,i,na,s> lhs, double rhs) { return static_cast<double>(lhs.to_float()) == rhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator!=(microfloat<n,e,i,na,s> lhs, double rhs) { return static_cast<double>(lhs.to_float()) != rhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<(microfloat<n,e,i,na,s> lhs, double rhs) {
	const double l = lhs.to_float();
	return !(l != l || rhs != rhs) && l < rhs;
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>(microfloat<n,e,i,na,s> lhs, double rhs) {
	const double l = lhs.to_float();
	return !(l != l || rhs != rhs) && l > rhs;
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<=(microfloat<n,e,i,na,s> lhs, double rhs) {
	const double l = lhs.to_float();
	return !(l != l || rhs != rhs) && l <= rhs;
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>=(microfloat<n,e,i,na,s> lhs, double rhs) {
	const double l = lhs.to_float();
	return !(l != l || rhs != rhs) && l >= rhs;
}
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator==(double lhs, microfloat<n,e,i,na,s> rhs) { return rhs == lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator!=(double lhs, microfloat<n,e,i,na,s> rhs) { return rhs != lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<(double lhs, microfloat<n,e,i,na,s> rhs) { return rhs > lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>(double lhs, microfloat<n,e,i,na,s> rhs) { return rhs < lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator<=(double lhs, microfloat<n,e,i,na,s> rhs) { return rhs >= lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s>
inline constexpr bool operator>=(double lhs, microfloat<n,e,i,na,s> rhs) { return rhs <= lhs; }

// comparisons with a long double, exact: it can hold more bits, and a wider range, than a double
#define MICROFLOAT_LONG_DOUBLE_COMPARE(OP, TEST) \
template<unsigned n, unsigned e, bool i, bool na, bool s> \
inline constexpr bool operator OP(microfloat<n,e,i,na,s> lhs, long double rhs) { \
	const int c = microfloat_detail::compare_long_double(lhs.to_float(), rhs); return TEST; } \
template<unsigned n, unsigned e, bool i, bool na, bool s> \
inline constexpr bool operator OP(long double lhs, microfloat<n,e,i,na,s> rhs) { \
	const int r = microfloat_detail::compare_long_double(rhs.to_float(), lhs); const int c = (r == 2) ? 2 : -r; return TEST; }
MICROFLOAT_LONG_DOUBLE_COMPARE(==, c == 0)
MICROFLOAT_LONG_DOUBLE_COMPARE(!=, c != 0)
MICROFLOAT_LONG_DOUBLE_COMPARE(<,  c == -1)
MICROFLOAT_LONG_DOUBLE_COMPARE(>,  c == 1)
MICROFLOAT_LONG_DOUBLE_COMPARE(<=, c == -1 || c == 0)
MICROFLOAT_LONG_DOUBLE_COMPARE(>=, c == 1 || c == 0)
#undef MICROFLOAT_LONG_DOUBLE_COMPARE

// comparisons with an integer, exact: a long long above 2^53 is not exact in double
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator==(microfloat<n,e,i,na,s> lhs, Integer rhs) { return microfloat_detail::compare_integer(lhs.to_float(), rhs) == 0; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator!=(microfloat<n,e,i,na,s> lhs, Integer rhs) { return microfloat_detail::compare_integer(lhs.to_float(), rhs) != 0; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator<(microfloat<n,e,i,na,s> lhs, Integer rhs) { return microfloat_detail::compare_integer(lhs.to_float(), rhs) == -1; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator>(microfloat<n,e,i,na,s> lhs, Integer rhs) { return microfloat_detail::compare_integer(lhs.to_float(), rhs) == 1; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator<=(microfloat<n,e,i,na,s> lhs, Integer rhs) { const int c = microfloat_detail::compare_integer(lhs.to_float(), rhs); return c == -1 || c == 0; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator>=(microfloat<n,e,i,na,s> lhs, Integer rhs) { const int c = microfloat_detail::compare_integer(lhs.to_float(), rhs); return c == 1 || c == 0; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator==(Integer lhs, microfloat<n,e,i,na,s> rhs) { return rhs == lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator!=(Integer lhs, microfloat<n,e,i,na,s> rhs) { return rhs != lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator<(Integer lhs, microfloat<n,e,i,na,s> rhs) { return rhs > lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator>(Integer lhs, microfloat<n,e,i,na,s> rhs) { return rhs < lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator<=(Integer lhs, microfloat<n,e,i,na,s> rhs) { return rhs >= lhs; }
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer>
inline constexpr bool operator>=(Integer lhs, microfloat<n,e,i,na,s> rhs) { return rhs <= lhs; }

// arithmetic with a double or an integer: exact, rounded once
#define MICROFLOAT_EXACT_MIXED_OP(OP, CH) \
template<unsigned n, unsigned e, bool i, bool na, bool s> \
inline constexpr microfloat<n,e,i,na,s> operator OP(microfloat<n,e,i,na,s> lhs, double rhs) { \
	return microfloat_detail::double_op<microfloat<n,e,i,na,s>>(CH, lhs.to_float(), rhs); } \
template<unsigned n, unsigned e, bool i, bool na, bool s> \
inline constexpr microfloat<n,e,i,na,s> operator OP(double lhs, microfloat<n,e,i,na,s> rhs) { \
	return microfloat_detail::double_op<microfloat<n,e,i,na,s>>(CH, lhs, rhs.to_float()); } \
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer> \
inline constexpr microfloat<n,e,i,na,s> operator OP(microfloat<n,e,i,na,s> lhs, Integer rhs) { \
	return microfloat_detail::integer_op<microfloat<n,e,i,na,s>>(CH, lhs.to_float(), rhs, false); } \
template<unsigned n, unsigned e, bool i, bool na, bool s, microfloat_detail::integer_operand Integer> \
inline constexpr microfloat<n,e,i,na,s> operator OP(Integer lhs, microfloat<n,e,i,na,s> rhs) { \
	return microfloat_detail::integer_op<microfloat<n,e,i,na,s>>(CH, rhs.to_float(), lhs, true); } \
template<unsigned n, unsigned e, bool i, bool na, bool s> \
inline constexpr microfloat<n,e,i,na,s> operator OP(microfloat<n,e,i,na,s> lhs, long double rhs) { \
	return microfloat_detail::long_double_op<microfloat<n,e,i,na,s>>(CH, lhs.to_float(), rhs, false); } \
template<unsigned n, unsigned e, bool i, bool na, bool s> \
inline constexpr microfloat<n,e,i,na,s> operator OP(long double lhs, microfloat<n,e,i,na,s> rhs) { \
	return microfloat_detail::long_double_op<microfloat<n,e,i,na,s>>(CH, rhs.to_float(), lhs, true); }
MICROFLOAT_EXACT_MIXED_OP(+, '+')
MICROFLOAT_EXACT_MIXED_OP(-, '-')
MICROFLOAT_EXACT_MIXED_OP(*, '*')
MICROFLOAT_EXACT_MIXED_OP(/, '/')
#undef MICROFLOAT_EXACT_MIXED_OP

}} // namespace sw::universal
