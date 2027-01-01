#pragma once
// native_arithmetic.hpp: fixpnt arithmetic with a native integer or floating-point operand
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// a + v, v + a, a += v and the other operators with a native v compute with v exactly and round
// once to the fixpnt (#2369). They converted v to the fixpnt first, so an operand outside its range
// saturated or wrapped before the operation: fixpnt<8,4,Saturate>(-4) + 10 gave 3.9375, not 6, and
// fixpnt<8,4,Modulo>(1) / 16 threw divide-by-zero, as 16 wraps to 0. This is the arithmetic
// counterpart of the comparisons made exact in #2262.
//
// A native value is sign, integer magnitude V and exponent q: v = +-V 2^q, exact for every integer
// and every finite float, double and long double (a double-double long double whose two parts lie
// more than 128 bits apart keeps the bits below as a sticky bit). A fixpnt is +-A 2^-rbits. Each
// operation is then integer arithmetic on A and V and one power of two, and its exact result X 2^L,
// in units of the fixpnt's lsb, is rounded to nearest even once, then clamped (Saturate) or reduced
// to its low nbits (Modulo), as fixpnt's own operators do. A NaN operand, and an infinity in Modulo,
// keep the conversion's rule (they are 0) and the fixpnt operator. An infinity in Saturate gives the
// IEEE result, saturated: a * inf is maxpos or maxneg (it was maxpos * a), a / inf is 0, a % inf is a,
// and the NaN of 0 * inf or inf % a is 0.
//
// An operand the fixpnt holds exactly takes the fixpnt operator, which is then the same single
// rounding: the common case of a small literal costs one conversion, as before.

#include <cstdint>
#include <type_traits>
#include <limits>

namespace sw { namespace universal {

namespace fixpnt_native {

	// the native operand types: every integer type, float, double and long double
	template<typename T>
	inline constexpr bool is_native_v = std::is_integral_v<T> || std::is_same_v<T, float> ||
		std::is_same_v<T, double> || std::is_same_v<T, long double>;

	// a long double without LONG_DOUBLE_SUPPORT is a double (MSVC: the same format), so it computes
	// as one; it did not compile (#2369)
	template<typename T>
	inline constexpr bool long_double_as_double_v = std::is_same_v<T, long double> &&
#if LONG_DOUBLE_SUPPORT
		std::numeric_limits<long double>::digits <= 53;
#else
		true;
#endif

	// the argument for fixpnt's constructor: without LONG_DOUBLE_SUPPORT fixpnt has no long double
	// constructor, and a long double is the double it computes as
	template<typename Native>
	constexpr auto ctor_arg(Native v) {
		if constexpr (std::is_same_v<Native, long double>) {
#if LONG_DOUBLE_SUPPORT
			return v;
#else
			return static_cast<double>(v);
#endif
		}
		else return v;
	}

	// bits of a blockbinary that holds the magnitude V of a native value with its top bit clear
	template<typename T>
	constexpr unsigned mag_bits() {
		if constexpr (std::is_integral_v<T>) return 65u;
		else if constexpr (std::is_same_v<T, float>) return 25u;
		else if constexpr (std::is_same_v<T, double> || long_double_as_double_v<T>) return 54u;
		// an IBM double-double spans up to 2^1023 .. 2^-1074 and 53 bits more: 34 words, exactly; x87
		// and binary128 fit in two (CodeRabbit on #2369: the words past two were one sticky bit)
		else if constexpr (std::numeric_limits<T>::digits == 106) return 34u * 64u + 1u;
		else return 129u;   // two 64-bit words of a long double significand
	}

	template<unsigned B, typename bt>
	using bb = blockbinary<B, bt, BinaryNumberType::Signed>;

	// v = (negative ? -1 : 1) mag 2^exp
	template<unsigned MB, typename bt>
	struct operand {
		bool negative{ false };
		bb<MB, bt> mag{};
		int exp{ 0 };
	};

	template<unsigned B, typename bt>
	constexpr void set_word(bb<B, bt>& x, std::uint64_t w, unsigned offset) {
		for (unsigned i = 0; i < 64u; ++i) {
			if ((w >> i) & 1u) x.setbit(offset + i);
		}
	}

	// a long double wider than double: not constexpr, as long_double_significand is not a literal type
	template<typename bt, unsigned MB>
	inline bool decompose_long_double(long double v, operand<MB, bt>& d) {
#if LONG_DOUBLE_SUPPORT
		if (v != v) return false;
		if (v == std::numeric_limits<long double>::infinity() || v == -std::numeric_limits<long double>::infinity()) return false;
		if (v == 0.0l) return true;
		long_double_significand sig(v);
		d.negative = sig.negative();
		constexpr unsigned words = (MB - 1u) / 64u;   // the top word's msb is bit MB - 2
		for (unsigned w = words; w-- > 0;) set_word(d.mag, sig.next(), 64u * w);
		if (!sig.empty()) d.mag.setbit(0);   // not reached: the words hold every significand bit
		d.exp = sig.scale() - static_cast<int>(64u * words - 1u);
		return true;
#else
		(void)v; (void)d;
		return false;
#endif
	}

	// the exact decomposition of v; false for a NaN or an infinity. constexpr for integers, float and
	// double, so that constexpr T r = T(1) + 2 stays a constant expression
	template<typename bt, typename Native>
	BIT_CAST_CONSTEXPR bool decompose(Native v, operand<mag_bits<Native>(), bt>& d) {
		d.negative = false;
		d.mag.clear();
		d.exp = 0;
		if constexpr (std::is_integral_v<Native>) {
			std::uint64_t m = 0;
			if constexpr (std::is_signed_v<Native>) {
				d.negative = (v < 0);
				// the magnitude in unsigned arithmetic: -v overflows for the most negative value
				m = d.negative ? std::uint64_t(0) - static_cast<std::uint64_t>(v) : static_cast<std::uint64_t>(v);
			}
			else {
				m = static_cast<std::uint64_t>(v);
			}
			set_word(d.mag, m, 0);
			return true;
		}
		else if constexpr (long_double_as_double_v<Native>) {
			return decompose<bt, double>(static_cast<double>(v), d);
		}
		else if constexpr (std::is_same_v<Native, float> || std::is_same_v<Native, double>) {
			if (v != v) return false;
			if (v == std::numeric_limits<Native>::infinity() || v == -std::numeric_limits<Native>::infinity()) return false;
			bool s{ false };
			std::uint64_t e{ 0 }, f{ 0 }, raw{ 0 };
			extractFields(v, s, e, f, raw);
			d.negative = s;
			if (e == 0 && f == 0) return true;   // +-0
			if (e > 0) f |= (std::uint64_t(1) << ieee754_parameter<Native>::fbits);
			// a subnormal has the exponent of the smallest normal
			const int be = static_cast<int>(e > 0 ? e : 1) - ieee754_parameter<Native>::bias;
			d.exp = be - static_cast<int>(ieee754_parameter<Native>::fbits);
			set_word(d.mag, f, 0);
			return true;
		}
		else {
			return decompose_long_double<bt>(v, d);
		}
	}

	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	constexpr fixpnt<nbits, rbits, arithmetic, bt> saturated(bool negative) {
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		return negative ? T(SpecificValue::maxneg) : T(SpecificValue::maxpos);
	}

	// the fixpnt with raw value (negative ? -X : X), X >= 0 an integer: Saturate clamps to
	// [maxneg, maxpos], Modulo keeps the low nbits
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt, unsigned B>
	constexpr fixpnt<nbits, rbits, arithmetic, bt> fit(bool negative, const bb<B, bt>& X) {
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		if constexpr (arithmetic == Saturate) {
			constexpr unsigned W = (B > nbits ? B : nbits) + 1u;
			bb<W, bt> x(X);
			bb<W, bt> limit;
			limit.clear();
			limit.setbit(nbits - 1u);   // 2^(nbits-1): |maxneg|, and maxpos + 1
			if (negative) {
				if (x > limit) return saturated<nbits, rbits, arithmetic, bt>(true);
			}
			else {
				if (!(x < limit)) return saturated<nbits, rbits, arithmetic, bt>(false);
			}
		}
		bb<B, bt> y(X);
		if (negative) y.twosComplement();   // modular: the low nbits are those of -X
		T r;
		r = y;   // sign-extends or keeps the low nbits
		return r;
	}

	// the fixpnt nearest (negative ? -1 : 1) X 2^L, in units of its lsb, for an integer X >= 0 below
	// 2^(B-1): rounded to nearest even once, then clamped or wrapped
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt, unsigned B>
	constexpr fixpnt<nbits, rbits, arithmetic, bt> place(bool negative, bb<B, bt> X, int L) {
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		if (X.iszero()) return T(0);
		if (L < 0) {
			if (L <= -static_cast<int>(B)) return T(0);   // X 2^L < 2^(B-1-B) = 1/2
			const unsigned s = static_cast<unsigned>(-L);
			const bool up = X.roundingMode(s);
			X >>= static_cast<int>(s);
			if (up) ++X;
			return fit<nbits, rbits, arithmetic, bt>(negative, X);
		}
		if (L == 0) return fit<nbits, rbits, arithmetic, bt>(negative, X);
		if (L >= static_cast<int>(nbits)) {
			// at least 2^nbits: every bit wraps away, or the value is past the range
			if constexpr (arithmetic == Modulo) return T(0);
			else return saturated<nbits, rbits, arithmetic, bt>(negative);
		}
		bb<B + nbits, bt> Y(X);
		Y <<= L;   // L < nbits: exact
		return fit<nbits, rbits, arithmetic, bt>(negative, Y);
	}

	// |a| in nbits + 1 bits, which hold |maxneg|
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	constexpr bb<nbits + 1u, bt> magnitude(const fixpnt<nbits, rbits, arithmetic, bt>& a, bool& negative) {
		bb<nbits + 1u, bt> m(a.bits());
		negative = m.isneg();
		if (negative) m.twosComplement();
		return m;
	}

	// x *= y, modulo 2^W. The uint64_t limb multiply cannot run in a constant expression without
	// __int128 (MSVC): constant evaluation there shifts and adds (CodeRabbit on #2369)
	template<unsigned W, typename bt>
	constexpr void mul_into(bb<W, bt>& x, const bb<W, bt>& y) {
#if !defined(__SIZEOF_INT128__)
		if constexpr (sizeof(bt) == 8) {
			if (std::is_constant_evaluated()) {
				bb<W, bt> acc(0), m(x);
				for (unsigned i = 0; i < W; ++i) {
					if (y.at(i)) acc += m;
					m <<= 1;
				}
				x = acc;
				return;
			}
		}
#endif
		x *= y;
	}

	// (a * b) mod m, for a, b < m < 2^(W/2 - 1)
	template<unsigned W, typename bt>
	constexpr bb<W, bt> mulmod(const bb<W, bt>& a, const bb<W, bt>& b, const bb<W, bt>& m) {
		bb<W, bt> p(a);
		mul_into(p, b);
		return longdivision(p, m).rem;
	}

	// (X 2^L) mod Y for X >= 0, L >= 0 and Y >= 1, by square and multiply
	template<unsigned BX, unsigned BY, typename bt>
	constexpr bb<BY, bt> mulpow2mod(const bb<BX, bt>& X, unsigned L, const bb<BY, bt>& Y) {
		constexpr unsigned BR = (BX > BY ? BX : BY) + 1u;
		constexpr unsigned WM = 2u * BY + 2u;
		bb<WM, bt> m(Y);
		bb<WM, bt> one(1);
		if (m == one) return bb<BY, bt>(0);
		const bb<WM, bt> x(longdivision(bb<BR, bt>(X), bb<BR, bt>(Y)).rem);
		bb<WM, bt> base(2);
		base = longdivision(base, m).rem;
		bb<WM, bt> acc(one);
		while (L > 0) {
			if (L & 1u) acc = mulmod(acc, base, m);
			base = mulmod(base, base, m);
			L >>= 1;
		}
		return bb<BY, bt>(mulmod(x, acc, m));
	}

	// y^-1 mod 2^n for an odd y, by Newton's iteration x = x (2 - y x), which doubles the
	// correct low bits from the three of x = y
	template<unsigned n, typename bt, unsigned BY>
	constexpr bb<n, bt> inverse_mod_pow2(const bb<BY, bt>& yo) {
		const bb<n, bt> y(yo);
		bb<n, bt> x(y);
		const bb<n, bt> two(2);
		for (unsigned correct = 3; correct < n; correct *= 2u) {
			bb<n, bt> t(y);
			mul_into(t, x);
			bb<n, bt> u(two);
			u -= t;
			mul_into(x, u);
		}
		return x;
	}

	// the fixpnt nearest (negative ? -1 : 1) X 2^L / Y, in units of its lsb, for X, Y >= 1
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt, unsigned BX, unsigned BY>
	constexpr fixpnt<nbits, rbits, arithmetic, bt> divide(bool negative, const bb<BX, bt>& X, int L, const bb<BY, bt>& Y) {
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		const int bx = X.msb() + 1, by = Y.msb() + 1;
		// the quotient lies in (2^(bx - 1 + L - by), 2^(bx + L - by + 1))
		if (bx + L - by <= -2) return T(0);   // below 1/2
		if constexpr (arithmetic == Saturate) {
			if (bx - 1 + L - by >= static_cast<int>(nbits) - 1) return saturated<nbits, rbits, arithmetic, bt>(negative);
		}
		else {
			if (L > static_cast<int>(nbits + BY) + 1) {
				// the quotient's low nbits, past a direct division's width: with Y = Yo 2^z, Yo odd and
				// r = X 2^L mod Yo, the quotient is (X 2^L - r) / Yo, and X 2^L is 0 mod 2^nbits, so it is
				// -r Yo^-1 mod 2^nbits; Yo is odd, so 2r != Yo and it rounds up when 2r > Yo
				int z = 0;
				while (!Y.test(static_cast<unsigned>(z))) ++z;
				bb<BY, bt> yo(Y);
				yo >>= z;
				const unsigned Lo = static_cast<unsigned>(L - z);   // > nbits + 1
				const bb<BY, bt> r = mulpow2mod(X, Lo, yo);
				bb<nbits, bt> q(r);
				q.twosComplement();
				mul_into(q, inverse_mod_pow2<nbits, bt>(yo));
				bb<BY + 1u, bt> r2(r), y2(yo);
				r2 <<= 1;
				if (r2 > y2) ++q;
				if (negative) q.twosComplement();
				T res;
				res = q;
				return res;
			}
		}
		// Saturate: L < nbits - bx + by; Modulo: L <= nbits + BY + 1. A negative L moves into the
		// divisor, by at most bx - by + 1 bits. Both fit WD.
		constexpr unsigned WD = BX + BY + nbits + 4u;
		bb<WD, bt> N(X), D(Y);
		if (L >= 0) N <<= L; else D <<= -L;
		const auto qr = longdivision(N, D);
		bb<WD, bt> Q(qr.quo), R2(qr.rem);
		R2 <<= 1;
		if (R2 > D || (R2 == D && Q.test(0))) ++Q;
		return place<nbits, rbits, arithmetic, bt>(negative, Q, 0);
	}

	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	constexpr fixpnt<nbits, rbits, arithmetic, bt> divide_by_zero(bool dividendNegative) {
		// what the fixpnt operator does with a zero divisor
#if FIXPNT_THROW_DIVIDE_BY_ZERO
		(void)dividendNegative;
		throw fixpnt_divide_by_zero();
#else
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		if constexpr (arithmetic == Saturate) return saturated<nbits, rbits, arithmetic, bt>(dividendNegative);
		else { (void)dividendNegative; return T(0); }
#endif
	}

	// a op v (nativeLeft false) or v op a (nativeLeft true), with v exact and one rounding
	template<char op, bool nativeLeft, unsigned nbits, unsigned rbits, bool arithmetic, typename bt, typename Native>
	BIT_CAST_CONSTEXPR fixpnt<nbits, rbits, arithmetic, bt> compute(const fixpnt<nbits, rbits, arithmetic, bt>& a, Native v) {
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		constexpr unsigned MB = mag_bits<Native>();
		constexpr int R = static_cast<int>(rbits);
		constexpr int NB = static_cast<int>(nbits);

		// the fixpnt operator with both operands in the fixpnt
		auto in_fixpnt = [&a](const T& b) -> T {
			const T& l = nativeLeft ? b : a;
			const T& r = nativeLeft ? a : b;
			if constexpr (op == '+') return l + r;
			else if constexpr (op == '-') return l - r;
			else if constexpr (op == '*') return l * r;
			else if constexpr (op == '/') return l / r;
			else return l % r;
		};

		operand<MB, bt> d;
		if (!decompose<bt>(v, d)) {
			// an infinity in Saturate: the IEEE result, saturated, and 0 for its NaN (0 * inf, inf % a)
			if constexpr (arithmetic == Saturate) {
				if (v == v) {
					const bool s = (v < 0);
					const bool az = a.iszero(), an = a.isneg();
					if constexpr (op == '+') return saturated<nbits, rbits, arithmetic, bt>(s);
					else if constexpr (op == '-') return saturated<nbits, rbits, arithmetic, bt>(nativeLeft ? s : !s);
					else if constexpr (op == '*') return az ? T(0) : saturated<nbits, rbits, arithmetic, bt>(s != an);
					else if constexpr (op == '/') {
						if constexpr (nativeLeft) return saturated<nbits, rbits, arithmetic, bt>(az ? s : (s != an));
						else return T(0);
					}
					else {
						if constexpr (nativeLeft) return T(0);
						else return a;
					}
				}
			}
			return in_fixpnt(T(ctor_arg(v)));   // NaN, and an infinity in Modulo: the conversion's rule, 0
		}
		const int t = d.exp + R;                              // v = +-V 2^t in units of the lsb
		const int vm = d.mag.msb();                           // -1 for 0

		// v on the fixpnt's grid and inside its range: the conversion is exact
		if (vm < 0 || (t >= 0 && vm + t < NB - 1)) return in_fixpnt(T(ctor_arg(v)));

		bool an = false;
		const bb<nbits + 1u, bt> A = magnitude(a, an);
		const bool vn = d.negative;
		const int am = A.msb();

		if constexpr (op == '+' || op == '-') {
			// the signed terms: result = (sa ? -|a| : |a|) + (sv ? -|v| : |v|)
			const bool sa = (op == '-' && nativeLeft) ? !an : an;
			const bool sv = (op == '-' && !nativeLeft) ? !vn : vn;
			if (t < 0 && vm + t <= -2) {
				// |v| below half the lsb: the sum rounds to +-a
				return place<nbits, rbits, arithmetic, bt>(sa, A, 0);
			}
			if (t >= 0) {
				if constexpr (arithmetic == Saturate) {
					if (vm + t >= NB) return saturated<nbits, rbits, arithmetic, bt>(sv);   // |v| >= 2 |maxneg|
				}
				else {
					if (t >= NB) return place<nbits, rbits, arithmetic, bt>(sa, A, 0);   // v is 0 mod 2^nbits
				}
			}
			// -MB <= t < nbits: both terms are exact in W bits
			constexpr unsigned W = nbits + MB + 3u;
			bb<W, bt> x(A), y(d.mag);
			if (t >= 0) y <<= t; else x <<= -t;
			if (sa) x.twosComplement();
			if (sv) y.twosComplement();
			x += y;
			const bool neg = x.isneg();
			if (neg) x.twosComplement();
			return place<nbits, rbits, arithmetic, bt>(neg, x, t < 0 ? t : 0);
		}
		else if constexpr (op == '*') {
			if (am < 0) return T(0);
			constexpr unsigned W = nbits + MB + 2u;
			bb<W, bt> x(A), y(d.mag);
			mul_into(x, y);   // A < 2^nbits, V < 2^(MB-1): exact
			return place<nbits, rbits, arithmetic, bt>(an != vn, x, d.exp);
		}
		else if constexpr (op == '/') {
			if constexpr (nativeLeft) {
				// v / a = V 2^(q + 2 rbits) / A in units of the lsb
				if (am < 0) return divide_by_zero<nbits, rbits, arithmetic, bt>(vn);
				return divide<nbits, rbits, arithmetic, bt>(an != vn, d.mag, d.exp + 2 * R, A);
			}
			else {
				// a / v = A 2^-q / V in units of the lsb
				if (am < 0) return T(0);
				return divide<nbits, rbits, arithmetic, bt>(an != vn, A, -d.exp, d.mag);
			}
		}
		else {
			// the remainder of the truncated quotient, with the dividend's sign, as fixpnt's % gives it:
			// exact in units of 2^min(q, -rbits), then rounded once to the lsb
			if constexpr (nativeLeft) {
				if (am < 0) {
#if FIXPNT_THROW_DIVIDE_BY_ZERO
					throw fixpnt_divide_by_zero();
#else
					return T(0);
#endif
				}
				// |v| < |a|: the remainder is v itself, which then lies in the range
				if (vm + t < am) return place<nbits, rbits, arithmetic, bt>(vn, d.mag, t);
				if (t >= 0) {
					// V 2^t mod A, in units of the lsb: exact
					const bb<nbits + 1u, bt> r = mulpow2mod(d.mag, static_cast<unsigned>(t), A);
					return place<nbits, rbits, arithmetic, bt>(vn, r, 0);
				}
				// |v| >= |a| >= 1 lsb, so -t <= vm: A 2^-t fits
				constexpr unsigned W = nbits + MB + 2u;
				bb<W, bt> y(A);
				y <<= -t;
				const bb<W, bt> r(longdivision(bb<W, bt>(d.mag), y).rem);
				return place<nbits, rbits, arithmetic, bt>(vn, r, t);
			}
			else {
				// a % v: |v| > |a| leaves a; |v| below half the lsb leaves a remainder that rounds to 0
				if (am < 0) return T(0);
				if (vm + t > am) return a;
				if (t < 0 && vm + t <= -2) return T(0);
				constexpr unsigned W = nbits + MB + nbits + 3u;
				bb<W, bt> x(A), y(d.mag);
				if (t >= 0) y <<= t; else x <<= -t;   // t <= am <= nbits, -t <= MB + 1
				const bb<W, bt> r(longdivision(x, y).rem);
				return place<nbits, rbits, arithmetic, bt>(an, r, t < 0 ? t : 0);
			}
		}
	}

} // namespace fixpnt_native

template<typename Native>
concept fixpnt_native_operand = fixpnt_native::is_native_v<Native> ||
	(std::is_enum_v<Native> && std::is_convertible_v<Native, int>);   // an unscoped enum, as an int overload took it

namespace fixpnt_native {
	// an unscoped enum computes as its promoted integer type (CodeRabbit on #2369)
	template<typename Native>
	constexpr auto promote(Native v) {
		// the underlying type first: a user-defined unary + on the enum must not change the value
		if constexpr (std::is_enum_v<Native>) return +static_cast<std::underlying_type_t<Native>>(v);
		else return v;
	}
}

#define SW_FIXPNT_NATIVE_OPERATOR(OP, CH)                                                                              \
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt, fixpnt_native_operand Native>                  \
BIT_CAST_CONSTEXPR inline fixpnt<nbits, rbits, arithmetic, bt> operator OP(const fixpnt<nbits, rbits, arithmetic, bt>& lhs, Native rhs) { \
	return fixpnt_native::compute<CH, false>(lhs, fixpnt_native::promote(rhs));                                                               \
}                                                                                                                      \
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt, fixpnt_native_operand Native>                  \
BIT_CAST_CONSTEXPR inline fixpnt<nbits, rbits, arithmetic, bt> operator OP(Native lhs, const fixpnt<nbits, rbits, arithmetic, bt>& rhs) { \
	return fixpnt_native::compute<CH, true>(rhs, fixpnt_native::promote(lhs));                                                                \
}

SW_FIXPNT_NATIVE_OPERATOR(+, '+')
SW_FIXPNT_NATIVE_OPERATOR(-, '-')
SW_FIXPNT_NATIVE_OPERATOR(*, '*')
SW_FIXPNT_NATIVE_OPERATOR(/, '/')
SW_FIXPNT_NATIVE_OPERATOR(%, '%')

#undef SW_FIXPNT_NATIVE_OPERATOR

}} // namespace sw::universal
