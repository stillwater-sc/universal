#pragma once
// native_arithmetic.hpp: dfixpnt arithmetic with a native integer or floating-point operand
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// a + v, a - v, a * v and a / v, and v op a, for a dfixpnt a and a native v, compute with the exact
// value of v and round once, as dfixpnt's own operators do: to nearest with ties away from zero, on
// the magnitude, then Saturate clamps to all nines and Modulo keeps the low digits. There were no such
// operators, so dfixpnt<8,3>(1.5) + 1 and 2.0 * d did not compile, and a compound d += v converted v
// first, rounding or clamping it before the operation (#2370).
//
// A native v is exactly s M 2^E with an integer M (an integer has E = 0). With a = A 10^-r, the
// result in units of its last digit is X, a rational with powers of two and ten, and the code forms
// floor(10 X) exactly in decimal: the rounding is then the last digit, a fraction of 1/2 or more is a
// digit of 5 or more.
//   a + v:  X = A + M 10^r 2^E                  (a - v is a + (-v), and v - a is v + (-a))
//   a * v:  X = A M 2^E
//   a / v:  X = A 2^-E / M
//   v / a:  X = M 10^(2r) 2^E / A
// A NaN operand, and an infinity in Modulo, keep the conversion's rule (NaN is 0, an infinity all
// nines) and dfixpnt's operator. An infinity in Saturate gives the IEEE result, saturated: a + inf and
// a * inf are all nines with the IEEE sign, a / inf is 0, and the NaN of 0 * inf is 0.
#include <cstdint>
#include <limits>
#include <type_traits>
#include <universal/number/dfixpnt/decimal_work.hpp>

namespace sw { namespace universal {

namespace dfixpnt_detail {

	template<typename Native>
	struct native_traits {
		static constexpr bool is_long_double = std::is_same_v<Native, long double>;
		using Real = std::conditional_t<std::is_floating_point_v<Native>, std::conditional_t<is_long_double, long double, double>, double>;
		// 64-bit chunks of a long double's significand: x87 one, binary128 two, IBM double-double up to
		// its whole exponent range, as operator=(long double) reads it
		static constexpr unsigned chunks =
			!is_long_double ? 1u :
			(std::numeric_limits<long double>::digits <= 64) ? 1u :
			(std::numeric_limits<long double>::digits == 113) ? 2u :
			static_cast<unsigned>(std::numeric_limits<long double>::max_exponent - std::numeric_limits<long double>::min_exponent +
			                      std::numeric_limits<long double>::digits) / 64u + 2u;
		// the digits of M, and the largest |E|
		static constexpr unsigned mdigits = 20u * chunks + 1u;
		static constexpr unsigned ebits = !std::is_floating_point_v<Native> ? 0u :
			static_cast<unsigned>(std::numeric_limits<Real>::max_exponent > std::numeric_limits<Real>::digits - std::numeric_limits<Real>::min_exponent ?
			                      std::numeric_limits<Real>::max_exponent : std::numeric_limits<Real>::digits - std::numeric_limits<Real>::min_exponent) + 64u * chunks + 64u;
		// the decimal digits of 2^ebits
		static constexpr unsigned edigits = static_cast<unsigned>((static_cast<unsigned long long>(ebits) * 30103ull) / 100000ull) + 2u;
	};

	template<typename Native>
	struct native_value {
		bool negative = false;
		bool nan = false;
		bool inf = false;
		dmag<native_traits<Native>::mdigits> M;
		int E = 0;
	};

	// v as s M 2^E, exactly
	template<typename Native>
	constexpr native_value<Native> decompose_native(Native v) {
		using Tr = native_traits<Native>;
		using MT = dmag<Tr::mdigits>;
		native_value<Native> r;
		if constexpr (std::is_enum_v<Native>) {
			// the enum's value, in its underlying type so a wide one keeps every bit (CodeRabbit on
			// #2370); both hold M in the same width
			using U = std::underlying_type_t<Native>;
			const native_value<U> iv = decompose_native(static_cast<U>(v));
			r.negative = iv.negative;
			r.M = iv.M;
			return r;
		}
		else if constexpr (std::is_integral_v<Native>) {
			if constexpr (std::is_signed_v<Native>) {
				const long long x = static_cast<long long>(v);
				r.negative = x < 0;
				const std::uint64_t m = r.negative ? static_cast<std::uint64_t>(-(x + 1)) + 1u : static_cast<std::uint64_t>(x);
				r.M = MT::from_u64(m);
			}
			else {
				r.M = MT::from_u64(static_cast<std::uint64_t>(v));
			}
			return r;
		}
		else {
			using Real = typename Tr::Real;
			Real x = static_cast<Real>(v);
			if (x != x) { r.nan = true; return r; }
			r.negative = x < Real(0);
			if (r.negative) x = -x;
			if (x > std::numeric_limits<Real>::max()) { r.inf = true; return r; }
			if (x == Real(0)) return r;
			// x in [2^63, 2^64) times 2^e, then its significand 64 bits at a time, every bit of it
			constexpr Real two63 = Real(9223372036854775808.0);   // 2^63
			constexpr Real two64 = Real(2) * two63;
			constexpr Real two32 = Real(4294967296.0);
			int e = 0;
			while (x >= two64 * two32) { x /= two32; e += 32; }
			while (x >= two64) { x *= Real(0.5); ++e; }
			while (x < two63 / two32) { x *= two32; e -= 32; }
			while (x < two63) { x *= Real(2); --e; }
			for (unsigned chunk = 0; chunk < Tr::chunks; ++chunk) {
				const std::uint64_t c = static_cast<std::uint64_t>(x);
				x -= static_cast<Real>(c);                            // exact: [0, 1)
				if (chunk > 0) { r.M.mul_pow2(64); e -= 64; }
				r.M.add(MT::from_u64(c));
				if (x == Real(0)) break;
				x *= two64;
			}
			r.E = e;
			return r;
		}
	}

	// the work width for a dfixpnt<ndigits, radix> and a native operand: every product, quotient and
	// power of two below fits, so nothing is lost
	template<unsigned ndigits, unsigned radix, typename Native>
	constexpr unsigned native_work_digits() {
		using Tr = native_traits<Native>;
		return ndigits + 2u * radix + Tr::mdigits + Tr::edigits + 8u;
	}

	// v M 2^E into floor(Z 2^E): doubled, or halved with the dropped bits as sticky
	template<unsigned L>
	constexpr void scale_pow2(dmag<L>& z, int E, bool& sticky) {
		if (E >= 0) z.mul_pow2(static_cast<unsigned>(E));
		else z.div_pow2(static_cast<unsigned>(-E), sticky);
	}

	// the magnitude N into a dfixpnt of the given sign: past ndigits digits Saturate clamps to all
	// nines and Modulo keeps the low digits. Zero is +0.
	template<typename D, unsigned L>
	constexpr D from_magnitude(const dmag<L>& N, bool negative) {
		D r;
		r.setzero();
		const bool overflow = N.lost || N.n > D::ndigits;
		if (overflow && !D::arithmetic) {
			if (negative) r.maxneg(); else r.maxpos();
			return r;
		}
		for (unsigned i = 0; i < D::ndigits && i < N.n; ++i) r.setdigit(i, N.d[i]);
		r.setsign(negative && !r.iszero());
		return r;
	}

	template<unsigned L, typename D>
	constexpr dmag<L> magnitude_of(const D& a) {
		dmag<L> m;
		for (unsigned i = 0; i < D::ndigits && i < L; ++i) {
			m.d[i] = static_cast<std::uint8_t>(a.digit(i));
			if (m.d[i] != 0) m.n = i + 1;
		}
		return m;
	}

	// dfixpnt's rule for a zero divisor: Saturate all nines by the dividend's sign, Modulo 0
	template<typename D>
	constexpr D divide_by_zero(bool dividendNegative) {
#if DFIXPNT_THROW_ARITHMETIC_EXCEPTION
		(void)dividendNegative;
		throw dfixpnt_divide_by_zero();
#else
		D r;
		r.setzero();
		if constexpr (!D::arithmetic) {
			if (dividendNegative) r.maxneg(); else r.maxpos();
		}
		return r;
#endif
	}

	// op(a, v), or op(v, a) when nativeLeft
	template<char op, bool nativeLeft, typename D, typename Native>
	constexpr D native_op(const D& a, Native v) {
		constexpr unsigned r = D::radix;
		const native_value<Native> nv = decompose_native(v);
		if (nv.nan || nv.inf) {
			if (nv.inf && !D::arithmetic) {
				D s;
				s.setzero();
				bool neg = nv.negative;                               // the IEEE sign of the infinite result
				if constexpr (op == '+') { /* neg = sign(v) */ }
				else if constexpr (op == '-') { neg = nativeLeft ? nv.negative : !nv.negative; }
				else if constexpr (op == '*') {
					if (a.iszero()) return s;                           // 0 * inf is NaN: 0
					neg = nv.negative != a.isneg();
				}
				else {
					if constexpr (!nativeLeft) return s;                // a / inf is 0
					else {
						// inf / 0 is a zero divisor: the dfixpnt rule, which throws when the throw is on
						if (a.iszero()) return divide_by_zero<D>(nv.negative);
						neg = nv.negative != a.isneg();                 // inf / a
					}
				}
				if (neg) s.maxneg(); else s.maxpos();
				return s;
			}
			// the conversion's rule, then dfixpnt's operator. NaN and the infinities are exact in double,
			// and a long double conversion exists only with LONG_DOUBLE_SUPPORT (CodeRabbit on #2370)
			const D b(static_cast<double>(v));
			if constexpr (op == '+') return nativeLeft ? b + a : a + b;
			else if constexpr (op == '-') return nativeLeft ? b - a : a - b;
			else if constexpr (op == '*') return nativeLeft ? b * a : a * b;
			else return nativeLeft ? b / a : a / b;
		}
		constexpr unsigned L = native_work_digits<D::ndigits, r, Native>();
		using W = dmag<L>;
		const W A = magnitude_of<L>(a);
		const W M = W::from(nv.M);
		const bool aneg = a.isneg() && !a.iszero();
		const bool vneg = nv.negative && !M.iszero();
		W F;                                                          // floor(10 |X|)
		bool neg = false;
		if constexpr (op == '+' || op == '-') {
			// a - v is a + (-v); v - a is v + (-a), and + commutes
			const bool sa = (op == '-' && nativeLeft) ? !aneg : aneg;
			const bool sv = (op == '-' && !nativeLeft) ? (!nv.negative && !M.iszero()) : vneg;
			W Y = M;                                                  // floor(10 M 10^r 2^E), and whether it is exact
			Y.shift10(r + 1u);
			bool sticky = false;
			scale_pow2(Y, nv.E, sticky);
			W A10 = A;
			A10.shift10(1);
			if (sa == sv || M.iszero()) {
				F = A10;
				F.add(Y);
				neg = sa;
			}
			else {
				const int c = compare(A10, Y);
				if (c > 0 || (c == 0 && !sticky)) {                   // |a| >= |v|: 10 |a| - ceil(10 |v|)
					F = A10;
					F.sub(Y);
					if (sticky) F.decrement();
					neg = sa;
				}
				else {                                                // |v| > |a|: floor(10 |v|) - 10 |a|
					F = Y;
					F.sub(A10);
					neg = sv;
				}
			}
		}
		else if constexpr (op == '*') {
			F = multiply<L>(A, M);
			F.shift10(1);
			bool sticky = false;
			scale_pow2(F, nv.E, sticky);
			neg = aneg != vneg;
		}
		else {
			if constexpr (!nativeLeft) {
				if (M.iszero()) return divide_by_zero<D>(aneg);
				// floor(10 A 2^-E / M) = floor(floor(10 A 2^-E) / M)
				W Z = A;
				Z.shift10(1);
				bool sticky = false;
				scale_pow2(Z, -nv.E, sticky);
				dmag<L + 1> rem;
				F = divide(Z, M, rem);
			}
			else {
				if (A.iszero()) return divide_by_zero<D>(vneg);
				// floor(M 10^(2r + 1) 2^E / A) = floor(floor(M 10^(2r + 1) 2^E) / A)
				W Z = M;
				Z.shift10(2u * r + 1u);
				bool sticky = false;
				scale_pow2(Z, nv.E, sticky);
				dmag<L + 1> rem;
				F = divide(Z, A, rem);
			}
			neg = aneg != vneg;
		}
		round_tenth(F);
		return from_magnitude<D>(F, neg);
	}

} // namespace dfixpnt_detail

template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt, typename Native>
	requires dfixpnt_native_operand<Native>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt> operator+(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& lhs, Native rhs) {
	return dfixpnt_detail::native_op<'+', false>(lhs, rhs);
}
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt, typename Native>
	requires dfixpnt_native_operand<Native>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt> operator+(Native lhs, const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& rhs) {
	return dfixpnt_detail::native_op<'+', true>(rhs, lhs);
}
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt, typename Native>
	requires dfixpnt_native_operand<Native>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt> operator-(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& lhs, Native rhs) {
	return dfixpnt_detail::native_op<'-', false>(lhs, rhs);
}
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt, typename Native>
	requires dfixpnt_native_operand<Native>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt> operator-(Native lhs, const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& rhs) {
	return dfixpnt_detail::native_op<'-', true>(rhs, lhs);
}
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt, typename Native>
	requires dfixpnt_native_operand<Native>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt> operator*(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& lhs, Native rhs) {
	return dfixpnt_detail::native_op<'*', false>(lhs, rhs);
}
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt, typename Native>
	requires dfixpnt_native_operand<Native>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt> operator*(Native lhs, const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& rhs) {
	return dfixpnt_detail::native_op<'*', true>(rhs, lhs);
}
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt, typename Native>
	requires dfixpnt_native_operand<Native>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt> operator/(const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& lhs, Native rhs) {
	return dfixpnt_detail::native_op<'/', false>(lhs, rhs);
}
template<unsigned ndigits, unsigned radix, DecimalEncoding encoding, bool arithmetic, typename bt, typename Native>
	requires dfixpnt_native_operand<Native>
constexpr dfixpnt<ndigits, radix, encoding, arithmetic, bt> operator/(Native lhs, const dfixpnt<ndigits, radix, encoding, arithmetic, bt>& rhs) {
	return dfixpnt_detail::native_op<'/', true>(rhs, lhs);
}

}} // namespace sw::universal
