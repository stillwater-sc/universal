#pragma once
// hyperbolic.hpp: hyperbolic functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The hyperbolic functions are correctly rounded and decimal-native (#2172).  They used to be
// dfloat(std::f(double(x))): 16 digits and double's range.  They run in the fixed-point engine of
// exp and log (math/decimal_kernel.hpp) and round once after its Ziv test:
//
//   sinh, tanh, asinh, atanh   |x| < 0.1: x F(x), with x exact and F a series near 1, so the
//                              relative accuracy holds for any tiny x (tanh = x G / (1 + x G),
//                              G the expm1 factor of 2x)
//   sinh, cosh                 (e - 1/e) / 2 and (e + 1/e) / 2, e = exp(|x|) on the decimal
//                              exponent; for |x| >= 0.1, e - 1/e cancels at most one digit
//   tanh                       1 - 2 / (exp(2|x|) + 1), and +-1 past the precision
//   asinh, acosh               log(|x| + sqrt(x^2 +- 1)), with the root an integer square root of
//                              x^2 +- 1 scaled to P + 2 digits; log(2|x|) past 10^(P/2); acosh near
//                              1 is log1p(d + sqrt(2d + d^2)) on the exact d = x - 1
//   atanh                      (log(1 + |x|) - log(1 - |x|)) / 2, 1 +- |x| exact
//
// As in the kernel, a dfloat of 195 digits or more is evaluated once at max_precision: about 200
// correct digits, not correct rounding (cosh(1e-110) of a 250-digit dfloat loses its 5e-221).
#include <cerrno>
#include <universal/number/dfloat/math/decimal_kernel.hpp>
#include <universal/number/dfloat/math/functions/exponent.hpp>

namespace sw { namespace universal {

namespace dfloat_kernel {

// the factor F with sinh(x) = x F, for |x| < 0.1: F = sum x^(2n) / (2n + 1)!
template<typename Eng>
inline typename Eng::Int sinh_factor(const typename Eng::Int& N, int q, unsigned long long& err) {
	using Int = typename Eng::Int;
	bool inexact{ false };
	const Int X = Eng::scale(N, q + static_cast<int>(Eng::Q) - 7, inexact);   // |x| 10^P: error <= 1
	const Int X2 = Eng::mul(X, X);                                             // error <= 1
	Int F(Eng::S()), t(Eng::S());
	unsigned long long nterms = 0;
	for (long long n = 1; ; ++n) {
		t = (t * X2) / (Eng::S() * Int((2 * n) * (2 * n + 1)));
		if (t.iszero()) break;
		F += t;
		++nterms;
	}
	err = 2 * nterms + 4;
	return F;
}

// the factor F with asinh(x) = x F, for |x| < 0.1: the alternating sum of u_n / (2n + 1),
// u_n = u_{n-1} x^2 (2n - 1) / (2n)
template<typename Eng>
inline typename Eng::Int asinh_factor(const typename Eng::Int& N, int q, unsigned long long& err) {
	using Int = typename Eng::Int;
	bool inexact{ false };
	const Int X = Eng::scale(N, q + static_cast<int>(Eng::Q) - 7, inexact);
	const Int X2 = Eng::mul(X, X);
	Int pos(Eng::S()), negsum(0), u(Eng::S());
	unsigned long long nterms = 0;
	for (long long n = 1; ; ++n) {
		u = (u * X2 * Int(2 * n - 1)) / (Eng::S() * Int(2 * n));
		const Int term = u / Int(2 * n + 1);
		if (term.iszero()) break;
		if (n & 1) negsum += term; else pos += term;
		++nterms;
	}
	err = 3 * nterms + 4;
	return pos - negsum;
}

// the factor F with atanh(x) = x F, for |x| < 0.1: F = sum x^(2n) / (2n + 1)
template<typename Eng>
inline typename Eng::Int atanh_factor(const typename Eng::Int& N, int q, unsigned long long& err) {
	using Int = typename Eng::Int;
	bool inexact{ false };
	const Int X = Eng::scale(N, q + static_cast<int>(Eng::Q) - 7, inexact);
	const Int X2 = Eng::mul(X, X);
	Int F(Eng::S()), pw(Eng::S());
	unsigned long long nterms = 0;
	for (long long n = 1; ; ++n) {
		pw = Eng::mul(pw, X2);
		const Int term = pw / Int(2 * n + 1);
		if (term.iszero()) break;
		F += term;
		++nterms;
	}
	err = 3 * nterms + 4;
	return F;
}

// 10^top <= |x| < 10^(top + 1) for x = N 10^q
template<typename Eng>
inline int top_digit(const typename Eng::Int& N, int q) {
	return q + static_cast<int>(Eng::count_digits(N)) - 1;
}

// log(|x| + sqrt(x^2 + sgn)) for 0.1 <= |x| < 10^((P + 2)/2), sgn = +1 (asinh) or -1 (acosh,
// x >= 1.0045): x is scaled to an integer X of P + 2 digits, X^2 + sgn 10^(2f) is exact, its integer
// root is within a unit, and so is W = X + root, a relative 10^-(P + 1): within a unit of log
template<typename Eng>
inline typename Eng::Int log_x_plus_root(const typename Eng::Int& N, int q, bool plus, unsigned long long& err) {
	using Int = typename Eng::Int;
	const int top = top_digit<Eng>(N, q);
	const int f = static_cast<int>(Eng::Q) - 7 + 2 - (top + 1);              // X = |x| 10^f, P + 2 digits
	bool inexact{ false };
	const Int X = Eng::scale(N, q + f, inexact);                              // exact: q + f >= 0
	const Int& one = Eng::p10(static_cast<unsigned>(2 * f));
	const Int U = plus ? X * X + one : X * X - one;
	const Int W = X + isqrt(U);
	bool neg{ false };
	const Int V = Eng::log(W, -f, neg, err);
	err += 2;
	return V;
}

// the special values of the odd functions sinh, tanh, asinh and atanh at +-0 and NaN
template<typename Dfloat>
inline bool odd_special(const Dfloat& x, Dfloat& r) {
	if (x.isnan()) { r = quiet_nan<Dfloat>(); return true; }
	if (x.iszero()) { r = x; return true; }
	return false;
}

} // namespace dfloat_kernel

// hyperbolic sine of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> sinh(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat special;
	if (dfloat_kernel::odd_special(x, special)) return special;
	if (x.isinf()) return x;
	constexpr long long limit = dfloat_kernel::exp_limit<Dfloat>(231, 100);
	bool overflow = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		if (dfloat_kernel::top_digit<Eng>(N, q) <= -2) {                      // |x| < 0.1: x F(x)
			unsigned long long ef{ 0 };
			const Int F = dfloat_kernel::sinh_factor<Eng>(N, q, ef);
			return dfloat_kernel::decide(res, s, q - ip, N * F, N * Int(static_cast<long long>(ef)), last);
		}
		if (dfloat_kernel::past_limit<Eng>(N, q, limit)) {
			overflow = true;
			res = dfloat_kernel::exp_out_of_range<Dfloat>(false);
			if (s) res = -res;
			return true;
		}
		bool inexact{ false };
		const Int A = Eng::scale(N, q + static_cast<int>(Eng::Q), inexact);
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, false, inexact ? 1 : 0, k, err);   // e^|x| = E 10^(k - P), k >= 0
		// 1/e in units of 10^(k - P): S^2 / E 10^-2k, below a unit once 2k passes P + 1
		Int Einv(0);
		if (2 * k <= ip + 1) Einv = (Eng::S() * Eng::S()) / (E * Eng::p10(static_cast<unsigned>(2 * k)));
		const Int V = (E - Einv) / Int(2);
		return dfloat_kernel::decide(res, s, static_cast<int>(k) - ip, V, Int(static_cast<long long>(7 * err + 3)), last);
	});
	if (!overflow && r.isinf()) errno = ERANGE;
	return r;
}

// hyperbolic cosine of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> cosh(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) return Dfloat(SpecificValue::infpos);
	if (x.iszero()) return Dfloat(1);
	constexpr long long limit = dfloat_kernel::exp_limit<Dfloat>(231, 100);
	bool overflow = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		if (dfloat_kernel::past_limit<Eng>(N, q, limit)) {
			overflow = true;
			res = dfloat_kernel::exp_out_of_range<Dfloat>(false);
			return true;
		}
		bool inexact{ false };
		const Int A = Eng::scale(N, q + static_cast<int>(Eng::Q), inexact);
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, false, inexact ? 1 : 0, k, err);
		Int Einv(0);
		if (2 * k <= ip + 1) Einv = (Eng::S() * Eng::S()) / (E * Eng::p10(static_cast<unsigned>(2 * k)));
		const Int V = (E + Einv) / Int(2);
		return dfloat_kernel::decide(res, false, static_cast<int>(k) - ip, V, Int(static_cast<long long>(7 * err + 3)), last);
	});
	if (!overflow && r.isinf()) errno = ERANGE;
	return r;
}

// hyperbolic tangent of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> tanh(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat special;
	if (dfloat_kernel::odd_special(x, special)) return special;
	if (x.isinf()) return x.isneg() ? Dfloat(-1) : Dfloat(1);
	// 1 - tanh|x| = 2 / (e^2|x| + 1) < 10^-(ndigits + 2) once |x| > 1.16 (ndigits + 2): +-1
	constexpr long long one_limit = 12 * (static_cast<long long>(ndigits) + 2) / 10 + 2;
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		if (dfloat_kernel::top_digit<Eng>(N, q) <= -2) {
			// |x| < 0.1: tanh(x) = x G / (1 + x G), G the expm1 factor of 2x
			unsigned long long eg{ 0 };
			const Int G = Eng::expm1_factor(Int(2) * N, q, false, eg);
			bool inexact{ false };
			const Int X = Eng::scale(N, q + ip, inexact);
			const Int F = Eng::div(G, Eng::S() + Eng::mul(X, G));
			return dfloat_kernel::decide(res, s, q - ip, N * F, N * Int(static_cast<long long>(eg + 4)), last);
		}
		if (dfloat_kernel::past_limit<Eng>(N, q, one_limit)) { res = s ? Dfloat(-1) : Dfloat(1); return true; }
		bool inexact{ false };
		const Int A = Eng::scale(Int(2) * N, q + static_cast<int>(Eng::Q), inexact);
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, false, inexact ? 1 : 0, k, err);   // e^2|x| = E 10^(k - P)
		Int R(0);                                                             // 2 / (e^2|x| + 1)
		unsigned long long eR = 8;
		if (k <= ip) {
			R = (Int(2) * Eng::S() * Eng::S()) / (E * Eng::p10(static_cast<unsigned>(k)) + Eng::S());
			eR = 2 * err + 2;
		}
		return dfloat_kernel::decide(res, s, -ip, Eng::S() - R, Int(static_cast<long long>(eR)), last);
	});
}

// inverse hyperbolic sine of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> asinh(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat special;
	if (dfloat_kernel::odd_special(x, special)) return special;
	if (x.isinf()) return x;
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		const int top = dfloat_kernel::top_digit<Eng>(N, q);
		if (top <= -2) {                                                      // |x| < 0.1: x F(x)
			unsigned long long ef{ 0 };
			const Int F = dfloat_kernel::asinh_factor<Eng>(N, q, ef);
			return dfloat_kernel::decide(res, s, q - ip, N * F, N * Int(static_cast<long long>(ef)), last);
		}
		unsigned long long err{ 0 };
		bool neg{ false };
		if (2 * top >= ip + 2) {
			// |x| >= 10^((P + 2)/2): asinh = log(2|x|) + 1/(4x^2) - ..., the rest below a unit
			const Int V = Eng::log(Int(2) * N, q, neg, err);
			return dfloat_kernel::decide(res, s, -ip, V, Int(static_cast<long long>(err + 1)), last);
		}
		const Int V = dfloat_kernel::log_x_plus_root<Eng>(N, q, true, err);
		return dfloat_kernel::decide(res, s, -ip, V, Int(static_cast<long long>(err)), last);
	});
}

// inverse hyperbolic cosine of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> acosh(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	const Dfloat one(1);
	if (x < one) { errno = EDOM; return dfloat_kernel::quiet_nan<Dfloat>(); }   // -inf and -0 included
	if (x == one) return Dfloat(0);
	if (x.isinf()) return x;
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		dfloat_kernel::strip(N, q);
		const int top = dfloat_kernel::top_digit<Eng>(N, q);
		if (q < 0) {
			const Int& unit = Eng::p10(static_cast<unsigned>(-q));
			const Int D = N - unit;                                           // d = x - 1 = D 10^q, exact
			if (Int(10000) * D < Int(45) * unit) {
				// d < 0.0045: acosh(x) = log1p(t), t = d + sqrt(2d + d^2) < 0.0995.  u = 2d + d^2 =
				// U 10^(2q) exactly, its root to P + 4 digits, t = T 10^(q - s) within a unit of T
				const Int U = Int(2) * D * unit + D * D;
				unsigned sh = 0;
				const unsigned ud = Eng::count_digits(U);
				while (ud + 2 * sh < 2 * P + 8) ++sh;
				const Int R = dfloat_kernel::isqrt(U * Eng::p10(2 * sh));
				const Int T = R + D * Eng::p10(sh);
				const int qt = q - static_cast<int>(sh);
				unsigned long long ef{ 0 };
				const Int F = Eng::log1p_factor(T, qt, false, ef);
				// T's unit of error moves log1p by F 10^(qt - P), at most S units of T F
				return dfloat_kernel::decide(res, false, qt - ip, T * F, T * Int(static_cast<long long>(ef)) + Int(2) * Eng::S(), last);
			}
		}
		unsigned long long err{ 0 };
		bool neg{ false };
		if (2 * top >= ip + 2) {
			// x >= 10^((P + 2)/2): acosh = log(2x) - 1/(4x^2) - ..., the rest below a unit
			const Int V = Eng::log(Int(2) * N, q, neg, err);
			return dfloat_kernel::decide(res, false, -ip, V, Int(static_cast<long long>(err + 1)), last);
		}
		const Int V = dfloat_kernel::log_x_plus_root<Eng>(N, q, false, err);
		return dfloat_kernel::decide(res, false, -ip, V, Int(static_cast<long long>(err)), last);
	});
}

// inverse hyperbolic tangent of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> atanh(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat special;
	if (dfloat_kernel::odd_special(x, special)) return special;
	const Dfloat one(1);
	const Dfloat ax = abs(x);
	if (one < ax) { errno = EDOM; return dfloat_kernel::quiet_nan<Dfloat>(); }   // +-inf included
	if (ax == one) { errno = ERANGE; return x.isneg() ? Dfloat(SpecificValue::infneg) : Dfloat(SpecificValue::infpos); }
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		dfloat_kernel::strip(N, q);
		if (dfloat_kernel::top_digit<Eng>(N, q) <= -2) {                      // |x| < 0.1: x F(x)
			unsigned long long ef{ 0 };
			const Int F = dfloat_kernel::atanh_factor<Eng>(N, q, ef);
			return dfloat_kernel::decide(res, s, q - ip, N * F, N * Int(static_cast<long long>(ef)), last);
		}
		// 0.1 <= |x| < 1, so q < 0: 1 + |x| in [1.1, 2) and 1 - |x| in (0, 0.9], both exact
		const Int& unit = Eng::p10(static_cast<unsigned>(-q));
		bool n1{ false }, n2{ false };
		unsigned long long e1{ 0 }, e2{ 0 };
		const Int L1 = Eng::log(unit + N, q, n1, e1);
		const Int L2 = Eng::log(unit - N, q, n2, e2);                       // log(1 - |x|) < 0: its magnitude
		return dfloat_kernel::decide(res, s, -ip, (L1 + L2) / Int(2), Int(static_cast<long long>((e1 + e2) / 2 + 2)), last);
	});
}

}} // namespace sw::universal
