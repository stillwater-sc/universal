#pragma once
// logarithm.hpp: logarithm functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// log, log2, log10 and log1p are decimal-native and correctly rounded (#2166): they used to be
// dfloat(std::f(double(x))), 16 digits at most, and inf for an argument past 1e308.  The
// kernels are in math/decimal_kernel.hpp.
#include <cerrno>
#include <universal/number/dfloat/math/decimal_kernel.hpp>

namespace sw { namespace universal {

namespace dfloat_kernel {

// The special values of log, log2 and log10: a quiet NaN for a NaN and for x < 0 (EDOM), -inf for +-0 (a
// pole, ERANGE), +inf for +inf.  Returns true when x is one of them.
template<typename Dfloat>
inline bool log_special(const Dfloat& x, Dfloat& r) {
	if (x.isnan()) { r = quiet_nan<Dfloat>(); return true; }
	if (x.iszero()) { errno = ERANGE; r = Dfloat(SpecificValue::infneg); return true; }
	if (x.isneg()) { errno = EDOM; r.setnan(NAN_TYPE_QUIET); return true; }
	if (x.isinf()) { r = x; return true; }
	return false;
}

// For x = N 10^q in (0.9, 1.1), the exact difference x - 1 = (-1)^neg D 10^q, which the log1p
// kernel takes with its full relative accuracy.  Returns false when x is outside that interval.
template<typename Eng>
inline bool near_one(const typename Eng::Int& N, int q, typename Eng::Int& D, bool& neg) {
	using Int = typename Eng::Int;
	const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
	if (top != 0 && top != -1) return false;
	if (q >= 0) return false;                                       // an integer 2..9
	const Int& one = Eng::p10(static_cast<unsigned>(-q));
	if (N < one) { D = one - N; neg = true; } else { D = N - one; neg = false; }
	return Int(10) * D < one;
}

} // namespace dfloat_kernel

// Natural logarithm of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> log(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat special;
	if (dfloat_kernel::log_special(x, special)) return special;
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		dfloat_kernel::strip(N, q);
		if (q == 0 && N == Int(1)) { res = Dfloat(0); return true; }         // log(1) = +0
		const int ip = static_cast<int>(P);
		Int D;
		bool dneg{ false };
		if (dfloat_kernel::near_one<Eng>(N, q, D, dneg)) {
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(D, q, dneg, ef);
			return dfloat_kernel::decide(res, dneg, q - ip, D * F, D * Int(static_cast<long long>(ef)), last);
		}
		bool neg{ false };
		unsigned long long err{ 0 };
		const Int V = Eng::log(N, q, neg, err);
		return dfloat_kernel::decide(res, neg, -ip, V, Int(static_cast<long long>(err)), last);
	});
}

// Binary logarithm of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> log2(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat special;
	if (dfloat_kernel::log_special(x, special)) return special;
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		dfloat_kernel::strip(N, q);
		// x = 2^j exactly: N a power of two with q = 0, or N = 5^-q (2^q = 5^-q 10^q)
		if (q == 0) {
			int ones = 0, j = 0;
			for (unsigned i = 0; i < Int::nbits; ++i) if (N.at(i)) { ++ones; j = static_cast<int>(i); }
			if (ones == 1) { res = Dfloat(j); return true; }
		}
		else if (q < 0) {
			Int p5(1);
			for (int i = 0; i < -q && !(N < p5); ++i) p5 *= Int(5);
			if (p5 == N) { res = Dfloat(q); return true; }
		}
		const int ip = static_cast<int>(P);
		Int D;
		bool dneg{ false };
		if (dfloat_kernel::near_one<Eng>(N, q, D, dneg)) {
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(D, q, dneg, ef);
			const Int F2 = Eng::div(F, Eng::ln2_P());                       // error <= 1.45 ef + 3
			return dfloat_kernel::decide(res, dneg, q - ip, D * F2, D * Int(static_cast<long long>(2 * ef + 3)), last);
		}
		bool neg{ false };
		unsigned long long err{ 0 };
		const Int V = Eng::log(N, q, neg, err);
		const Int V2 = (V * Eng::p10(Eng::Q)) / Eng::ln2_Q();                // error <= 1.45 err + 2
		return dfloat_kernel::decide(res, neg, -ip, V2, Int(static_cast<long long>(2 * err + 3)), last);
	});
}

// Decimal logarithm of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> log10(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat special;
	if (dfloat_kernel::log_special(x, special)) return special;
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		dfloat_kernel::strip(N, q);
		if (N == Int(1)) { res = Dfloat(q); return true; }                   // log10(10^q) = q, exactly
		const int ip = static_cast<int>(P);
		Int D;
		bool dneg{ false };
		if (dfloat_kernel::near_one<Eng>(N, q, D, dneg)) {
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(D, q, dneg, ef);
			const Int F10 = Eng::div(F, Eng::ln10_P());                     // error <= ef + 2
			return dfloat_kernel::decide(res, dneg, q - ip, D * F10, D * Int(static_cast<long long>(ef + 2)), last);
		}
		// log10(m 10^k) = k + log(m)/ln(10), m in [1, 10)
		const unsigned nd = Eng::count_digits(N);
		const long long k = static_cast<long long>(q) + nd - 1;
		bool inexact{ false };
		const Int M = Eng::scale(N, ip - static_cast<int>(nd - 1), inexact);
		unsigned long long err{ 0 };
		const Int L = Eng::log_mantissa(M, inexact ? 1 : 0, err);
		const Int f = Eng::div(L, Eng::ln10_P());                           // in [0, 1): error <= err + 2
		const Int K = Int(k < 0 ? -k : k) * Eng::S();
		return dfloat_kernel::decide(res, k < 0, -ip, (k < 0) ? K - f : K + f, Int(static_cast<long long>(err + 2)), last);
	});
}

// Natural logarithm of 1+x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> log1p(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.iszero()) return x;                                              // log1p(+-0) is +-0
	const Dfloat minus_one(-1);
	if (x == minus_one) { errno = ERANGE; return Dfloat(SpecificValue::infneg); }
	if (x < minus_one) { errno = EDOM; Dfloat nan; nan.setnan(NAN_TYPE_QUIET); return nan; }
	if (x.isinf()) return x;
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		const int ip = static_cast<int>(P);
		const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
		if (top <= -2) {                                                    // |x| < 0.1: x F(x), x exact
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(N, q, s, ef);
			return dfloat_kernel::decide(res, s, q - ip, N * F, N * Int(static_cast<long long>(ef)), last);
		}
		bool neg{ false };
		unsigned long long err{ 0 };
		if (!s && top >= ip) {                                              // x >= 10^P: log(1 + 1/x) < 1 unit
			const Int V = Eng::log(N, q, neg, err);
			return dfloat_kernel::decide(res, false, -ip, V, Int(static_cast<long long>(err + 1)), last);
		}
		// 1 + x, exact: q <= P here, and -q <= ndigits since |x| >= 0.1
		Int Y;
		int qy = 0;
		if (q >= 0)  { Y = N * Eng::p10(static_cast<unsigned>(q)) + Int(1); }
		else if (!s) { Y = N + Eng::p10(static_cast<unsigned>(-q)); qy = q; }
		else         { Y = Eng::p10(static_cast<unsigned>(-q)) - N; qy = q; }  // x in (-1, -0.1]
		const Int V = Eng::log(Y, qy, neg, err);
		return dfloat_kernel::decide(res, neg, -ip, V, Int(static_cast<long long>(err)), last);
	});
}

}} // namespace sw::universal
