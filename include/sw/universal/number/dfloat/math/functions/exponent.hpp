#pragma once
// exponent.hpp: exponent functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// exp, exp2, exp10 and expm1 are decimal-native and correctly rounded (#2166): they used to be
// dfloat(std::f(double(x))), 16 digits at most.  The kernels are in math/decimal_kernel.hpp.
#include <cerrno>
#include <universal/number/dfloat/math/decimal_kernel.hpp>

namespace sw { namespace universal {

namespace dfloat_kernel {

// |x| past which exp overflows to inf or underflows to 0, in units of 1: the result's decimal
// exponent would pass the dfloat's range by 2, times ln(10) < 2.31 (log2(10) < 3.33 for exp2)
template<typename Dfloat>
constexpr long long exp_limit(long long num, long long den) {
	const long long hi = static_cast<long long>(Dfloat::emax) + static_cast<long long>(Dfloat::ndigits);
	const long long lo = -static_cast<long long>(Dfloat::emin);
	return ((hi > lo ? hi : lo) + 2) * num / den + 1;
}

// the out-of-range result: inf for a large positive argument, +0 for a large negative one
template<typename Dfloat>
inline Dfloat exp_out_of_range(bool negative) {
	errno = ERANGE;
	return negative ? Dfloat(0) : Dfloat(SpecificValue::infpos);
}

// is x = N 10^q with |x| >= limit?  The limit is below 10^18 for any dfloat whose exponent fits
// an int, so a larger x is past it without converting.
template<typename Eng>
inline bool past_limit(const typename Eng::Int& N, int q, long long limit) {
	using Int = typename Eng::Int;
	const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
	if (top >= 18) return true;
	if (top < 0) return false;
	bool inexact{ false };
	const Int X = Eng::scale(N, q, inexact);                       // the integer part of |x|
	return !(X < Int(limit));
}

} // namespace dfloat_kernel

// Base-e exponential function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> exp(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) return x.isneg() ? Dfloat(0) : x;
	if (x.iszero()) return Dfloat(1);
	constexpr long long limit = dfloat_kernel::exp_limit<Dfloat>(231, 100);
	bool overflow = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		if (dfloat_kernel::past_limit<Eng>(N, q, limit)) { overflow = true; res = dfloat_kernel::exp_out_of_range<Dfloat>(s); return true; }
		bool inexact{ false };
		const Int A = Eng::scale(N, q + static_cast<int>(Eng::Q), inexact);
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, s, inexact ? 1 : 0, k, err);
		return dfloat_kernel::decide(res, false, static_cast<int>(k) - static_cast<int>(P), E, Int(static_cast<long long>(err)), last);
	});
	if (!overflow && (r.isinf() || r.iszero())) errno = ERANGE;
	return r;
}

// Base-2 exponential function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> exp2(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) return x.isneg() ? Dfloat(0) : x;
	if (x.iszero()) return Dfloat(1);
	constexpr long long limit = dfloat_kernel::exp_limit<Dfloat>(333, 100);
	bool overflow = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		dfloat_kernel::strip(N, q);
		if (dfloat_kernel::past_limit<Eng>(N, q, limit)) { overflow = true; res = dfloat_kernel::exp_out_of_range<Dfloat>(s); return true; }
		if (q >= 0) {
			// An integer j: 2^j and 2^-j = 5^j 10^-j are computed exactly, rounded once, when they
			// can be representable or a rounding midpoint (a midpoint ends in 5).  2^j has ndigits
			// digits at most for j < 3.33 ndigits, and 5^j has ndigits + 1 for j < 1.44 (ndigits + 1);
			// 4 ndigits covers both, and an exact representable 2^j keeps exponent 0.  Past that the
			// result is neither, and the general path rounds it.
			bool inexact{ false };
			const long long j = static_cast<long long>(Eng::scale(N, q, inexact));
			// and 5^j, 0.7 j + 1 digits, must fit the engine's integer
			if (j <= 4 * static_cast<long long>(ndigits) && 7 * j / 10 + 2 <= static_cast<long long>(Eng::digits)) {
				Int V(1);
				if (s) { for (long long i = 0; i < j; ++i) V *= Int(5); }
				else   { V <<= static_cast<int>(j); }
				res = dfloat_kernel::round_to<Dfloat>(false, s ? -static_cast<int>(j) : 0, V);
				return true;
			}
		}
		bool inexact{ false };
		const Int X = Eng::scale(N, q + static_cast<int>(Eng::Q), inexact);   // |x|: error <= 1
		const Int& pQ = Eng::p10(Eng::Q);
		const Int A = (X * Eng::ln2_Q()) / pQ;                              // |x| ln(2)
		const unsigned long long eA = static_cast<unsigned long long>(static_cast<long long>(X / pQ)) + 3;
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, s, eA, k, err);
		return dfloat_kernel::decide(res, false, static_cast<int>(k) - static_cast<int>(P), E, Int(static_cast<long long>(err)), last);
	});
	if (!overflow && (r.isinf() || r.iszero())) errno = ERANGE;
	return r;
}

// Base-10 exponential function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> exp10(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) return x.isneg() ? Dfloat(0) : x;
	if (x.iszero()) return Dfloat(1);
	constexpr long long limit = dfloat_kernel::exp_limit<Dfloat>(1, 1);
	bool overflow = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		dfloat_kernel::strip(N, q);
		if (dfloat_kernel::past_limit<Eng>(N, q, limit)) { overflow = true; res = dfloat_kernel::exp_out_of_range<Dfloat>(s); return true; }
		if (q >= 0) {                                                       // 10^j is exact
			bool inexact{ false };
			const long long j = static_cast<long long>(Eng::scale(N, q, inexact));
			res = dfloat_kernel::round_to<Dfloat>(false, static_cast<int>(s ? -j : j), Int(1));
			return true;
		}
		// |x| = j + f with |f| <= 1/2: exp10(|x|) = 10^j exp(f ln(10))
		bool inexact{ false };
		const Int X = Eng::scale(N, q + static_cast<int>(Eng::Q), inexact);
		const Int& pQ = Eng::p10(Eng::Q);
		long long j = static_cast<long long>(X / pQ);
		Int F = X - Int(j) * pQ;
		bool fneg = false;
		if (pQ < Int(2) * F) { ++j; F = pQ - F; fneg = true; }
		const Int A = (F * Eng::ln10_Q()) / pQ;                             // error <= 2.31 + 1
		const Int Y = A / Eng::p10(7);
		unsigned long long err{ 0 };
		const Int E = Eng::exp_core(Y, fneg != s, 1, err);
		const long long k = s ? -j : j;
		return dfloat_kernel::decide(res, false, static_cast<int>(k) - static_cast<int>(P), E, Int(static_cast<long long>(err)), last);
	});
	if (!overflow && (r.isinf() || r.iszero())) errno = ERANGE;
	return r;
}

// Base-e exponential function exp(x)-1
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> expm1(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) return x.isneg() ? Dfloat(-1) : x;
	if (x.iszero()) return x;                                               // expm1(+-0) is +-0
	constexpr long long limit = dfloat_kernel::exp_limit<Dfloat>(231, 100);
	bool overflow = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using Eng = dfloat_kernel::engine<P, ndigits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = dfloat_kernel::significand_of<Eng>(x, s, q);
		const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
		if (top <= -2) {                                                    // |x| < 0.1: x G(x), x exact
			unsigned long long eg{ 0 };
			const Int G = Eng::expm1_factor(N, q, s, eg);
			return dfloat_kernel::decide(res, s, q - static_cast<int>(P), N * G, N * Int(static_cast<long long>(eg)), last);
		}
		if (dfloat_kernel::past_limit<Eng>(N, q, limit)) {
			if (s) { res = Dfloat(-1); return true; }                        // exp(x) is far below a unit of -1
			overflow = true;
			res = dfloat_kernel::exp_out_of_range<Dfloat>(false);
			return true;
		}
		bool inexact{ false };
		const Int A = Eng::scale(N, q + static_cast<int>(Eng::Q), inexact);
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, s, inexact ? 1 : 0, k, err);     // exp(x) = E 10^(k - P)
		const int ip = static_cast<int>(P);
		if (!s) {                                                           // k >= 0
			if (k <= ip) return dfloat_kernel::decide(res, false, static_cast<int>(k) - ip, E - Eng::p10(static_cast<unsigned>(ip - k)), Int(static_cast<long long>(err)), last);
			return dfloat_kernel::decide(res, false, static_cast<int>(k) - ip, E, Int(static_cast<long long>(err + 1)), last);
		}
		// x <= -0.1, k <= 0: expm1(x) = exp(x) - 1 in (-1, -0.09], in units of 10^-P
		Int Ep(0);
		unsigned long long eE = 1;
		if (-k <= ip) {
			Ep = E / Eng::p10(static_cast<unsigned>(-k));
			if (-k < 19) {
				unsigned long long d = 1;
				for (long long i = 0; i < -k; ++i) d *= 10;
				eE = err / d + 1;
			}
		}
		return dfloat_kernel::decide(res, true, -ip, Eng::S() - Ep, Int(static_cast<long long>(eE)), last);
	});
	if (!overflow && r.isinf()) errno = ERANGE;
	return r;
}

}} // namespace sw::universal
