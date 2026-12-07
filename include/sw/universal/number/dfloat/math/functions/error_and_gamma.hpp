#pragma once
// error_and_gamma.hpp: error and gamma functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// erf, erfc, tgamma and lgamma are correctly rounded and decimal-native (#2173).  They used to be
// dfloat(std::f(double(x))): 16 digits and double's range, so erfc underflowed at x = 27 instead of
// decimal128's x = 119, and tgamma overflowed at 172 instead of 1757.  The kernels are in
// math/decimal_erf_gamma_kernel.hpp, and each result rounds once after the Ziv test of exp and log:
//
//   erf, erfc   a series at a working precision chosen from x, for x^2 < 2.3 (P + 3); erfc's
//               asymptotic series past it; erf = 1 - erfc there, erfc(-x) = 2 - erfc(x)
//   lgamma      Stirling with 60 exact Bernoulli coefficients after a shift; reflection for x < 0
//   tgamma      exact factorials for small positive integers, exp(lgamma) otherwise, and
//               pi / (sin(pi x) Gamma(1 - x)) for x < 0
//
// As in the kernel (see ziv), a result is correctly rounded unless it lies within about
// 10^-(2 ndigits + 30) of a rounding midpoint, up to 85 digits; wider dfloats are evaluated at
// max_precision.  lgamma is computed to an absolute 10^-P, so its relative accuracy falls near its
// zeros (x = 1, 2 are exact; x = 1 + 10^-(ndigits - 1) keeps it through the second evaluation).
#include <cerrno>
#include <universal/number/dfloat/math/decimal_kernel.hpp>
#include <universal/number/dfloat/math/decimal_erf_gamma_kernel.hpp>
#include <universal/number/dfloat/math/functions/exponent.hpp>

namespace sw { namespace universal {

namespace dfloat_kernel {

// x^2 >= 2.3026 (P + 3): erfc's asymptotic series reaches 10^-(P + 3)
template<typename Eng>
inline bool erf_asymptotic_range(const typename Eng::Int& N, int q) {
	using Int = typename Eng::Int;
	constexpr long long P = static_cast<long long>(Eng::Q) - 7;
	const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
	if (top >= 3) return true;
	bool inexact{ false };
	const Int x2 = Eng::scale(N * N, 2 * q, inexact);                     // floor(x^2)
	const long long L1 = (P + 3) * 2302585093LL / 1000000000LL + 1;
	return !(x2 < Int(L1));
}

// erf(|x|) or erfc(|x|) as V 10^e with error err, for a finite nonzero x below the exp limit when
// the asymptotic series is used; complement selects erfc
template<typename Dfloat, unsigned P>
inline bool erf_eval(const Dfloat& x, bool complement, Dfloat& res, bool last, bool& tiny) {
	using Eng = engine<P, Dfloat::ndigits>;
	using Int = typename Eng::Int;
	const int ip = static_cast<int>(P);
	bool s{ false };
	int q{ 0 };
	const Int N = significand_of<Eng>(x, s, q);
	const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
	if (!erf_asymptotic_range<Eng>(N, q)) {
		erf_series<P, Dfloat::ndigits> es;
		using WInt = typename erf_series<P, Dfloat::ndigits>::Int;
		if (!complement) {
			es.evaluate(N, q, 1);                                           // erf(x) = x G 10^-W
			const WInt Nw = recast<WInt>(N);
			return decide_wide(res, s, q - static_cast<int>(es.W), Nw * es.G, Nw * es.eG + Nw, last);
		}
		es.evaluate(N, q, 2);
		const WInt XG = (es.X * es.G) / es.SP;                               // erf|x| at W digits
		const WInt err = (es.X * es.eG + es.G * es.eX) / es.SP + WInt(3);
		return decide_wide(res, false, -static_cast<int>(es.W), s ? es.SP + XG : es.SP - XG, err, last);
	}
	// |x| past the asymptotic threshold: erfc|x| tiny, or 0 past the exp limit
	constexpr long long limit = exp_limit<Dfloat>(231, 100);
	if (top >= 5 || past_limit<Eng>(N * N, 2 * q, limit)) {
		if (complement && !s) { tiny = true; res = Dfloat(0); return true; }
		res = complement ? Dfloat(2) : (s ? Dfloat(-1) : Dfloat(1));
		return true;
	}
	int e{ 0 };
	Int err;
	const Int V = erfc_asymptotic<Eng>(N, q, e, err);
	if (complement && !s) return decide(res, false, e, V, err, last);
	// erf|x| = 1 - erfc|x|, erfc(-|x|) = 2 - erfc|x|, at P digits
	bool inexact{ false };
	const Int T = Eng::scale(V, e + ip, inexact);
	const Int eT = Eng::scale(err, e + ip, inexact) + Int(2);
	if (complement) return decide(res, false, -ip, Int(2) * Eng::S() - T, eT, last);
	return decide(res, s, -ip, Eng::S() - T, eT, last);
}

// is x a nonpositive integer?  (the poles of the gamma functions)
template<typename Dfloat>
inline bool gamma_pole(const Dfloat& x) {
	if (x.iszero()) return true;
	if (!x.isneg()) return false;
	return trunc(x) == x;
}

// tgamma of a positive integer n whose (n - 1)! has at most 4 ndigits + 60 digits: exact, rounded
// once.  False when x is not such an integer.
template<typename Dfloat>
inline bool exact_factorial(const Dfloat& x, Dfloat& r) {
	using Int = decimal_int<4 * Dfloat::ndigits + 80>;
	if (x.isneg() || !(trunc(x) == x) || Dfloat(1000) < x) return false;
	bool s{ false };
	int q{ 0 };
	typename Dfloat::significand_t sig;
	x.unpack(s, q, sig);
	Int N = recast<Int>(sig);
	strip(N, q);
	const long long n = static_cast<long long>(N * p10_cached<Int>(static_cast<unsigned>(q)));
	Int f(1);
	const Int cap = p10_cached<Int>(4 * Dfloat::ndigits + 60);
	for (long long i = 2; i < n; ++i) {
		f *= Int(i);
		if (cap < f) return false;
	}
	r = round_to<Dfloat>(false, 0, f);
	return true;
}

} // namespace dfloat_kernel

// error function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> erf(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.iszero()) return x;
	if (x.isinf()) return x.isneg() ? Dfloat(-1) : Dfloat(1);
	bool tiny = false;
	return dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		return dfloat_kernel::erf_eval<Dfloat, P>(x, false, res, last, tiny);
	});
}

// complementary error function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> erfc(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.iszero()) return Dfloat(1);
	if (x.isinf()) return x.isneg() ? Dfloat(2) : Dfloat(0);
	bool tiny = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		return dfloat_kernel::erf_eval<Dfloat, P>(x, true, res, last, tiny);
	});
	if (tiny || r.iszero()) errno = ERANGE;
	return r;
}

// true gamma function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> tgamma(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) {
		if (x.isneg()) { errno = EDOM; return dfloat_kernel::quiet_nan<Dfloat>(); }
		return x;
	}
	if (x.iszero()) { errno = ERANGE; return Dfloat(x.isneg() ? SpecificValue::infneg : SpecificValue::infpos); }
	if (dfloat_kernel::gamma_pole(x)) { errno = EDOM; return dfloat_kernel::quiet_nan<Dfloat>(); }
	Dfloat exact;
	if (dfloat_kernel::exact_factorial(x, exact)) {            // (n - 1)! can pass a narrow exponent range
		if (exact.isinf()) errno = ERANGE;
		return exact;
	}
	constexpr long long limit = dfloat_kernel::exp_limit<Dfloat>(231, 100);
	bool range = false;
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using GK = dfloat_kernel::gamma_kernel<P, ndigits>;
		using Eng = typename GK::Eng;
		using EInt = typename Eng::Int;
		using Int = typename GK::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const EInt N = dfloat_kernel::significand_of<Eng>(x, s, q);
		// the sign of sin(pi x) for x < 0, and N, q of the argument whose lgamma is taken
		EInt Ny(N);
		int qy = q;
		bool rneg = false;
		int es_{ 0 };
		EInt Sv, eSv;
		if (s) {
			Sv = GK::sin_pi(N, q, es_, eSv, rneg);
			if (GK::tiny_argument(q)) { Ny = EInt(1); qy = 0; }            // Gamma(1 + |x|) = 1 - 0.58 |x|
			else Ny = N + Eng::p10(static_cast<unsigned>(-q));              // 1 - x = 1 + |x|, exact
		}
		const int topy = qy + static_cast<int>(Eng::count_digits(Ny)) - 1;
		const Int Lim = Int(limit) * dfloat_kernel::p10_cached<Int>(P);
		auto out_of_range = [&]() {
			range = true;
			res = s ? Dfloat(0) : Dfloat(SpecificValue::infpos);           // Gamma(1 - x) huge: x < 0 underflows
			if (s && rneg) res = -res;
			return true;
		};
		if (topy >= 9) return out_of_range();
		bool lneg{ false };
		Int eL;
		Int L(0);                                                          // lgamma(x), or lgamma(1 - x)
		if (s && qy == 0 && Ny == EInt(1)) eL = Int(1);                    // lgamma(1 + |x|) is below 10^-(P + 2)
		else L = GK::lgamma(Ny, qy, lneg, eL);
		// x < 0: Gamma(x) = pi / (sin(pi x) Gamma(1 - x)), and 1/|sin(pi x)| < 10^dec lifts a Gamma(1 - x)
		// past the limit back into the subnormal range: decimal32 Gamma(-72.00001) ~= -1.63e-99
		Int LimX = Lim;
		if (s) {
			const long long dec = 1 - static_cast<long long>(es_) - static_cast<long long>(Eng::count_digits(Sv));
			if (dec > 0) LimX += Int(dec * 231 / 100 + 1) * dfloat_kernel::p10_cached<Int>(P);
		}
		if (!lneg && !(L < LimX)) return out_of_range();
		const EInt A = dfloat_kernel::recast<EInt>(L * Int(10000000));     // at Q digits
		const unsigned long long eA = static_cast<unsigned long long>(static_cast<long long>(eL)) * 10000000ull + 10;
		long long k{ 0 };
		unsigned long long eE{ 0 };
		const EInt E = Eng::exp_reduced(A, lneg, eA, k, eE);              // Gamma = E 10^(k - P)
		if (!s) return dfloat_kernel::decide(res, false, static_cast<int>(k) - ip, E, EInt(static_cast<long long>(eE)), last);
		// Gamma(x) = pi / (sin(pi x) Gamma(1 - x)), sin(pi x) = Sv 10^es_
		const Int D1 = dfloat_kernel::recast<Int>(Sv) * dfloat_kernel::recast<Int>(E);
		const unsigned m = dfloat_kernel::fast_digits(D1) + 3;
		const Int PI = Int(2) * dfloat_kernel::recast<Int>(dfloat_kernel::pi_half_P<Eng>());
		const Int V = (PI * dfloat_kernel::p10_cached<Int>(m)) / D1;
		const Int err = (V * dfloat_kernel::recast<Int>(eSv)) / dfloat_kernel::recast<Int>(Sv)
		              + (V * Int(static_cast<long long>(eE))) / dfloat_kernel::recast<Int>(E) + (V * Int(3)) / PI + Int(3);
		return dfloat_kernel::decide_wide(res, rneg, -static_cast<int>(m) - es_ - static_cast<int>(k), V, err, last);
	});
	if (range || r.isinf() || r.iszero()) errno = ERANGE;
	return r;
}

// log of the gamma function
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> lgamma(dfloat<ndigits, es, Encoding, bt> x) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.isinf()) return Dfloat(SpecificValue::infpos);
	if (dfloat_kernel::gamma_pole(x)) { errno = ERANGE; return Dfloat(SpecificValue::infpos); }
	if (x == Dfloat(1) || x == Dfloat(2)) return Dfloat(0);
	Dfloat r = dfloat_kernel::ziv<Dfloat>([&]<unsigned P>(Dfloat& res, bool last) -> bool {
		using GK = dfloat_kernel::gamma_kernel<P, ndigits>;
		using Eng = typename GK::Eng;
		using EInt = typename Eng::Int;
		using Int = typename GK::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const EInt N = dfloat_kernel::significand_of<Eng>(x, s, q);
		const int top = q + static_cast<int>(Eng::count_digits(N)) - 1;
		if (!s && top > ip + static_cast<int>(ndigits) + 10) {
			// lgamma(x) = x (ln x - 1) - ln(x)/2 + ..., the rest below a unit of x 10^-P
			bool lneg{ false };
			unsigned long long el{ 0 };
			const EInt L = Eng::log(N, q, lneg, el);
			return dfloat_kernel::decide(res, false, q - ip, N * (L - Eng::S()), N * EInt(static_cast<long long>(el + 1)) + EInt(2), last);
		}
		if (!s) {
			bool lneg{ false };
			Int eL;
			const Int L = GK::lgamma(N, q, lneg, eL);
			return dfloat_kernel::decide_wide(res, lneg, -ip, L, eL, last);
		}
		// x < 0: lgamma(x) = ln(pi) - ln|sin(pi x)| - lgamma(1 - x)
		int es_{ 0 };
		EInt Sv, eSv;
		bool sneg{ false };
		Sv = GK::sin_pi(N, q, es_, eSv, sneg);
		bool lneg{ false };
		Int eL(1);
		Int Ly(0);                                                         // lgamma(1 - x), below 10^-(P + 2) for a tiny x
		if (!GK::tiny_argument(q)) Ly = GK::lgamma(N + Eng::p10(static_cast<unsigned>(-q)), q, lneg, eL);
		// ln|sin(pi x)|, with Sv cut to P + 10 digits
		Int M = dfloat_kernel::recast<Int>(Sv);
		int em = es_;
		GK::trim(M, em);
		bool sl{ false };
		Int eS;
		const Int Ls = dfloat_kernel::log_of<Eng>(M, em, sl, eS);
		const Int lnpi = Int(2) * GK::half_ln_2pi() - dfloat_kernel::recast<Int>(Eng::ln2_P());
		Int V = lnpi - (sl ? -Ls : Ls) - (lneg ? -Ly : Ly);
		const Int err = eL + eS + Int(6) + (dfloat_kernel::p10_cached<Int>(P) * dfloat_kernel::recast<Int>(eSv)) / dfloat_kernel::recast<Int>(Sv);
		const bool vneg = V.isneg();
		if (vneg) V = -V;
		return dfloat_kernel::decide_wide(res, vneg, -ip, V, err, last);
	});
	if (r.isinf()) errno = ERANGE;                                     // a finite x whose lgamma overflows
	return r;
}

}} // namespace sw::universal
