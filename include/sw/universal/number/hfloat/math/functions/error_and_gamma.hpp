#pragma once
// error_and_gamma.hpp: error and gamma functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// erf, erfc, tgamma and lgamma are hex-native and truncated (#2176).  They used to be
// hfloat(std::f(double(x))): hfp64's 56 and hfp128's 112 fraction bits were cut to 53, the double
// result was rounded to nearest before it was truncated, and erfc underflowed at double's 2^-1074
// rather than following the format.  The kernels are in math/hex_erf_gamma_kernel.hpp: erf's
// positive series with x exact, erfc as 1 - erf at twice the precision or by its asymptotic series
// down to the format's own underflow, and lgamma by Stirling's series with exact coefficients and
// the reflection formula for x < 0.  tgamma of a small positive integer is the exact factorial.
// Each result is truncated once, after the engine's Ziv test, or from its wider second evaluation.
//
// HFP has no NaN or infinity: tgamma at zero saturates to maxpos with errno = ERANGE (a pole), and
// at a negative integer returns zero with EDOM; lgamma at a pole saturates to maxpos with ERANGE.
// An overflow saturates and an underflow is zero, both with ERANGE.
#include <cerrno>
#include <cstdint>
#include <universal/number/hfloat/math/hex_kernel.hpp>
#include <universal/number/hfloat/math/hex_trig_kernel.hpp>
#include <universal/number/hfloat/math/hex_erf_gamma_kernel.hpp>
#include <universal/number/hfloat/math/functions/exponent.hpp>

namespace sw { namespace universal {

namespace hfloat_kernel {

// the smallest integer c with c^2 >= 0.7 (fbits + 8): past it erfc(x) < e^(-x^2) < 2^-(fbits + 8)
template<typename Hfloat>
constexpr int erf_saturation() {
	const long long t = 7 * (static_cast<long long>(Hfloat::fbits) + 8) / 10 + 1;
	int c = 1;
	while (static_cast<long long>(c) * c < t) ++c;
	return c;
}

// does the format hold the integer v (16^emax > v)?
template<typename Hfloat>
constexpr bool holds(long long v) {
	long long p = 1;
	for (int e = 0; e < Hfloat::emax && p <= v; ++e) p *= 16;
	return p > v;
}

// is x a negative integer or zero (a pole of gamma)?
template<typename Hfloat>
inline bool gamma_pole(const Hfloat& x) {
	if (x.iszero()) return true;
	if (!x.isneg()) return false;
	return trunc(x) == x;
}

// the parity of floor(x) for a non-integer x = -N 2^q < 0: Gamma(x) < 0 when floor(x) is odd
template<typename Int>
inline bool floor_is_odd(const Int& N, int q) {
	// floor(-y) = -ceil(y) = -(trunc(y) + 1) for a non-integer y = N 2^q
	Int t(N);
	if (q < 0) t >>= -q;
	return !t.at(0);                                                     // trunc(y) + 1 odd <=> trunc(y) even
}

// The gamma engine's NB.  Below |x| = 2^-(PG + 1) lgamma is -ln|x|, so the general path sees
// x = N 2^q with -q <= PG + fbits + 5, and (z - 1/2) ln z at the shifted z then takes up to
// 2 PG + fbits + 48 bits: the engine's integer, 2 max(PG, 2 NB + 64) + 160 bits, must hold them.
template<unsigned PG, unsigned fbits>
constexpr unsigned gamma_nb() {
	constexpr unsigned need = PG + (fbits > 112 ? (fbits - 112 + 1) / 2 : 0);
	return (need > 2 * fbits + 64) ? (need - 64 + 1) / 2 : fbits;
}

// lgamma(x) for x = (-1)^s N 2^q with |x| < 2^-(PG + 1): -ln|x|, since lgamma(x) + ln|x| =
// -gamma x + O(x^2) is below half a unit.  Positive.
template<typename GE>
inline typename GE::Int lgamma_tiny(const typename GE::Int& N, int q, typename GE::Int& err) {
	bool neg{ false };
	unsigned long long e{ 0 };
	const typename GE::Int L = GE::log(N, q, neg, e);              // |ln|x||, ln|x| < 0
	err = typename GE::Int(static_cast<long long>(e + 1));
	return L;
}

// is |x| a power of two (a single 1 bit in the fraction)?
template<typename Hfloat>
inline bool power_of_two(const Hfloat& x) {
	bool s{ false };
	int e{ 0 };
	typename Hfloat::frac_t f;
	x.decode_normalized(s, e, f);
	unsigned bits = 0;
	for (unsigned i = 0; i < Hfloat::fbits; ++i) if (f.test(i)) ++bits;
	return bits == 1;
}

// lgamma_pos shifts its argument up to 2^z0bits, which takes up to that many products and grows
// with the precision; past 140 hex digits the second evaluation's shift passes 2^24 products and
// its scale the int range.  Wider formats need Stirling coefficients generated for their
// precision (#2190).
template<typename Hfloat>
constexpr bool gamma_supported() { return Hfloat::fbits <= 560; }

} // namespace hfloat_kernel

// error function erf(x) = 2 / sqrt(pi) times the integral of e^(-t^2) from 0 to x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> erf(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (x.iszero()) return Hfloat(0);
	constexpr int cut = hfloat_kernel::erf_saturation<Hfloat>();
	const Hfloat ax = x.isneg() ? -x : x;
	if (hfloat_kernel::holds<Hfloat>(cut) && !(ax < Hfloat(cut))) {
		// erfc(|x|) is below a unit of the hfloat just below 1, which is the result
		const Hfloat r = hfloat_kernel::step(Hfloat(1), false);
		return x.isneg() ? -r : r;
	}
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, P + Hfloat::fbits>;   // the series' products: 2P + 1.44 x^2 bits
		using Int = typename TE::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<TE>(x, s, q);
		const auto v = hfloat_kernel::erf_series<TE>(N, q);
		return hfloat_kernel::decide(res, s, v.s, v.v, v.e, last);
	});
}

// complementary error function erfc(x) = 1 - erf(x)
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> erfc(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) {
		if (!hfloat_kernel::holds<Hfloat>(1)) errno = ERANGE;               // 1 saturates to maxpos
		return Hfloat(1);
	}
	const int top = hfloat_kernel::top_bit(x);
	if (top < -fbits - 1 && hfloat_kernel::holds<Hfloat>(1)) {
		// 2|x| / sqrt(pi) < 2^-fbits: just below 1 for x > 0, just above it (truncating to 1) for x < 0;
		// a format without 1 goes through the kernel
		return x.isneg() ? Hfloat(1) : hfloat_kernel::step(Hfloat(1), false);
	}
	constexpr int cut = hfloat_kernel::erf_saturation<Hfloat>();
	const Hfloat ax = x.isneg() ? -x : x;
	if (x.isneg() && hfloat_kernel::holds<Hfloat>(cut) && !(ax < Hfloat(cut))) {
		return hfloat_kernel::step(Hfloat(2), false);                   // 2 - erfc(|x|), just below 2
	}
	// erfc(x) < e^(-x^2) is below the smallest normal 2^(4 (emin - 1)) once x^2 > 2.8 (1 - emin) + 1:
	// |x| >= 2^t with 4^t past that
	if (!x.isneg()) {
		const long long need = 28LL * (1 - static_cast<long long>(Hfloat::emin)) / 10 + 2;
		if (top >= 1 && (top >= 31 || (1LL << (2 * top)) > need)) { errno = ERANGE; return Hfloat(0); }
	}
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, P + Hfloat::fbits>;   // the series' products: 2P + 1.44 x^2 bits
		using Int = typename TE::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<TE>(x, s, q);
		if (s) {                                                         // 1 + erf(|x|), no cancellation
			const auto v = hfloat_kernel::erf_series<TE>(N, q);
			Int err;
			const Int V = hfloat_kernel::rel_fixed<TE>(v, err);
			return hfloat_kernel::decide(res, false, -static_cast<int>(P), TE::S() + V, err, last);
		}
		// x^2 against the asymptotic threshold 0.7 (P + 8)
		bool inexact{ false };
		const Int X2 = TE::shift(N * N, 2 * q, inexact);                 // the integer part of x^2
		if (!(X2 < Int(7LL * (static_cast<long long>(P) + 8) / 10 + 1))) {
			const auto v = hfloat_kernel::erfc_asymptotic<TE>(N, q);
			return hfloat_kernel::decide(res, false, v.s, v.v, v.e, last);
		}
		// 1 - erf(x) at 2P + 32 bits: the cancellation takes at most 1.44 x^2 < P + 12 of them
		constexpr unsigned P2 = 2 * P + 32;
		using TE2 = hfloat_kernel::trig_engine<P2, P2>;
		using Int2 = typename TE2::Int;
		bool s2{ false };
		int q2{ 0 };
		const Int2 N2 = hfloat_kernel::significand_of<TE2>(x, s2, q2);
		const auto v = hfloat_kernel::erf_series<TE2>(N2, q2);
		Int2 err;
		const Int2 V = hfloat_kernel::rel_fixed<TE2>(v, err);
		return hfloat_kernel::decide(res, false, -static_cast<int>(P2), TE2::S() - V, err, last);
	});
}

// gamma function
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> tgamma(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	static_assert(hfloat_kernel::gamma_supported<Hfloat>(), "hfloat tgamma: formats past 140 hex digits are not supported yet (#2190)");
	if (x.iszero()) { errno = ERANGE; return Hfloat(SpecificValue::maxpos); }
	if (hfloat_kernel::gamma_pole(x)) { errno = EDOM; return Hfloat(0); }
	// a positive integer n <= 300: (n - 1)! exactly, truncated once.  A format wide enough to hold
	// it exactly (64! needs 233 fraction bits) would otherwise leave the result on a grid point,
	// which Ziv's test cannot decide and the second evaluation's truncation could miss by a unit.
	// (x below 2^9 is compared as an integer: Hfloat(301) itself truncates in a narrow format)
	if (!x.isneg() && trunc(x) == x && hfloat_kernel::top_bit(x) < 9 && static_cast<int>(double(x)) <= 300) {
		const int n = static_cast<int>(double(x));
		if (n <= 64) {
			using Big = blockbinary<512, std::uint32_t, BinaryNumberType::Signed>;
			Big f(1);
			for (int i = 2; i < n; ++i) f *= Big(i);
			return hfloat_kernel::chop<Hfloat>(false, 0, f);
		}
		using Big = blockbinary<2048, std::uint32_t, BinaryNumberType::Signed>;   // 299! < 2^2034
		Big f(1);
		for (int i = 2; i < n; ++i) f *= Big(i);
		return hfloat_kernel::chop<Hfloat>(false, 0, f);
	}
	// |x| <= 2^-(fbits + 8) a power of two: Gamma(x) = 1/x - gamma + O(x) lies within 2^-(fbits + 8)
	// of the grid point 1/x, below it in magnitude for x > 0 and above it for x < 0.  The value
	// 1/x (1 -+ 2^-(fbits + 8)) is on the same side, and truncates (and saturates) the same way.
	{
		const int top = hfloat_kernel::top_bit(x);
		if (top < -static_cast<int>(Hfloat::fbits) - 8 && hfloat_kernel::power_of_two(x)) {
			constexpr unsigned g = Hfloat::fbits + 8;
			using Big = blockbinary<(g + 2 + 31) / 32 * 32, std::uint32_t, BinaryNumberType::Signed>;
			Big V(1);
			V <<= static_cast<int>(g);
			if (x.isneg()) V += Big(1); else V -= Big(1);
			return hfloat_kernel::chop<Hfloat>(x.isneg(), -top - static_cast<int>(g), V);
		}
	}
	constexpr long long limit = hfloat_kernel::exp_limit<Hfloat>(278, 100);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		constexpr unsigned PG = P + 128;
		using GE = hfloat_kernel::trig_engine<PG, hfloat_kernel::gamma_nb<PG, Hfloat::fbits>()>;
		using Int = typename GE::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<GE>(x, s, q);
		const int top = hfloat_kernel::msb_of(N) + q;
		if (!s && top > static_cast<int>(PG) + 16) {
			// lgamma(x) > x (ln x - 1) > 2^(PG + 16): past any format's range
			errno = ERANGE;
			res = Hfloat(SpecificValue::maxpos);
			return true;
		}
		Int L, err;
		bool rneg = false;
		if (top < -static_cast<int>(PG) - 1) {
			L = hfloat_kernel::lgamma_tiny<GE>(N, q, err);                // Gamma(x) ~ 1/x
			rneg = s;
		}
		else if (!s) {
			L = hfloat_kernel::lgamma_pos<GE>(N, q, err);
		}
		else {
			// Gamma(x) = pi / (sin(pi x) Gamma(1 - x)): log|Gamma(x)| = ln(pi) - ln|sin(pi d)| - lgamma(1 - x),
			// d the exact distance of x to the nearest integer (x is not an integer, so q < 0)
			const Int one = GE::pow2(static_cast<unsigned>(-q));
			Int frac(N);
			{ Int t(N); t >>= -q; t <<= -q; frac -= t; }                // |x| mod 1, times 2^-q
			const Int D = (Int(2) * frac < one) ? frac : one - frac;
			const auto sv = hfloat_kernel::sin_pi<GE>(D, q);
			Int esin, elg;
			const Int lsin = hfloat_kernel::log_rel<GE>(sv, esin);          // ln|sin(pi d)| < 0
			unsigned long long epi{ 0 };
			const Int lpi = GE::log_of(GE::pi_at(PG), 1, epi);
			const Int lg = hfloat_kernel::lgamma_pos<GE>(one + N, q, elg);
			L = lpi - lsin - lg;
			err = Int(static_cast<long long>(epi)) + esin + elg;
			rneg = hfloat_kernel::floor_is_odd(N, q);
		}
		// exp(L) in an engine at P + 16 bits: L read at its Q bits
		using EP = hfloat_kernel::engine<P + 16, Hfloat::fbits>;
		using IntE = typename EP::Int;
		constexpr int drop = static_cast<int>(PG) - static_cast<int>(EP::Q);
		const bool lneg = L.isneg();
		Int aL = lneg ? -L : L;
		Int lim(limit);
		lim <<= static_cast<int>(PG);
		if (!(aL < lim)) {
			errno = ERANGE;
			res = lneg ? Hfloat(0) : Hfloat(rneg ? SpecificValue::maxneg : SpecificValue::maxpos);
			return true;
		}
		aL >>= drop;
		Int e2(err);
		e2 >>= drop;
		const IntE A = hfloat_kernel::recast<IntE>(aL);
		long long k{ 0 };
		unsigned long long eE{ 0 };
		const IntE E = EP::exp_reduced(A, lneg, static_cast<unsigned long long>(static_cast<long long>(e2)) + 2, k, eE);
		return hfloat_kernel::decide(res, rneg, static_cast<int>(k) - static_cast<int>(EP::P_bits), E, IntE(static_cast<long long>(eE)), last);
	});
}

// natural logarithm of the absolute value of the gamma function
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> lgamma(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	static_assert(hfloat_kernel::gamma_supported<Hfloat>(), "hfloat lgamma: formats past 140 hex digits are not supported yet (#2190)");
	if (hfloat_kernel::gamma_pole(x)) { errno = ERANGE; return Hfloat(SpecificValue::maxpos); }
	if (x.isone() || (hfloat_kernel::holds<Hfloat>(2) && x == Hfloat(2))) return Hfloat(0);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		constexpr unsigned PG = P + 128;
		using GE = hfloat_kernel::trig_engine<PG, hfloat_kernel::gamma_nb<PG, Hfloat::fbits>()>;
		using Int = typename GE::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<GE>(x, s, q);
		const int top = hfloat_kernel::msb_of(N) + q;
		if (!s && top > static_cast<int>(PG) + 16) {
			// x (ln x - 1), relatively: the rest, -ln(x) / 2 + ln(2 pi) / 2 + 1 / (12 x) - ..., is
			// below 0.35 top + 3 in magnitude, a few units of the product's last place
			bool ln{ false };
			unsigned long long el{ 0 };
			const Int lx = GE::log(N, q, ln, el);
			const hfloat_kernel::rel<Int> A = hfloat_kernel::rel_mul(hfloat_kernel::rel<Int>{ N, Int(0), q },
				hfloat_kernel::rel<Int>{ lx - GE::S(), Int(static_cast<long long>(el)), -static_cast<int>(PG) }, static_cast<int>(PG) + 16);
			Int R(static_cast<long long>(top) * 7 / 20 + 3);
			if (A.s >= 0) { R >>= A.s; R += Int(1); }
			else R <<= -A.s;
			return hfloat_kernel::decide(res, false, A.s, A.v, A.e + R, last);
		}
		Int L, err;
		if (top < -static_cast<int>(PG) - 1) {
			L = hfloat_kernel::lgamma_tiny<GE>(N, q, err);
		}
		else if (!s) {
			L = hfloat_kernel::lgamma_pos<GE>(N, q, err);
		}
		else {
			const Int one = GE::pow2(static_cast<unsigned>(-q));
			Int frac(N);
			{ Int t(N); t >>= -q; t <<= -q; frac -= t; }
			const Int D = (Int(2) * frac < one) ? frac : one - frac;
			const auto sv = hfloat_kernel::sin_pi<GE>(D, q);
			Int esin, elg;
			const Int lsin = hfloat_kernel::log_rel<GE>(sv, esin);
			unsigned long long epi{ 0 };
			const Int lpi = GE::log_of(GE::pi_at(PG), 1, epi);
			const Int lg = hfloat_kernel::lgamma_pos<GE>(one + N, q, elg);
			L = lpi - lsin - lg;
			err = Int(static_cast<long long>(epi)) + esin + elg;
		}
		const bool lneg = L.isneg();
		return hfloat_kernel::decide(res, lneg, -static_cast<int>(PG), lneg ? Int(-L) : L, err, last);
	});
}

}} // namespace sw::universal
