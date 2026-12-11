#pragma once
// trigonometry.hpp: trigonometric functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The trigonometric and inverse trigonometric functions are hex-native and truncated (#2176).  They
// used to be hfloat(std::f(double(x))): hfp64's 56 and hfp128's 112 fraction bits were cut to 53,
// the double result was rounded to nearest before it was truncated, and two hfp128 arguments near
// 2^100 that double maps to one value got the same sine.
//
// The kernels are in math/hex_trig_kernel.hpp: sin, cos and tan reduce |x| by pi/2 with a
// Payne-Hanek window on stored bits of 2/pi, so every argument of hfp32, hfp64 and hfp128 is
// reduced exactly, and the remainder keeps its relative precision near a multiple of pi/2.  sin
// and tan near 0 are r S(r^2), r exact for |x| <= 1/2.  atan moves its argument to the nearest
// i/16 (pi/2 - atan(1/x) past 1); asin and acos are atan of x / sqrt(1 - x^2) and its inverse,
// with 1 - x^2 formed exactly, so acos near 1 keeps its relative accuracy.  Each result is
// truncated once, after the engine's Ziv test, or from its wider second evaluation.
//
// Arguments so small that the result lies within a unit are answered from the sign of the
// difference: sin, atan lie below x and truncate to the hfloat next to x toward zero; tan, asin lie
// above it and truncate to x; cos lies just below 1.
//
// HFP has no NaN, infinity or signed zero.  asin and acos of |x| > 1 return zero with errno = EDOM;
// atan2 treats a zero as +0, as the conversion to double did: atan2(0, x < 0) = pi, atan2(0, x >= 0)
// = 0, atan2(y != 0, 0) = +-pi/2.  A sin, cos or tan argument whose second, wider evaluation would
// need bits of 2/pi past the stored ones (only a format with a wide exponent field reaches one)
// returns zero with EDOM: a table limit, the same for both evaluations.
#include <cerrno>
#include <universal/number/hfloat/math/hex_kernel.hpp>
#include <universal/number/hfloat/math/hex_trig_kernel.hpp>
#include <universal/number/hfloat/math/functions/hyperbolic.hpp>   // toward_zero

namespace sw { namespace universal {

namespace hfloat_kernel {

// the reduced argument of sin, cos and tan for |x| = N 2^q: |x| < 1/2 is taken exactly, quadrant 0
template<typename TE>
inline bool trig_reduce(const typename TE::Int& N, int q, unsigned& quadrant, bool& rneg, rel<typename TE::Int>& r) {
	using Int = typename TE::Int;
	if (msb_of(N) + q <= -2) {
		quadrant = 0;
		rneg = false;
		r = rel<Int>{ N, Int(0), q };
		return true;
	}
	return reduce_pi_half<TE>(N, q, quadrant, rneg, r);
}

// sqrt(1 - x^2) for |x| = N 2^q < 1, relatively: 1 - x^2 = (2^-2q - N^2) 2^2q is exact, and its
// integer root has P + 8 bits
template<typename TE>
inline rel<typename TE::Int> cosine_of_asin(const typename TE::Int& N, int q) {
	using Int = typename TE::Int;
	const Int D = TE::pow2(static_cast<unsigned>(-2 * q)) - N * N;
	int sh = 2 * (static_cast<int>(TE::P_bits) + 8) - (msb_of(D) + 1);
	if (sh < 0) sh = 0;
	if (sh & 1) ++sh;
	Int Ds(D);
	Ds <<= sh;
	return rel<Int>{ isqrt(Ds), Int(1), (2 * q - sh) / 2 };
}

} // namespace hfloat_kernel

// sine of an angle of x radians
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> sin(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return Hfloat(0);
	if (hfloat_kernel::top_bit(x) < -fbits / 2 - 4) return hfloat_kernel::toward_zero(x);   // x^3 / 6 below a unit
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, Hfloat::fbits>;
		using Int = typename TE::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<TE>(x, s, q);
		unsigned k{ 0 };
		bool rneg{ false };
		hfloat_kernel::rel<Int> r;
		if (!hfloat_kernel::trig_reduce<TE>(N, q, k, rneg, r)) { errno = EDOM; res = Hfloat(0); return true; }
		if ((k & 1u) == 0) {                                               // +-sin r
			const auto v = hfloat_kernel::sin_of<TE>(r);
			return hfloat_kernel::decide(res, s != (rneg != (k == 2)), v.s, v.v, v.e, last);
		}
		Int err;                                                           // +-cos r
		const Int C = hfloat_kernel::cos_of<TE>(r, err);
		return hfloat_kernel::decide(res, s != (k == 3), -static_cast<int>(P), C, err, last);
	});
}

// cosine of an angle of x radians
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> cos(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return hfloat_kernel::one_or_range_error<Hfloat>();
	if (hfloat_kernel::top_bit(x) < -fbits / 2 - 1) return hfloat_kernel::one_or_range_error<Hfloat>(true);   // x^2 / 2 below a unit
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, Hfloat::fbits>;
		using Int = typename TE::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<TE>(x, s, q);
		unsigned k{ 0 };
		bool rneg{ false };
		hfloat_kernel::rel<Int> r;
		if (!hfloat_kernel::trig_reduce<TE>(N, q, k, rneg, r)) { errno = EDOM; res = Hfloat(0); return true; }
		if ((k & 1u) == 0) {                                               // +-cos r
			Int err;
			const Int C = hfloat_kernel::cos_of<TE>(r, err);
			return hfloat_kernel::decide(res, k == 2, -static_cast<int>(P), C, err, last);
		}
		const auto v = hfloat_kernel::sin_of<TE>(r);                       // -sin r (k = 1), sin r (k = 3)
		return hfloat_kernel::decide(res, (k == 1) != rneg, v.s, v.v, v.e, last);
	});
}

// tangent of an angle of x radians
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> tan(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return Hfloat(0);
	if (hfloat_kernel::top_bit(x) < -fbits / 2 - 2) return hfloat_kernel::tiny_result(x);   // x^3 / 3 below a unit, above x
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, Hfloat::fbits>;
		using Int = typename TE::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<TE>(x, s, q);
		unsigned k{ 0 };
		bool rneg{ false };
		hfloat_kernel::rel<Int> r;
		if (!hfloat_kernel::trig_reduce<TE>(N, q, k, rneg, r)) { errno = EDOM; res = Hfloat(0); return true; }
		const auto sv = hfloat_kernel::sin_of<TE>(r);
		Int eC;
		const Int C = hfloat_kernel::cos_of<TE>(r, eC);
		const hfloat_kernel::rel<Int> cv{ C, eC, -static_cast<int>(P) };
		if ((k & 1u) == 0) {                                               // tan r
			const auto t = hfloat_kernel::rel_div<Int, P>(sv, cv);
			return hfloat_kernel::decide(res, s != rneg, t.s, t.v, t.e, last);
		}
		const auto t = hfloat_kernel::rel_div<Int, P>(cv, sv);              // -cot r
		return hfloat_kernel::decide(res, s != !rneg, t.s, t.v, t.e, last);
	});
}

// arc sine of x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> asin(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return Hfloat(0);
	const Hfloat ax = x.isneg() ? -x : x;
	if (Hfloat::emax >= 1 && Hfloat(1) < ax) { errno = EDOM; return Hfloat(0); }
	if (hfloat_kernel::top_bit(x) < -fbits / 2 - 2) return hfloat_kernel::tiny_result(x);   // x^3 / 6 below a unit, above x
	const bool unit = ax.isone();
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, Hfloat::fbits>;
		using Int = typename TE::Int;
		if (unit) return hfloat_kernel::decide(res, x.isneg(), -static_cast<int>(P), TE::pi_half_P(), Int(2), last);
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<TE>(x, s, q);
		const auto c = hfloat_kernel::cosine_of_asin<TE>(N, q);
		const auto t = hfloat_kernel::rel_div<Int, P>(hfloat_kernel::rel<Int>{ N, Int(0), q }, c);   // x / sqrt(1 - x^2)
		const auto a = hfloat_kernel::atan_any<TE>(t);
		return hfloat_kernel::decide(res, s, a.s, a.v, a.e, last);
	});
}

// arc cosine of x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> acos(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	const Hfloat ax = x.isneg() ? -x : x;
	if (Hfloat::emax >= 1 && Hfloat(1) < ax) { errno = EDOM; return Hfloat(0); }
	if (x.isone()) return Hfloat(0);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, Hfloat::fbits>;
		using Int = typename TE::Int;
		const int ip = static_cast<int>(P);
		if (x.iszero()) return hfloat_kernel::decide(res, false, -ip, TE::pi_half_P(), Int(2), last);
		if (ax.isone()) return hfloat_kernel::decide(res, false, -ip, TE::pi_P(), Int(2), last);   // acos(-1) = pi
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<TE>(x, s, q);
		if (hfloat_kernel::msb_of(N) + q < -(ip / 2 + 8)) {
			// |x| < 2^-(P/2 + 8): acos x = pi/2 - x - x^3/6 - ..., and x^3/6 is far below 2^-P, while
			// 2^-2q would not fit the engine integer in cosine_of_asin.  X = floor(|x| 2^P) is within a
			// unit, pi_half_P within two
			Int X(N);
			const int sh = q + ip;
			if (sh >= 0) X <<= sh; else X >>= -sh;
			return hfloat_kernel::decide(res, false, -ip, s ? TE::pi_half_P() + X : TE::pi_half_P() - X, Int(4), last);
		}
		const auto c = hfloat_kernel::cosine_of_asin<TE>(N, q);
		const auto t = hfloat_kernel::rel_div<Int, P>(c, hfloat_kernel::rel<Int>{ N, Int(0), q });   // sqrt(1 - x^2) / |x|
		const auto a = hfloat_kernel::atan_any<TE>(t);
		if (!s) return hfloat_kernel::decide(res, false, a.s, a.v, a.e, last);
		Int err;                                                           // pi - acos(|x|)
		const Int A = hfloat_kernel::rel_fixed<TE>(a, err);
		return hfloat_kernel::decide(res, false, -ip, TE::pi_P() - A, err + Int(1), last);
	});
}

// arc tangent of x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> atan(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return Hfloat(0);
	if (hfloat_kernel::top_bit(x) < -fbits / 2 - 4) return hfloat_kernel::toward_zero(x);   // x^3 / 3 below a unit
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, Hfloat::fbits>;
		using Int = typename TE::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<TE>(x, s, q);
		const auto a = hfloat_kernel::atan_any<TE>(hfloat_kernel::rel<Int>{ N, Int(0), q });
		return hfloat_kernel::decide(res, s, a.s, a.v, a.e, last);
	});
}

// arc tangent of y/x, in the quadrant of (x, y)
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> atan2(hfloat<ndigits, es, bt> y, hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr long long fbits = static_cast<long long>(Hfloat::fbits);
	if (y.iszero() && (x.iszero() || !x.isneg())) return Hfloat(0);
	// |y / x| < 2^-(fbits + 7), x > 0: atan t = t (1 - t^2/3 + ...), and t^2/3 lies below the gap
	// between an inexact t and the hfloat below it, so the angle truncates as t does; an exact t
	// truncates to the hfloat next to it toward zero.  t = |y| / |x| is truncated by the division,
	// and exact when it times |x| gives |y| back.
	const long long gap = (y.iszero() || x.iszero()) ? 0 : static_cast<long long>(hfloat_kernel::top_bit(y)) - hfloat_kernel::top_bit(x);
	if (!x.isneg() && gap < -(fbits + 8)) {
		// t < 2^(gap + 1) below the smallest normal 2^(4 emin - 4): zero, decided from the scales
		// before a division whose exponent difference may not fit an int
		if (gap + 1 <= 4LL * (Hfloat::emin - 1)) { errno = ERANGE; return Hfloat(0); }
		const Hfloat ay = y.isneg() ? -y : y;
		const Hfloat t = ay / x;
		Hfloat r;
		if (t.iszero()) { errno = ERANGE; r = t; }
		else r = (t * x == ay) ? hfloat_kernel::toward_zero(t) : t;
		return y.isneg() ? -r : r;
	}
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using TE = hfloat_kernel::trig_engine<P, Hfloat::fbits>;
		using Int = typename TE::Int;
		const int ip = static_cast<int>(P);
		if (y.iszero()) return hfloat_kernel::decide(res, false, -ip, TE::pi_P(), Int(2), last);             // x < 0
		if (x.iszero()) return hfloat_kernel::decide(res, y.isneg(), -ip, TE::pi_half_P(), Int(2), last);
		// a ratio past 2^(2 fbits + 100) either way: the angle is pi (x < 0, tiny) or +-pi/2 (huge)
		// within a unit of 2^-P, and the scales of y and x need not differ by less than an int holds
		if (gap < -(2 * fbits + 100)) return hfloat_kernel::decide(res, y.isneg(), -ip, TE::pi_P(), Int(3), last);
		if (gap > 2 * fbits + 100) return hfloat_kernel::decide(res, y.isneg(), -ip, TE::pi_half_P(), Int(3), last);
		bool sy{ false }, sx{ false };
		int qy{ 0 }, qx{ 0 };
		const Int Ny = hfloat_kernel::significand_of<TE>(y, sy, qy);
		const Int Nx = hfloat_kernel::significand_of<TE>(x, sx, qx);
		const auto t = hfloat_kernel::rel_div<Int, P>(hfloat_kernel::rel<Int>{ Ny, Int(0), qy }, hfloat_kernel::rel<Int>{ Nx, Int(0), qx });
		const auto a = hfloat_kernel::atan_any<TE>(t);                     // atan(|y / x|)
		if (!sx) return hfloat_kernel::decide(res, sy, a.s, a.v, a.e, last);
		Int err;                                                           // pi - atan(|y / x|)
		const Int A = hfloat_kernel::rel_fixed<TE>(a, err);
		return hfloat_kernel::decide(res, sy, -ip, TE::pi_P() - A, err + Int(1), last);
	});
}

}} // namespace sw::universal
