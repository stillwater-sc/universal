#pragma once
// pow.hpp: pow functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// pow is hex-native and truncated (#2175).  It used to be hfloat(std::pow(double(x), double(y))):
// hfp64's 56 and hfp128's 112 fraction bits were cut to 53, and the double result was rounded to
// nearest before it was truncated.
//
//   - Special values: pow(x, 0) = pow(1, y) = 1.  HFP has no NaN or infinity, so the cases IEEE
//     answers with them keep the values their conversion gave: a negative x with a non-integer y
//     returns zero with errno = EDOM, and the pole pow(0, y < 0) saturates to maxpos with ERANGE
//     (HFP has no negative zero).  An overflow saturates and an underflow is zero, both with
//     ERANGE.
//   - The exact results are produced exactly: a Ziv test could never decide a value on a hex-digit
//     boundary.  x^y is a dyadic rational, and so possibly representable, only when it is a power
//     of 2 (x = 2^t, t y an integer), an integer power N^n of x's significand, or a fractional
//     power y = A / 2^b of an x whose significand is a perfect 2^b-th power.  Each is formed in
//     integers and truncated once.  y = 1/2 is sqrt.
//   - Otherwise pow(x, y) = exp(y log|x|), in the fixed-point engine of exp and log
//     (math/hex_kernel.hpp) with es + 24 more fraction bits for log: y magnifies log's absolute
//     error, and the range check keeps |y log|x|| below 2.78 2^es.  log|x| within 1/16 of 1 is
//     the factor form D F of log1p, so y D is exact.  The result is truncated once, after the
//     engine's Ziv test or, when that leaves it undecided, from the second evaluation at
//     2 fbits + 96 bits (correct unless the exact power lies within about 2^-(2 fbits + 80) of a
//     hex-digit boundary).
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <universal/number/hfloat/math/hex_kernel.hpp>
#include <universal/number/hfloat/math/functions/exponent.hpp>
#include <universal/number/hfloat/math/functions/logarithm.hpp>
#include <universal/number/hfloat/math/functions/sqrt.hpp>

namespace sw { namespace universal {

namespace hfloat_kernel {

// the out-of-range result of pow: saturated or zero, with ERANGE
template<typename Hfloat>
inline Hfloat pow_out_of_range(bool overflow, bool negative) {
	errno = ERANGE;
	if (!overflow) return Hfloat(0);
	return Hfloat(negative ? SpecificValue::maxneg : SpecificValue::maxpos);
}

// The dyadic results of |x|^y, x = Nx 2^qx with its trailing zeros stripped, y = (-1)^ys Y 2^qy
// with Y odd: returns false when x^y is not a dyadic rational, so not on a hex-digit boundary
template<typename Hfloat, typename YInt>
inline bool pow_exact(const Hfloat& ax, bool ys, const YInt& Y, int qy, bool rneg, Hfloat& r) {
	constexpr unsigned fbits = Hfloat::fbits;
	constexpr unsigned cap = 2 * fbits + 64;                          // bits of a power we form
	using Eng = engine<0, fbits>;
	using Int = blockbinary<(cap + 96u + 31u) / 32u * 32u, std::uint32_t, BinaryNumberType::Signed>;
	bool s{ false };
	int q{ 0 };
	Int N = recast<Int>(significand_of<Eng>(ax, s, q));
	strip(N, q);
	const int ybits = msb_of(Y) + 1;
	// the range in powers of 2, with a margin: past it, a power of 2 is out of range
	constexpr long long span = 4LL * (static_cast<long long>(Hfloat::emax) - Hfloat::emin + 2) + fbits;
	if (N == Int(1)) {
		// x = 2^q, q != 0: x^y = 2^(q y), dyadic when q y is an integer.  |y| > 2^39 is past the
		// range, which the general path reports.
		if (ybits + qy > 40) return false;
		Int T = Int(q < 0 ? -static_cast<long long>(q) : static_cast<long long>(q)) * recast<Int>(Y);
		if (qy >= 0) T <<= qy;
		else {
			if (-qy >= static_cast<int>(Int::nbits) - 1) return false;       // T < 2^-qy, T != 0
			for (int i = 0; i < -qy; ++i) if (T.at(static_cast<unsigned>(i))) return false;   // not an integer
			T >>= -qy;
		}
		const bool tneg = (q < 0) != ys;
		if (msb_of(T) > 50 || static_cast<long long>(T) > span) { r = pow_out_of_range<Hfloat>(!tneg, rneg); return true; }
		// the range decided on 2^tp itself before tp is narrowed to int: span's margin let
		// minpos^2 = 2^-(2^31 + 8) through at es = 29, and the int wrapped to maxpos (#2192)
		const long long t = static_cast<long long>(T);
		const long long tp = tneg ? -t : t;
		if (tp >= 4LL * Hfloat::emax) { r = pow_out_of_range<Hfloat>(true, rneg); return true; }
		if (tp < 4LL * (Hfloat::emin - 1)) { r = pow_out_of_range<Hfloat>(false, rneg); return true; }
		r = chop<Hfloat>(rneg, static_cast<int>(tp), Int(1));
		return true;
	}
	if (ys) return false;                                                // 1 / N^n: N odd >= 3
	Int M(N);
	int t = q;
	if (qy < 0) {
		// y = Y / 2^b: x must be R^(2^b) 2^(t 2^b); 3^(2^b) < 2^fbits bounds b
		const int b = -qy;
		if (b > 16 || (t % (1 << b)) != 0) return false;
		for (int i = 0; i < b; ++i) {
			const Int root = isqrt(M);
			if (!(root * root == M)) return false;
			M = root;
		}
		t /= (1 << b);
	}
	// M^n 2^(t n), n = Y 2^max(qy, 0)
	if (ybits + (qy > 0 ? qy : 0) > 20) return false;
	const long long n = static_cast<long long>(Y) << (qy > 0 ? qy : 0);
	if (static_cast<long long>(msb_of(M) + 1) * n > static_cast<long long>(cap)) return false;
	// square and multiply: n sequential products took 18 ms for hfloat<500,7> pow(3, 2000) (#2204).
	// Every partial power divides M^n, so it fits the cap the check above bounds M^n by
	Int Pw(1);
	Int B(M);
	for (long long e = n; e > 0; e >>= 1) {
		if (e & 1) Pw *= B;
		if (e > 1) B *= B;
	}
	// the scale in long long, its range decided before it is narrowed to int: a wide exponent field
	// (hfloat<28,24>) reaches 2^31
	const long long scale = static_cast<long long>(t) * n;
	const long long tpow = scale + msb_of(Pw);                           // the power lies in [2^tpow, 2^(tpow+1))
	if (tpow >= 4LL * Hfloat::emax) { r = pow_out_of_range<Hfloat>(true, rneg); return true; }
	if (tpow < 4LL * (Hfloat::emin - 1)) { r = pow_out_of_range<Hfloat>(false, rneg); return true; }
	r = chop<Hfloat>(rneg, static_cast<int>(scale), Pw);
	return true;
}

// |x|^y for x != 0, |x| != 1, y = (-1)^ys Y 2^qy, Y odd, not dyadic: exp(y log|x|) with a Ziv test
template<typename Hfloat, typename YInt>
inline Hfloat pow_general(const Hfloat& ax, bool ys, const YInt& Y, int qy, bool rneg) {
	constexpr unsigned fbits = Hfloat::fbits;
	constexpr long long limit = exp_limit<Hfloat>(278, 100);
	return ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		constexpr unsigned PL = P + Hfloat::es + 24;
		using Eng = engine<PL, fbits + YInt::nbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = significand_of<Eng>(ax, s, q);
		// L = log|x| = (-1)^lneg Lv 2^ls, within eL (same units); the sign is exact
		Int Lv, eL, D;
		int ls{ 0 };
		bool lneg{ false };
		if (near_one<Eng>(N, q, D, lneg)) {
			unsigned long long ef{ 0 };
			const Int F = Eng::log1p_factor(D, q, lneg, ef);
			Lv = D * F;
			eL = D * Int(static_cast<long long>(ef));
			ls = q - static_cast<int>(PL);
		}
		else {
			unsigned long long err{ 0 };
			Lv = Eng::log(N, q, lneg, err);
			eL = Int(static_cast<long long>(err));
			ls = -static_cast<int>(PL);
		}
		const Int Yi = recast<Int>(Y);
		const bool aneg = (ys != lneg);                                   // the sign of y log|x|
		// |y log|x|| < 2^(top + 1), with Lv's error well below its value
		const long long top = static_cast<long long>(msb_of(Yi)) + msb_of(Lv) + 1 + qy + ls;
		if (top >= 62) { res = pow_out_of_range<Hfloat>(!aneg, rneg); return true; }
		if (top + 1 < -static_cast<long long>(fbits) - 8) {
			// |y log|x|| < 2^-(fbits + 8): the power lies within a unit of 1, above it for a positive
			// exponent (1) and below it for a negative one (the hfloat just below 1)
			res = one_or_range_error<Hfloat>(aneg);
			if (rneg) res = -res;
			return true;
		}
		const int sh = qy + ls + static_cast<int>(Eng::Q);
		bool inexact{ false }, einexact{ false };
		const Int A = Eng::shift(Yi * Lv, sh, inexact);                 // |y log|x|| 2^Q
		const Int EA = Eng::shift(Yi * eL, sh, einexact) + Int(2);
		if (!(A < Eng::shift(Int(limit), static_cast<int>(Eng::Q), inexact))) { res = pow_out_of_range<Hfloat>(!aneg, rneg); return true; }
		if (msb_of(EA) >= 56) {                                           // cannot happen with |y log| < limit
			if (!last) return false;
		}
		const unsigned long long eA = static_cast<unsigned long long>(static_cast<long long>(EA));
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = Eng::exp_reduced(A, aneg, eA, k, err);           // |x|^y = E 2^(k - PL)
		return decide(res, rneg, static_cast<int>(k) - static_cast<int>(PL), E, Int(static_cast<long long>(err)), last);
	});
}

// x^y for y = (-1)^ys Yf 2^qy, Yf != 0
template<typename Hfloat, unsigned YB>
inline Hfloat pow_core(const Hfloat& x, bool ys, const hfloat_detail::wide<YB>& Yf, int qy) {
	using YInt = blockbinary<(YB + 64u + 31u) / 32u * 32u, std::uint32_t, BinaryNumberType::Signed>;
	if (x.isone()) return Hfloat(1);   // x holds 1, so 1 is in range
	YInt Y(0);
	for (unsigned i = 0; i < YB; ++i) if (Yf.test(i)) Y.setbit(i, true);
	strip(Y, qy);
	const bool integer = (qy >= 0);
	const bool odd = (qy == 0);                                          // Y is odd after the strip
	if (x.iszero()) {                                                   // also a zero with its sign bit set
		if (!ys) return Hfloat(0);
		return pow_out_of_range<Hfloat>(true, false);                    // the pole
	}
	bool rneg = false;
	if (x.isneg()) {
		if (!integer) { errno = EDOM; return Hfloat(0); }
		rneg = odd;
	}
	const Hfloat ax = x.isneg() ? -x : x;
	if (ax.isone()) return rneg ? Hfloat(-1) : Hfloat(1);
	if (!ys && qy == -1 && Y == YInt(1)) return sqrt(ax);                // y = 1/2
	Hfloat r;
	if (pow_exact(ax, ys, Y, qy, rneg, r)) return r;
	return pow_general(ax, ys, Y, qy, rneg);
}

} // namespace hfloat_kernel

// power function: x raised to the power of y
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> pow(hfloat<ndigits, es, bt> x, hfloat<ndigits, es, bt> y) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (y.iszero()) return hfloat_kernel::one_or_range_error<Hfloat>();
	bool s{ false };
	int e{ 0 };
	typename Hfloat::frac_t f;
	y.decode_normalized(s, e, f);
	return hfloat_kernel::pow_core(x, s, f, 4 * e - static_cast<int>(Hfloat::fbits));
}

// power function: x raised to the integer power of y
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> pow(hfloat<ndigits, es, bt> x, int y) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (y == 0) return hfloat_kernel::one_or_range_error<Hfloat>();
	const unsigned long long m = (y < 0) ? static_cast<unsigned long long>(-static_cast<long long>(y)) : static_cast<unsigned long long>(y);
	return hfloat_kernel::pow_core(x, y < 0, hfloat_detail::wide<64>::from_u64(m), 0);
}

// power function: x raised to the double power of y, taken exactly
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> pow(hfloat<ndigits, es, bt> x, double y) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (y == 0.0 || x.isone()) return hfloat_kernel::one_or_range_error<Hfloat>();
	if (std::isnan(y)) { errno = EDOM; return Hfloat(0); }
	const Hfloat ax = x.isneg() ? -x : x;
	if (std::isinf(y)) {
		if (ax.isone()) return Hfloat(1);                                // pow(-1, +-inf) = 1
		const bool grows = (ax < Hfloat(1)) == (y < 0);                  // the IEEE result is +inf
		if (!grows) return Hfloat(0);
		errno = ERANGE;
		return Hfloat(SpecificValue::maxpos);
	}
	int ex{ 0 };
	const double m = std::frexp(y < 0 ? -y : y, &ex);                    // |y| = m 2^ex, m in [0.5, 1)
	const unsigned long long M = static_cast<unsigned long long>(std::ldexp(m, 53));
	return hfloat_kernel::pow_core(x, y < 0, hfloat_detail::wide<64>::from_u64(M), ex - 53);
}

}} // namespace sw::universal
