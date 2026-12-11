#pragma once
// hyperbolic.hpp: hyperbolic functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The hyperbolic functions are hex-native and truncated (#2175).  They used to be
// hfloat(std::f(double(x))): hfp64's 56 and hfp128's 112 fraction bits were cut to 53, and the
// double result was rounded to nearest before it was truncated.
//
// They run in the fixed-point engine of exp and log (math/hex_kernel.hpp) and are truncated once:
// after a Ziv test at fbits + 40 bits, or, for the rare result that test leaves undecided, as the
// second evaluation at 2 fbits + 96 bits stands (correct unless the exact result lies within about
// 2^-(2 fbits + 80) of a hex-digit boundary).  Near 0 each one is x times a series with x exact, so the
// relative accuracy holds for any small x:
//   sinh(x)  = x H(x^2),   H = sum x^2n / (2n + 1)!
//   tanh(x)  = x G / (1 + |x| G),  G = expm1(2|x|) / (2|x|), the expm1 factor
//   asinh(x) = x sum (-1)^n (2n - 1)!! / (2n)!! x^2n / (2n + 1)
//   atanh(x) = x sum x^2n / (2n + 1)
//   acosh(1 + d) = sqrt(2d) sum (-1)^n (2n - 1)!! / ((2n)!! 2^n) d^n / (2n + 1), sqrt(2d) an
//                  integer square root of the exact d
// Away from 0: sinh and cosh from exp on the binary exponent, tanh = 1 - 2 / (e^(2|x|) + 1),
// asinh and acosh = log(|x| + sqrt(x^2 +- 1)) with an exact integer square root (log(2|x|) past
// 2^(P/2)), and atanh = (log(1 + |x|) - log(1 - |x|)) / 2 of the exact 1 +- |x|.
//
// Arguments so small that the result lies within a unit of x (or of 1 for cosh) are answered
// from the sign of the difference: sinh and atanh lie above x and truncate to x, tanh and asinh
// lie below it and truncate to the hfloat next to x toward zero.
//
// HFP has no NaN or infinity: acosh(x < 1) and atanh(|x| > 1) return zero with errno = EDOM,
// atanh(+-1) saturates to maxpos or maxneg with ERANGE, and an overflowing sinh or cosh saturates
// with ERANGE, the values the conversion of the double results gave before.
#include <cerrno>
#include <cstdint>
#include <universal/number/hfloat/math/hex_kernel.hpp>
#include <universal/number/hfloat/math/functions/exponent.hpp>

namespace sw { namespace universal {

namespace hfloat_kernel {

// the hfloat next to x toward zero, for an argument whose result lies just inside it; zero, with
// ERANGE, from the smallest normal
template<typename Hfloat>
inline Hfloat toward_zero(const Hfloat& x) {
	const Hfloat r = step(x, false);
	if (r.iszero()) errno = ERANGE;
	return r;
}

// e^|x| = E 2^(k - P) and the difference or sum E 2^k -+ e^-|x| 2^P, in units of 2^(k - P), for
// sinh (minus) and cosh (plus); err bounds the result
template<typename Eng>
inline typename Eng::Int exp_pair(const typename Eng::Int& N, int q, bool minus, long long& k, unsigned long long& err) {
	using Int = typename Eng::Int;
	constexpr unsigned P = Eng::P_bits;
	bool inexact{ false };
	const Int A = Eng::shift(N, q + static_cast<int>(Eng::Q), inexact);
	unsigned long long eE{ 0 };
	const Int E = Eng::exp_reduced(A, false, inexact ? 1 : 0, k, eE);     // k >= 0
	// e^-|x| 2^(P + k) = 2^(2P) / E, shifted down by 2k: E in [0.7, 1.42] 2^P, so its error is at
	// most eE / 0.49 + 1 < 2.05 eE + 1 before the shift, and the shift adds a unit
	Int R(0);
	if (2 * k < static_cast<long long>(Eng::nbits) - 2) {
		R = Eng::pow2(2 * P) / E;
		R >>= static_cast<int>(2 * k);
	}
	err = 4 * eE + 3;
	return minus ? E - R : E + R;
}

} // namespace hfloat_kernel

// hyperbolic sine of an angle of x radians
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> sinh(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return x;
	const int top = hfloat_kernel::top_bit(x);
	if (top < -fbits / 2 - 2) return hfloat_kernel::tiny_result(x);    // x^3 / 6 is below a unit of x
	constexpr long long limit = hfloat_kernel::exp_limit<Hfloat>(278, 100);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		if (top <= -5) {                                                // |x| < 1/16: x H(x^2)
			bool inexact{ false };
			const Int X = Eng::shift(N, q + ip, inexact);
			const Int X2 = Eng::mul(X, X);
			Int H(Eng::S()), t(Eng::S());
			unsigned long long nterms = 0;
			for (long long n = 1; ; ++n) {
				t = Eng::mul(t, X2) / Int((2 * n) * (2 * n + 1));
				if (t.iszero()) break;
				H += t;
				++nterms;
			}
			return hfloat_kernel::decide(res, s, q - ip, N * H, N * Int(static_cast<long long>(3 * nterms + 3)), last);
		}
		if (hfloat_kernel::past_limit<Eng>(N, q, limit)) {
			errno = ERANGE;
			res = Hfloat(s ? SpecificValue::maxneg : SpecificValue::maxpos);
			return true;
		}
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int V = hfloat_kernel::exp_pair<Eng>(N, q, true, k, err);   // 2 sinh|x| 2^(P - k)
		return hfloat_kernel::decide(res, s, static_cast<int>(k) - ip - 1, V, Int(static_cast<long long>(err)), last);
	});
}

// hyperbolic cosine of an angle of x radians
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> cosh(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return hfloat_kernel::one_or_range_error<Hfloat>();
	if (hfloat_kernel::top_bit(x) < -fbits / 2 - 1) return hfloat_kernel::one_or_range_error<Hfloat>();   // x^2 / 2 is below a unit of 1
	constexpr long long limit = hfloat_kernel::exp_limit<Hfloat>(278, 100);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		if (hfloat_kernel::past_limit<Eng>(N, q, limit)) {
			errno = ERANGE;
			res = Hfloat(SpecificValue::maxpos);
			return true;
		}
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int V = hfloat_kernel::exp_pair<Eng>(N, q, false, k, err);  // 2 cosh(x) 2^(P - k)
		return hfloat_kernel::decide(res, false, static_cast<int>(k) - static_cast<int>(P) - 1, V, Int(static_cast<long long>(err)), last);
	});
}

// hyperbolic tangent of an angle of x radians
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> tanh(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return x;
	const int top = hfloat_kernel::top_bit(x);
	if (top < -fbits / 2 - 4) return hfloat_kernel::toward_zero(x);    // x^3 / 3 is below a unit
	const Hfloat ax = x.isneg() ? -x : x;
	// the cutoff, when the format can hold it: a narrow exponent (hfloat<14,2> ends below 16) would
	// saturate it to maxpos
	constexpr int cut = (fbits + 8) * 7 / 20 + 1;
	constexpr bool cut_fits = [] {
		long long v = 1;
		for (int e = 0; e < Hfloat::emax && v <= cut; ++e) v *= 16;
		return v > cut;
	}();
	if (cut_fits && !(ax < Hfloat(cut))) {
		// |x| >= 0.35 (fbits + 8) > (fbits + 8) ln(2) / 2: 1 - tanh|x| = 2 / (e^(2|x|) + 1) <
		// 2^-(fbits + 7), below a unit of the hfloat just below 1, which is the result
		const Hfloat r = hfloat_kernel::step(Hfloat(1), false);
		return x.isneg() ? -r : r;
	}
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		if (top <= -6) {                                                // |x| < 1/32: x G / (1 + |x| G)
			unsigned long long eg{ 0 };
			const Int G = Eng::expm1_factor(N, q + 1, false, eg);        // expm1(2|x|) = 2|x| G
			bool inexact{ false };
			const Int X = Eng::shift(N, q + ip, inexact);
			const Int F = Eng::div(G, Eng::S() + Eng::mul(X, G));
			return hfloat_kernel::decide(res, s, q - ip, N * F, N * Int(static_cast<long long>(2 * eg + 6)), last);
		}
		// e^(2|x|) = E 2^(k - P), k >= 0; 2 / (e^(2|x|) + 1) = 2^(2P + 1) / (E 2^k + 2^P), within
		// 2^(2P + 1) eE 2^k / (0.7 2^(P + k))^2 + 1 < 4.1 eE + 1 units
		bool inexact{ false };
		const Int A = Eng::shift(N, q + 1 + static_cast<int>(Eng::Q), inexact);
		long long k{ 0 };
		unsigned long long eE{ 0 };
		const Int E = Eng::exp_reduced(A, false, inexact ? 1 : 0, k, eE);
		Int D(E);
		D <<= static_cast<int>(k);
		D += Eng::S();
		const Int T = Eng::pow2(2 * P + 1) / D;
		return hfloat_kernel::decide(res, s, -ip, Eng::S() - T, Int(static_cast<long long>(5 * eE + 2)), last);
	});
}

// inverse hyperbolic sine
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> asinh(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return x;
	const int top = hfloat_kernel::top_bit(x);
	if (top < -fbits / 2 - 4) return hfloat_kernel::toward_zero(x);    // x^3 / 6 is below a unit
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		bool inexact{ false };
		if (top <= -5) {                                                // |x| < 1/16: the series, x exact
			const Int X = Eng::shift(N, q + ip, inexact);
			const Int X2 = Eng::mul(X, X);
			Int A(Eng::S()), t(Eng::S());
			unsigned long long nterms = 0;
			for (long long n = 1; ; ++n) {
				t = (Eng::mul(t, X2) * Int(2 * n - 1)) / Int(2 * n);     // (2n - 1)!! / (2n)!! x^2n
				const Int term = t / Int(2 * n + 1);
				if (term.iszero()) break;
				if (n & 1) A -= term; else A += term;
				++nterms;
			}
			return hfloat_kernel::decide(res, s, q - ip, N * A, N * Int(static_cast<long long>(4 * nterms + 4)), last);
		}
		unsigned long long err{ 0 };
		if (top >= ip / 2) {                                            // 1 / (4 x^2) is below 2^-P
			bool neg{ false };
			const Int L = Eng::log(N, q + 1, neg, err);                  // log(2|x|)
			return hfloat_kernel::decide(res, s, -ip, L, Int(static_cast<long long>(err + 1)), last);
		}
		// |x| + sqrt(x^2 + 1) at P bits: |x| 2^P is exact (|x| >= 1/16), the root an integer root
		using WInt = blockbinary<(4u * P + 192u + 31u) / 32u * 32u, std::uint32_t, BinaryNumberType::Signed>;
		const Int X = Eng::shift(N, q + ip, inexact);
		const WInt WX = hfloat_kernel::recast<WInt>(X);
		WInt one(1);
		one <<= static_cast<int>(2 * P);
		const Int R = hfloat_kernel::recast<Int>(hfloat_kernel::isqrt(WX * WX + one));
		const Int L = Eng::log_of(X + R, 1, err);
		return hfloat_kernel::decide(res, s, -ip, L, Int(static_cast<long long>(err)), last);
	});
}

// inverse hyperbolic cosine
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> acosh(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	// a format whose range ends below 1 (emax < 1) holds no argument of acosh, and its Hfloat(1) would
	// saturate to maxpos < 1
	if (Hfloat::emax < 1 || x < Hfloat(1)) { errno = EDOM; return Hfloat(0); }
	if (x.isone()) return Hfloat(0);
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		const int top = Eng::msb(N) + q;
		bool inexact{ false };
		if (top == 0 && q < 0) {
			const Int D = N - Eng::pow2(static_cast<unsigned>(-q));      // d = x - 1 = D 2^q, exact
			if (Int(16) * D < Eng::pow2(static_cast<unsigned>(-q))) {   // d < 1/16
				// sqrt(2d) = sqrt(D 2^(q + 1)) = R 2^((q + 1 - sh) / 2), R = isqrt(D 2^sh) with P + 3
				// bits: within a unit of R
				const int dbits = Eng::msb(D) + 1;
				int sh = 2 * (ip + 3) - dbits;
				if (sh < 0) sh = 0;
				if (((q + 1 - sh) & 1) != 0) ++sh;
				Int Dsh(D);
				Dsh <<= sh;
				const Int R = hfloat_kernel::isqrt(Dsh);
				// the series in d, d at P bits
				const Int Dv = Eng::shift(D, q + ip, inexact);
				Int C(Eng::S()), t(Eng::S());
				unsigned long long nterms = 0;
				for (long long n = 1; ; ++n) {
					t = (Eng::mul(t, Dv) * Int(2 * n - 1)) / Int(4 * n);   // (2n - 1)!! / ((2n)!! 2^n) d^n
					const Int term = t / Int(2 * n + 1);
					if (term.iszero()) break;
					if (n & 1) C -= term; else C += term;
					++nterms;
				}
				const Int eC(static_cast<long long>(4 * nterms + 4));
				return hfloat_kernel::decide(res, false, (q + 1 - sh) / 2 - ip, R * C, R * eC + C + eC, last);
			}
		}
		unsigned long long err{ 0 };
		if (top >= ip / 2) {                                            // 1 / (4 x^2) is below 2^-P
			bool neg{ false };
			const Int L = Eng::log(N, q + 1, neg, err);                  // log(2x)
			return hfloat_kernel::decide(res, false, -ip, L, Int(static_cast<long long>(err + 1)), last);
		}
		// x + sqrt(x^2 - 1) at P bits, x >= 1 + 1/16
		using WInt = blockbinary<(4u * P + 192u + 31u) / 32u * 32u, std::uint32_t, BinaryNumberType::Signed>;
		const Int X = Eng::shift(N, q + ip, inexact);
		const WInt WX = hfloat_kernel::recast<WInt>(X);
		WInt one(1);
		one <<= static_cast<int>(2 * P);
		const Int R = hfloat_kernel::recast<Int>(hfloat_kernel::isqrt(WX * WX - one));
		const Int L = Eng::log_of(X + R, 1, err);
		return hfloat_kernel::decide(res, false, -ip, L, Int(static_cast<long long>(err)), last);
	});
}

// inverse hyperbolic tangent
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> atanh(hfloat<ndigits, es, bt> x) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr int fbits = static_cast<int>(Hfloat::fbits);
	if (x.iszero()) return x;
	const Hfloat ax = x.isneg() ? -x : x;
	if (Hfloat(1) < ax) { errno = EDOM; return Hfloat(0); }
	if (ax.isone()) {
		errno = ERANGE;
		return Hfloat(x.isneg() ? SpecificValue::maxneg : SpecificValue::maxpos);
	}
	const int top = hfloat_kernel::top_bit(x);
	if (top < -fbits / 2 - 2) return hfloat_kernel::tiny_result(x);    // x^3 / 3 is below a unit of x
	return hfloat_kernel::ziv<Hfloat>([&]<unsigned P>(Hfloat& res, bool last) -> bool {
		using Eng = hfloat_kernel::engine<P, Hfloat::fbits>;
		using Int = typename Eng::Int;
		const int ip = static_cast<int>(P);
		bool s{ false };
		int q{ 0 };
		const Int N = hfloat_kernel::significand_of<Eng>(x, s, q);
		if (top <= -5) {                                                // |x| < 1/16: x sum x^2n / (2n + 1)
			bool inexact{ false };
			const Int X = Eng::shift(N, q + ip, inexact);
			const Int X2 = Eng::mul(X, X);
			Int A(Eng::S()), t(Eng::S());
			unsigned long long nterms = 0;
			for (long long n = 1; ; ++n) {
				t = Eng::mul(t, X2);
				const Int term = t / Int(2 * n + 1);
				if (term.iszero()) break;
				A += term;
				++nterms;
			}
			return hfloat_kernel::decide(res, s, q - ip, N * A, N * Int(static_cast<long long>(3 * nterms + 3)), last);
		}
		// (log(1 + |x|) - log(1 - |x|)) / 2, both arguments exact (|x| < 1, so q < 0), and neither
		// within 1/16 of 1
		const Int one = Eng::pow2(static_cast<unsigned>(-q));
		bool na{ false }, nb{ false };
		unsigned long long ea{ 0 }, eb{ 0 };
		const Int La = Eng::log(one + N, q, na, ea);
		const Int Lb = Eng::log(one - N, q, nb, eb);                     // log(1 - |x|) < 0: its magnitude
		return hfloat_kernel::decide(res, s, -ip - 1, La + Lb, Int(static_cast<long long>(ea + eb)), last);
	});
}

}} // namespace sw::universal
