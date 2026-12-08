#pragma once
// hex_erf_gamma_kernel.hpp: hexadecimal-native error and gamma function kernels for hfloat (#2176)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The fixed-point engine of exp and log (hex_kernel.hpp) with the relative values and pi of the
// trigonometric kernels (hex_trig_kernel.hpp):
//
//   erf(x)  = (2 x / sqrt(pi)) e^(-x^2) sum (2 x^2)^n / (2n + 1)!!: every term is positive, so the
//             sum keeps its relative precision however large x^2 is, and x stays exact.
//   erfc(x) for x^2 < 0.7 (P + 8): 1 - erf(x) at 2P + 32 bits, which leaves P + 24 after the
//             cancellation of at most 1.44 x^2 bits; past it, the asymptotic series
//             e^(-x^2) / (x sqrt(pi)) sum (-1)^n (2n - 1)!! / (2 x^2)^n, summed to its smallest
//             term, which bounds the error below 2^-(P + 8) relative.
//   lgamma  Stirling's series with the 30 coefficients B_2k / (2k (2k - 1)) as exact fractions,
//             after the argument is shifted up to Z0 = 2^ceil((P + 119) / 61), P the precision the
//             series is summed at, where 30 terms leave less than 2^-(P + 8).  P carries 128 guard
//             bits over the caller's, since the coefficients reach 2^110 and multiply the
//             truncation of each power of 1/z.  The shift's product z (z + 1) ... (z + m - 1) is
//             kept relatively.
//   x < 0   the reflection Gamma(x) = pi / (sin(pi x) Gamma(1 - x)), sin(pi x) from the exact
//             distance d of x to the nearest integer, sin(pi d) relative for any small d.
#include <cerrno>
#include <cstdint>
#include <array>
#include <universal/number/hfloat/math/hex_kernel.hpp>
#include <universal/number/hfloat/math/hex_trig_kernel.hpp>

namespace sw { namespace universal { namespace hfloat_kernel {

	// a b, relatively, cut to `keep` bits: both factors are cut first, so the product holds 2 keep
	// bits whatever their widths (erf's positive sum reaches 2^(1.44 x^2) times 2^P)
	template<typename Int>
	inline rel<Int> rel_mul(const rel<Int>& a0, const rel<Int>& b0, int keep) {
		const rel<Int> a = rel_trim(a0, keep);
		const rel<Int> b = rel_trim(b0, keep);
		return rel_trim(rel<Int>{ a.v * b.v, a.v * b.e + b.v * a.e + a.e * b.e, a.s + b.s }, keep);
	}

	// The series' error bounds need only some fbits + 30 bits, not the engine's 2P-bit products:
	// they are kept in a narrower integer, moved in and out limb by limb (values >= 0 that fit).
	template<typename TE>
	using error_int = blockbinary<(TE::nb + 160 + 31) / 32 * 32, std::uint32_t, BinaryNumberType::Signed>;

	// floor(v 2^-s) for v >= 0, in the narrower type
	template<typename To, typename From>
	inline To narrow_shr(const From& v, int s) {
		From t(v);
		t >>= s;
		To r(0);
		for (unsigned b = 0; b < To::nrBlocks && b < From::nrBlocks; ++b) r.setblock(b, t.block(b));
		return r;
	}

	// v >= 0 in the wider type
	template<typename To, typename From>
	inline To widen(const From& v) {
		To r(0);
		for (unsigned b = 0; b < From::nrBlocks && b < To::nrBlocks; ++b) r.setblock(b, v.block(b));
		return r;
	}

	// sqrt(pi) and 2 / sqrt(pi) at P fraction bits, within 2 units
	template<typename TE>
	inline const typename TE::Int& two_over_sqrt_pi() {
		using Int = typename TE::Int;
		static const Int c = [] {
			const Int root = isqrt(TE::pi_at(2 * TE::P_bits));               // sqrt(pi) 2^P, within 1
			return TE::div(TE::S() + TE::S(), root);
		}();
		return c;
	}

	// e^(-a) for a = x^2 >= 0 known exactly as A 2^-Q (Q = P + 32): a relative value
	template<typename TE>
	inline rel<typename TE::Int> exp_minus(const typename TE::Int& A, unsigned long long eA) {
		using Int = typename TE::Int;
		long long k{ 0 };
		unsigned long long err{ 0 };
		const Int E = TE::exp_reduced(A, true, eA, k, err);
		return rel<Int>{ E, Int(static_cast<long long>(err)), static_cast<int>(k) - static_cast<int>(TE::P_bits) };
	}

	// erf(|x|) for |x| = N 2^q by the positive series, as a relative value at the engine's precision.
	// The terms grow to 2^(1.44 x^2) before they shrink, and each step multiplies one by 2 x^2 at P
	// bits: the engine's integer must hold 2P + 1.44 x^2 + 16 bits (trig_engine<P, P + fbits>)
	template<typename TE>
	inline rel<typename TE::Int> erf_series(const typename TE::Int& N, int q) {
		using Int = typename TE::Int;
		constexpr int P = static_cast<int>(TE::P_bits);
		constexpr int keep = P + 16;
		const Int N2 = N * N;                                              // x^2 = N^2 2^2q, exact
		// the scales in long long: 2q overflows an int at the smallest numbers of a wide exponent
		// field (hfloat<6,29>), where x^2 vanishes at these precisions and is zero, inexact
		const long long top2 = 2LL * msb_of(N) + 2;
		const long long sA = 2LL * q + static_cast<long long>(TE::Q);
		const long long sX = 2LL * q + P + 1;
		bool inexact{ true };
		const Int A = (sA + top2 < 0) ? Int(0) : TE::shift(N2, static_cast<int>(sA), inexact);
		const rel<Int> E = exp_minus<TE>(A, inexact ? 1 : 0);
		const Int X2 = (sX + top2 < 0) ? Int(0) : TE::shift(N2, static_cast<int>(sX), inexact);   // 2 x^2 at P bits, within 1
		// et bounds the computed term's distance to the exact one, in units: with X2 within 1 of
		// 2 x^2 2^P, |tau X - t X2| <= et (X2 + 1) + t, and the two truncations add below 2.
		// Xr >= (X2 + 1) 2^(g - P) carries the ratio at g bits.
		using EI = error_int<TE>;
		constexpr int g = (P > 64) ? 64 : P;
		const EI Xr = narrow_shr<EI>(X2 + Int(1), P - g) + EI(1);
		const EI G = EI(1) << g;
		Int T(TE::S()), t(TE::S());
		EI et(0), esum(0);
		for (long long n = 1; ; ++n) {
			EI en = et * Xr;
			en >>= g;
			en += narrow_shr<EI>(t, P) + EI(2);                          // >= (et (X2 + 1) + t) 2^-P
			et = en / EI(2 * n + 1) + EI(3);
			t = TE::mul(t, X2) / Int(2 * n + 1);
			// stop at a zero term once the ratio of the next ones is below 1/2: the exact tail from
			// here is then at most twice this term's bound
			if (t.iszero() && EI(2) * Xr < EI(2 * n + 3) * G) break;
			T += t;
			esum += et;
		}
		const rel<Int> Ts{ T, widen<Int>(esum + EI(2) * et), -P };
		const rel<Int> C{ two_over_sqrt_pi<TE>(), Int(2), -P };
		const rel<Int> X{ N, Int(0), q };
		return rel_mul(rel_mul(rel_mul(X, C, keep), E, keep), Ts, keep);
	}

	// erfc(x) for x^2 >= 0.7 (P + 8), x = N 2^q > 0, by the asymptotic series, relatively
	template<typename TE>
	inline rel<typename TE::Int> erfc_asymptotic(const typename TE::Int& N, int q) {
		using Int = typename TE::Int;
		constexpr int P = static_cast<int>(TE::P_bits);
		constexpr int keep = P + 16;
		bool inexact{ false };
		const Int N2 = N * N;
		const Int A = TE::shift(N2, 2 * q + static_cast<int>(TE::Q), inexact);
		const rel<Int> E = exp_minus<TE>(A, inexact ? 1 : 0);
		// u = 1 / (2 x^2) at P bits: 2^(P - 2q - 1) / N^2
		const int us = P - 2 * q - 1;
		const Int U = (us >= 0) ? TE::pow2(static_cast<unsigned>(us)) / N2 : Int(0);
		// et bounds the computed term's distance to the exact one, in units: with U within 1 of
		// 2^P / (2 x^2), |tau u - t U| <= et (U + 1) + t, plus the truncation, all times 2n - 1.
		// Ur >= (U + 1) 2^(g - P) carries the ratio at g bits.
		using EI = error_int<TE>;
		constexpr int g = (P > 64) ? 64 : P;
		const EI Ur = narrow_shr<EI>(U + Int(1), P - g) + EI(1);
		Int Sum(TE::S()), t(TE::S()), tail(0);
		EI et(0), esum(0);
		for (long long n = 1; ; ++n) {
			EI en = et * Ur;
			en >>= g;
			en += narrow_shr<EI>(t, P) + EI(2);                          // >= (et (U + 1) + t) 2^-P
			const EI enext = (en + EI(1)) * EI(2 * n - 1);
			const Int next = TE::mul(t, U) * Int(2 * n - 1);
			// the smallest term: the remainder is below the first term left out
			if (next.iszero() || !(next < t)) { tail = next + widen<Int>(enext); break; }
			t = next;
			et = enext;
			if (n & 1) Sum -= t; else Sum += t;
			esum += et;
		}
		const rel<Int> Ss{ Sum, widen<Int>(esum) + tail, -P };
		// 1 / (x sqrt(pi)) = (2 / sqrt(pi)) / (2 x)
		const rel<Int> C{ two_over_sqrt_pi<TE>(), Int(2), -P };
		const rel<Int> invx = rel_div<Int, TE::P_bits>(rel<Int>{ Int(1), Int(0), -1 }, rel<Int>{ N, Int(0), q });
		return rel_mul(rel_mul(rel_mul(C, invx, keep), E, keep), Ss, keep);
	}

	// Stirling's coefficients B_2k / (2k (2k - 1)), k = 1..30, as exact fractions; the largest is
	// below 2^104, and the first one left out (k = 31) below 2^110
	inline constexpr const char* stirling_num[30] = {
		"1", "-1", "1",
		"-1", "1", "-691",
		"1", "-3617", "43867",
		"-174611", "77683", "-236364091",
		"657931", "-3392780147", "1723168255201",
		"-7709321041217", "151628697551", "-26315271553053477373",
		"154210205991661", "-261082718496449122051", "1520097643918070802691",
		"-2530297234481911294093", "25932657025822267968607", "-5609403368997817686249127547",
		"19802288209643185928499101", "-61628132164268458257532691681", "29149963634884862421418123812691",
		"-354198989901889536240773677094747", "2913228046513104891794716413587449", "-1215233140483755572040304994079820246041491",
	};
	inline constexpr const char* stirling_den[30] = {
		"12", "360", "1260", "1680", "1188",
		"360360", "156", "122400", "244188", "125400",
		"5796", "1506960", "300", "93960", "2492028",
		"505920", "396", "2418179400", "444", "21106800",
		"3109932", "118680", "25380", "104700960", "6468",
		"324360", "2283876", "382800", "40356", "201025024200",
	};

	// v 2^n, for n >= 0
	template<typename Int>
	inline Int shl(const Int& v, int n) { Int r(v); r <<= n; return r; }

	// a decimal integer
	template<typename Int>
	inline Int parse_decimal(const char* t) {
		const bool neg = (*t == '-');
		if (neg) ++t;
		Int r(0);
		for (; *t; ++t) r = r * Int(10) + Int(static_cast<long long>(*t - '0'));
		return neg ? -r : r;
	}

	// the Stirling coefficients as engine integers, parsed once per engine
	template<typename GE>
	inline const std::array<typename GE::Int, 60>& stirling_coefficients() {
		using Int = typename GE::Int;
		static const std::array<Int, 60> c = [] {
			std::array<Int, 60> t{};
			for (int k = 0; k < 30; ++k) {
				t[2 * k] = parse_decimal<Int>(stirling_num[k]);
				t[2 * k + 1] = parse_decimal<Int>(stirling_den[k]);
			}
			return t;
		}();
		return c;
	}

	// log of a positive relative value a = (v +- e) 2^s, at the engine's P fraction bits, signed
	template<typename GE>
	inline typename GE::Int log_rel(const rel<typename GE::Int>& a, typename GE::Int& err) {
		using Int = typename GE::Int;
		constexpr int P = static_cast<int>(GE::P_bits);
		const int m = msb_of(a.v);
		const long long k = static_cast<long long>(m) + a.s;                  // a in [2^k, 2^(k + 1))
		bool inexact{ false };
		const Int M = GE::shift(a.v, P - m, inexact);                         // the mantissa in [1, 2)
		const Int eM = GE::shift(a.e, P - m, inexact) + Int(2);
		unsigned long long el{ 0 };
		const Int L = GE::log_mantissa(M, static_cast<unsigned long long>(static_cast<long long>(eM)), el);
		Int K = Int(k < 0 ? -k : k) * GE::ln2_Q();
		K >>= 32;
		err = Int(static_cast<long long>(el + 2));
		return (k < 0) ? L - K : L + K;
	}

	// ln(2 pi) / 2 at P fraction bits, and its error bound in units: ln(pi) within log_of's bound,
	// ln(2) within one unit, and the halving's truncation
	template<typename GE>
	struct half_ln_2pi_value {
		typename GE::Int v;
		unsigned long long err;
	};
	template<typename GE>
	inline const half_ln_2pi_value<GE>& half_ln_2pi() {
		using Int = typename GE::Int;
		static const half_ln_2pi_value<GE> c = [] {
			unsigned long long e{ 0 };
			const Int lnpi = GE::log_of(GE::pi_at(GE::P_bits), 1, e);
			Int r = lnpi + GE::ln2_P();
			r >>= 1;
			return half_ln_2pi_value<GE>{ r, (e + 1) / 2 + 2 };
		}();
		return c;
	}

	// lgamma(z) for z = N 2^q > 0, signed, at GE's P fraction bits (the caller's P + 128): z is shifted
	// up to Z0 = 2^z0bits, then Stirling.  err bounds the result.
	template<typename GE>
	inline typename GE::Int lgamma_pos(const typename GE::Int& N, int q, typename GE::Int& err) {
		using Int = typename GE::Int;
		constexpr int P = static_cast<int>(GE::P_bits);
		// the first term left out is below 2^110 / Z0^61 <= 2^-(P + 8), a fraction of a unit.  The
		// shift takes up to Z0 products, so the cost doubles every 61 bits of P: some 10^3 products
		// for hfp128's second evaluation, 10^5 at 100 hex digits.  Formats much wider than that
		// need more coefficients, generated for their precision, to keep Z0 small.
		constexpr int z0bits = (P + 118) / 61 + 1;
		constexpr int keep = P + 16;
		bool inexact{ false };
		// the integer part of z, to choose the shift m
		const int top = msb_of(N) + q;
		long long m = 0;
		if (top < z0bits) {
			const long long zi = (q >= 0) ? static_cast<long long>(N) << q : static_cast<long long>(GE::shift(N, q, inexact));
			m = (1LL << z0bits) - zi;
		}
		Int Nz(N);
		int qz = q;
		rel<Int> prod{ Int(1), Int(0), 0 };
		if (m > 0) {
			const int qf = (q < 0) ? q : 0;
			const Int Nf = (q < 0) ? N : shl(N, q);
			const Int one = (q < 0) ? GE::pow2(static_cast<unsigned>(-q)) : Int(1);
			// the factors z + i are exact: the product's error is its own, times each later factor,
			// plus the trims, as rel_mul keeps it, with two products per factor instead of four
			Int pv(1), pe(0), f(Nf);
			int ps = 0;
			for (long long i = 0; i < m; ++i, f += one) {
				pv *= f;
				if (!pe.iszero()) pe *= f;
				ps += qf;
				const int d = msb_of(pv) + 1 - keep;
				if (d > 0) { pv >>= d; pe >>= d; pe += Int(2); ps += d; }
			}
			prod = rel<Int>{ pv, pe, ps };
			Nz = f;                                                          // z + m, exact
			qz = qf;
		}
		strip(Nz, qz);
		// (z - 1/2) ln z - z + ln(2 pi) / 2, z the shifted argument
		bool lneg{ false };
		unsigned long long elnz{ 0 };
		const Int lnz = GE::log(Nz, qz, lneg, elnz);
		Int H;                                                               // z - 1/2 = H 2^qh, exact
		int qh;
		if (qz < 0) { H = shl(Nz, 1) - GE::pow2(static_cast<unsigned>(-qz)); qh = qz - 1; }
		else { H = shl(Nz, qz + 1) - Int(1); qh = -1; }
		const Int T1 = GE::shift(H * lnz, qh, inexact);
		const Int E1 = GE::shift(H * Int(static_cast<long long>(elnz)), qh, inexact) + Int(2);
		const Int Zp = GE::shift(Nz, qz + P, inexact);                     // z, exact
		// the series sum c_k / z^(2k - 1), with 1 / z = 2^(P - qz) / Nz
		// below 2^-P when z > 2^P: its floor is then zero
		const Int W = (qz <= P) ? GE::pow2(static_cast<unsigned>(P - qz)) / Nz : Int(0);
		const Int W2 = GE::mul(W, W);
		const auto& c = stirling_coefficients<GE>();
		Int S(0), pw(W);
		for (int k = 0; k < 30; ++k) {
			if (pw.iszero()) break;
			S += (c[2 * k] * pw) / c[2 * k + 1];
			pw = GE::mul(pw, W2);
		}
		// each power is within k + 1 units, times |c_k| < 2^104, and the left-out tail is below 2^-P
		const Int ES = Int(32) * GE::pow2(105);
		const auto& h = half_ln_2pi<GE>();
		Int L = T1 - Zp + h.v + S;
		err = E1 + ES + Int(static_cast<long long>(h.err)) + Int(8);
		if (m > 0) {
			Int elp;
			const Int lp = log_rel<GE>(prod, elp);
			L -= lp;
			err += elp;
		}
		return L;
	}

	// sin(pi d) for an exact |d| = D 2^qd <= 1/2, relatively
	template<typename GE>
	inline rel<typename GE::Int> sin_pi(const typename GE::Int& D, int qd) {
		using Int = typename GE::Int;
		constexpr int P = static_cast<int>(GE::P_bits);
		const rel<Int> r = rel_mul(rel<Int>{ D, Int(0), qd }, rel<Int>{ GE::pi_P(), Int(1), -P }, P + 16);
		return sin_of<GE>(r);
	}

}}} // namespace sw::universal::hfloat_kernel
