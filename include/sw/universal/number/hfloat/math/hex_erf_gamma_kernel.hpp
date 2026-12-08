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
//   lgamma  Stirling's series, after the argument is shifted up to Z0.  Z0 and the number of terms K
//             are chosen together for the precision (some 0.1 P to 0.2 P each), and the coefficients
//             B_2k / (2k (2k - 1)) are generated for it from the tangent numbers, once per engine.
//             The terms are relative values, so a coefficient's size costs no guard bits, and the
//             first term left out bounds the rest.  The shift's product z (z + 1) ... (z + m - 1)
//             is kept relatively.
//   x < 0   the reflection Gamma(x) = pi / (sin(pi x) Gamma(1 - x)), sin(pi x) from the exact
//             distance d of x to the nearest integer, sin(pi d) relative for any small d.
#include <cerrno>
#include <cstdint>
#include <array>
#include <cmath>
#include <vector>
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

	// v 2^n, for n >= 0
	template<typename Int>
	inline Int shl(const Int& v, int n) { Int r(v); r <<= n; return r; }

	// v m and floor(v / d) for v >= 0 and a small m or d, limb by limb: a full product would cost
	// the square of the engine integer's width, and the coefficients take some K^2 / 2 of them
	template<typename Int>
	inline Int mul_small(const Int& v, std::uint32_t m) {
		static_assert(sizeof(typename Int::BlockType) == 4, "mul_small: 32-bit limbs");
		Int r(0);
		std::uint64_t carry{ 0 };
		for (unsigned b = 0; b < Int::nrBlocks; ++b) {
			const std::uint64_t t = static_cast<std::uint64_t>(v.block(b)) * m + carry;
			r.setblock(b, static_cast<std::uint32_t>(t));
			carry = t >> 32;
		}
		return r;
	}
	template<typename Int>
	inline Int div_small(const Int& v, std::uint32_t d) {
		static_assert(sizeof(typename Int::BlockType) == 4, "div_small: 32-bit limbs");
		Int r(0);
		std::uint64_t rem{ 0 };
		for (unsigned b = Int::nrBlocks; b-- > 0;) {
			const std::uint64_t t = (rem << 32) | v.block(b);
			r.setblock(b, static_cast<std::uint32_t>(t / d));
			rem = t % d;
		}
		return r;
	}

	// a m, for a relative value a and a small m: exact
	template<typename Int>
	inline rel<Int> rel_scale(const rel<Int>& a, std::uint32_t m) {
		return rel<Int>{ mul_small(a.v, m), mul_small(a.e, m), a.s };
	}

	// a + b, for relative values a, b >= 0: the finer one is cut to the coarser one's unit
	template<typename Int>
	inline rel<Int> rel_add(const rel<Int>& a, const rel<Int>& b) {
		const rel<Int>& hi = (a.s >= b.s) ? a : b;
		const rel<Int>& lo = (a.s >= b.s) ? b : a;
		const int d = hi.s - lo.s;
		Int v(lo.v), e(lo.e);
		if (d > 0) {
			if (d >= static_cast<int>(Int::nbits) - 1) { v = Int(0); e = Int(0); }   // lo is below a unit of hi
			else { v >>= d; e >>= d; }
			e += Int(2);
		}
		return rel<Int>{ hi.v + v, hi.e + e, hi.s };
	}

	// a b, relatively, cut to `keep` bits, with one full product: the error a.v b.e + b.v a.e + a.e b.e
	// is bounded by shifts, (a.v + a.e) < 2^(msb + 1) and b.v < 2^(msb + 1), at most twice the exact
	// bound.  For the series, whose errors stay a few bits wide.
	template<typename Int>
	inline rel<Int> rel_mul_lean(const rel<Int>& a0, const rel<Int>& b0, int keep) {
		const rel<Int> a = rel_trim(a0, keep);
		const rel<Int> b = rel_trim(b0, keep);
		Int e(0);
		if (!b.e.iszero()) e += shl(b.e, msb_of(a.v + a.e) + 1);
		if (!a.e.iszero()) e += shl(a.e, msb_of(b.v) + 1);
		return rel_trim(rel<Int>{ a.v * b.v, e, a.s + b.s }, keep);
	}

	// an upper bound on v 2^sh, v >= 0, in whole units: 2^(msb + 1 + sh), or 1 below a unit
	template<typename Int>
	inline Int units_above(const Int& v, int sh) {
		if (v.iszero()) return Int(0);
		const int b = msb_of(v) + 1 + sh;
		if (b <= 0) return Int(1);
		Int r(1);
		r <<= b;
		return r;
	}

	// Stirling's series lgamma(z) = (z - 1/2) ln z - z + ln(2 pi) / 2 + sum c_k / z^(2k - 1), with
	// c_k = B_2k / (2k (2k - 1)) = (-1)^(k - 1) T_k / ((2k - 1) 2^2k (2^2k - 1)), T_k the tangent numbers.
	// The series envelops lgamma for z > 0: the remainder after any term is below the next one.
	// Its terms fall to about e^(-2 pi z), at k ~ pi z, so z is shifted up to Z0 first, at the cost of
	// a product per step, and K terms are summed.  The plan picks the cheapest Z0 and K whose first
	// term left out, |c_(K+1)| / Z0^(2K + 1), is below 2^-(P + 16), with |c_k| < 2 zeta(2) (2k - 2)! / (2 pi)^2k.
	struct stirling_plan {
		long long z0;
		int K;
	};
	inline stirling_plan plan_stirling(int P) {
		const double l2pi = std::log2(2.0 * 3.14159265358979323846);
		const double lzeta = 1.0 + std::log2(1.645);                      // log2(2 zeta(2))
		const double target = -static_cast<double>(P) - 16.0;
		stirling_plan best{ 1LL << 20, 0 };
		double cost = 1e300;
		for (long long z = 1; z < (1LL << 20) && static_cast<double>(z) < cost; ++z) {
			const double lz = std::log2(static_cast<double>(z));
			double lf{ 0.0 };                                                // log2((2k)!)
			double prev = 1e300;
			for (int k = 1; ; ++k) {
				lf += std::log2(2.0 * k - 1.0) + std::log2(2.0 * k);
				const double t = lzeta + lf - (2.0 * k + 2.0) * l2pi - (2.0 * k + 1.0) * lz;   // |c_(k+1)| / z^(2k + 1)
				const double c = static_cast<double>(z) + 3.0 * k;    // a product per shift step, about 3 per term (measured)
				if (c >= cost || t > prev) break;                            // dearer, or past the smallest term
				if (t <= target) { cost = c; best = stirling_plan{ z, k }; break; }
				prev = t;
			}
		}
		return best;
	}

	// the plan and |c_1| .. |c_(K+1)| as relative values, generated once per engine at P + 32 bits from
	// the tangent numbers (Brent and Harvey's recurrence: products by small integers and sums of
	// positive values, so the relative error grows by a few units per step), errors tracked, and
	// stored at the series' P + 16 bits
	template<typename GE>
	struct stirling_table {
		stirling_plan plan;
		std::vector<rel<typename GE::Int>> c;
	};
	template<typename GE>
	inline const stirling_table<GE>& stirling_coefficients() {
		using Int = typename GE::Int;
		static const stirling_table<GE> table = [] {
			constexpr int keep = static_cast<int>(GE::P_bits) + 32;
			stirling_table<GE> t{ plan_stirling(static_cast<int>(GE::P_bits)), {} };
			const int n = t.plan.K + 1;
			std::vector<rel<Int>> T(static_cast<std::size_t>(n) + 1);
			T[1] = rel<Int>{ Int(1), Int(0), 0 };
			for (int k = 2; k <= n; ++k) T[k] = rel_trim(rel_scale(T[k - 1], static_cast<std::uint32_t>(k - 1)), keep);
			for (int k = 2; k <= n; ++k) {
				T[k] = rel_trim(rel_scale(T[k], 2u), keep);
				for (int j = k + 1; j <= n; ++j) {
					T[j] = rel_trim(rel_add(rel_scale(T[j - 1], static_cast<std::uint32_t>(j - k)),
					                        rel_scale(T[j], static_cast<std::uint32_t>(j - k + 2))), keep);
				}
			}
			t.c.reserve(static_cast<std::size_t>(n));
			for (int k = 1; k <= n; ++k) {
				// T_k / (2k - 1): widened to keep + 16 bits first (the small T_k are exact integers of a
				// few bits), then a floor
				const int up = keep + 16 - msb_of(T[k].v);
				rel<Int> a{ shl(T[k].v, up), shl(T[k].e, up), T[k].s - up };
				const std::uint32_t d = static_cast<std::uint32_t>(2 * k - 1);
				a.v = div_small(a.v, d);
				a.e = div_small(a.e, d) + Int(2);
				// / (2^2k - 1) = 2^-2k (1 + 2^-2k + 2^-4k + ...): each term truncated, and the terms
				// that vanish sum below 2 units; the error grows by at most 4/3
				Int sum(a.v);
				long long terms{ 0 };
				for (long long sh = 2LL * k; sh < static_cast<long long>(Int::nbits) - 1; sh += 2LL * k) {
					Int u(a.v);
					u >>= static_cast<int>(sh);
					if (u.iszero()) break;
					sum += u;
					++terms;
				}
				a.e = a.e + a.e + Int(terms + 2);
				a.v = sum;
				a.s -= 4 * k;                                                     // 2^-2k twice
				t.c.push_back(rel_trim(a, static_cast<int>(GE::P_bits) + 16));     // the series' precision
			}
			return t;
		}();
		return table;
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
	// up to the plan's Z0, then Stirling.  err bounds the result.
	template<typename GE>
	inline typename GE::Int lgamma_pos(const typename GE::Int& N, int q, typename GE::Int& err) {
		using Int = typename GE::Int;
		constexpr int P = static_cast<int>(GE::P_bits);
		constexpr int keep = P + 16;
		const auto& table = stirling_coefficients<GE>();
		const long long Z0 = table.plan.z0;                                  // below 2^20
		bool inexact{ false };
		// the integer part of z, to choose the shift m
		const int top = msb_of(N) + q;
		long long m = 0;
		if (top < 24) {
			const long long zi = (q >= 0) ? static_cast<long long>(N) << q : static_cast<long long>(GE::shift(N, q, inexact));
			if (zi < Z0) m = Z0 - zi;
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
		// the series sum c_k / z^(2k - 1), each term a relative value read at P fraction bits.  It
		// stops at the plan's K + 1st term, or at the first one below 2^-(P + 4), whichever comes
		// first, and that term bounds the rest.
		const rel<Int> w = rel_div<Int, GE::P_bits>(rel<Int>{ Int(1), Int(0), 0 }, rel<Int>{ Nz, Int(0), qz });
		const rel<Int> w2 = rel_mul_lean(w, w, keep);
		rel<Int> pw = w;                                                     // 1 / z^(2k - 1)
		Int S(0), ES(0);
		for (int k = 1; ; ++k) {
			const rel<Int> t = rel_mul_lean(table.c[static_cast<std::size_t>(k - 1)], pw, keep);
			const int sh = t.s + P;                                          // t = v 2^sh units of 2^-P
			if (k > table.plan.K || msb_of(t.v) + sh < -4) {
				ES += units_above(t.v + t.e, sh);
				break;
			}
			Int V(t.v);
			if (sh < 0) V >>= -sh; else V <<= sh;                            // a floor: one unit
			S += (k & 1) ? V : -V;
			ES += units_above(t.e, sh) + Int(1);
			pw = rel_mul_lean(pw, w2, keep);
		}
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
