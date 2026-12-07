#pragma once
// hex_trig_kernel.hpp: hexadecimal-native trigonometric kernels for hfloat (#2176)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The fixed-point engine of exp and log (hex_kernel.hpp) with the constants and reductions of the
// trigonometric functions.  An hfloat 0.f 16^e is N 2^q, a binary value, so the reduction by pi/2
// is the binary Payne-Hanek algorithm on stored bits of 2/pi:
//
//   x (2/pi) = N 2^q sum_j b_j 2^-j.  A bit with j <= q - 2 contributes N 2^(q - j), a multiple
//   of 4, which changes neither the quadrant nor the remainder: it is never read.  The bits up to
//   j1 = q + FB + fbits + 2 give x (2/pi) mod 4 within 2 units of 2^-FB, FB = P + fbits + 64, and
//   the quadrant and the remainder r' in [-1/2, 1/2] follow.  The extra fbits + 64 bits absorb the
//   cancellation of an argument near a multiple of pi/2: the remainder keeps P bits relative as
//   long as |r'| >= 2^-(fbits + 60), and a closer argument is still bounded, so the Ziv test only
//   fails and the wider second pass decides it.
//
// The stored 2/pi has 4096 bits, which covers every argument of a format whose largest exponent
// bit 4 emax plus FB stays within it: every es <= 8 format with up to ~200 hex digits, hfp32, hfp64
// and hfp128 among them.  An argument past the stored bits (a wide exponent field only) is a table
// limit, not a precision loss: sin, cos and tan return zero with errno = EDOM there.  pi is stored
// to the same 4096 bits, for pi/2 and the atan constants.
#include <cerrno>
#include <cstdint>
#include <array>
#include <universal/number/hfloat/math/hex_kernel.hpp>

namespace sw { namespace universal { namespace hfloat_kernel {

	// the fraction bits of 2/pi and of pi, as hex digits: digit i holds the bits 4i + 1 .. 4i + 4
	// below the binary point
	inline constexpr const char two_over_pi_hex[] =
		"A2F9836E4E441529FC2757D1F534DDC0DB6295993C439041FE5163ABDEBBC561"
		"B7246E3A424DD2E006492EEA09D1921CFE1DEB1CB129A73EE88235F52EBB4484"
		"E99C7026B45F7E413991D639835339F49C845F8BBDF9283B1FF897FFDE05980F"
		"EF2F118B5A0A6D1F6D367ECF27CB09B74F463F669E5FEA2D7527BAC7EBE5F17B"
		"3D0739F78A5292EA6BFB5FB11F8D5D0856033046FC7B6BABF0CFBC209AF4361D"
		"A9E391615EE61B086599855F14A068408DFFD8804D73273106061556CA73A8C9"
		"60E27BC08C6B47C419C367CDDCE8092A8359C4768B961CA6DDAF44D15719053E"
		"A5FF07053F7E33E832C2DE4F98327DBBC33D26EF6B1E5EF89F3A1F35CAF27F1D"
		"87F121907C7C246AFA6ED5772D30433B15C614B59D19C3C2C4AD414D2C5D000C"
		"467D862D71E39AC69B0062337CD2B497A7B4D55537F63ED71810A3FC764D2A9D"
		"64ABD770F87C6357B07AE715175649C0D9D63B3884A7CB2324778AD623545AB9"
		"1F001B0AF1DFCE19FF319F6A1E6661579947FBACD87F7EB7652289E83260BFE6"
		"CDC4EF09366CD43F5DD7DE16DE3B58929BDE2822D2E886284D58E232CAC616E3"
		"08CB7DE050C017A71DF35BE01834132E6212830148835B8EF57FB0ADF2E91E43"
		"4A48D36710D8DDAA425FAECE616AA4280AB499D3F2A6067F775C83C2A3883C61"
		"78738A5A8CAFBDD76F63A62DCBBFF4EF818D67C12645CA5536D9CAD2A8288D61"
		;
	inline constexpr const char pi_frac_hex[] =
		"243F6A8885A308D313198A2E03707344A4093822299F31D0082EFA98EC4E6C89"
		"452821E638D01377BE5466CF34E90C6CC0AC29B7C97C50DD3F84D5B5B5470917"
		"9216D5D98979FB1BD1310BA698DFB5AC2FFD72DBD01ADFB7B8E1AFED6A267E96"
		"BA7C9045F12C7F9924A19947B3916CF70801F2E2858EFC16636920D871574E69"
		"A458FEA3F4933D7E0D95748F728EB658718BCD5882154AEE7B54A41DC25A59B5"
		"9C30D5392AF26013C5D1B023286085F0CA417918B8DB38EF8E79DCB0603A180E"
		"6C9E0E8BB01E8A3ED71577C1BD314B2778AF2FDA55605C60E65525F3AA55AB94"
		"5748986263E8144055CA396A2AAB10B6B4CC5C341141E8CEA15486AF7C72E993"
		"B3EE1411636FBC2A2BA9C55D741831F6CE5C3E169B87931EAFD6BA336C24CF5C"
		"7A325381289586773B8F48986B4BB9AFC4BFE81B6628219361D809CCFB21A991"
		"487CAC605DEC8032EF845D5DE98575B1DC262302EB651B8823893E81D396ACC5"
		"0F6D6FF383F442392E0B4482A484200469C8F04A9E1F9B5E21C66842F6E96C9A"
		"670C9C61ABD388F06A51A0D2D8542F68960FA728AB5133A36EEF0B6C137A3BE4"
		"BA3BF0507EFB2A98A1F1651D39AF017666CA593E82430E888CEE8619456F9FB4"
		"7D84A5C33B8B5EBEE06F75D885C12073401A449F56C16AA64ED3AA62363F7706"
		"1BFEDF72429B023D37D0D724D00A1248DB0FEAD349F1C09B075372C980991B7B"
		;

	constexpr unsigned trig_table_bits = 4096;

	// bit j (weight 2^-j, j >= 1) of a table of hex digits
	inline bool table_bit(const char* t, unsigned j) {
		const char ch = t[(j - 1) / 4];
		const unsigned d = (ch <= '9') ? static_cast<unsigned>(ch - '0') : static_cast<unsigned>(ch - 'A' + 10);
		return ((d >> (3 - (j - 1) % 4)) & 1u) != 0;
	}

	// the bits j0 .. j1 of a table as an integer: sum b_j 2^(j1 - j)
	template<typename Int>
	inline Int table_window(const char* t, unsigned j0, unsigned j1) {
		Int r(0);
		for (unsigned j = j0; j <= j1; ++j) if (table_bit(t, j)) r.setbit(j1 - j, true);
		return r;
	}

	// The trigonometric engine: Int is wide enough for the reduction's product N T, P + 3 fbits +
	// 70 bits, and for the products of two P-bit fixed-point values with an fbits-bit factor.  The
	// relative values are kept to P + 16 bits (rel_trim), so a product of one with a P-bit series
	// value, and rel_div's shifted numerator, stay below 2P + 40 bits.
	template<unsigned P, unsigned NB>
	struct trig_engine : engine<P, 2 * NB + 64> {
		using E = engine<P, 2 * NB + 64>;
		static constexpr unsigned nb = NB;                                 // the format's fraction bits
		using Int = typename E::Int;
		static constexpr unsigned W = E::W;

		// pi at f fraction bits, truncated: within a unit of 2^-f.  From the table while it holds f
		// bits, past it (a format of some 4000 fraction bits) from Machin's formula
		static Int pi_at(unsigned f) {
			if (f > trig_table_bits) return pi_machin(f);
			Int r = table_window<Int>(pi_frac_hex, 1, f);
			Int three(3);
			three <<= static_cast<int>(f);
			return r + three;
		}
		// pi = 16 atan(1/5) - 4 atan(1/239) at f + 40 bits, each of its some f / 2 terms within a
		// unit there, then cut to f: the floor of pi 2^f, or a unit below it
		static Int pi_machin(unsigned f) {
			const unsigned g = f + 40;
			auto atan_inv = [g](long long m) {
				Int p = E::pow2(g) / Int(m);                               // m^-(2k + 1) 2^g
				const Int m2(m * m);
				Int sum(p);
				for (long long k = 1; ; ++k) {
					p = p / m2;
					if (p.iszero()) break;
					const Int t = p / Int(2 * k + 1);
					if (k & 1) sum -= t; else sum += t;
				}
				return sum;
			};
			Int r = Int(16) * atan_inv(5) - Int(4) * atan_inv(239) - Int(1);
			r >>= 40;
			return r;
		}
		static const Int& pi_P()     { static const Int c = pi_at(P); return c; }
		static const Int& pi_half_P() { static const Int c = [] { Int r = pi_at(P + 1); r >>= 2; return r; }(); return c; }   // within 1

		// atan(i/16) at P bits for i = 0..16, by Euler's series atan(x) = sum 2^2n (n!)^2 / (2n + 1)!
		// x^(2n + 1) / (1 + x^2)^(n + 1), whose terms shrink by x^2 / (1 + x^2) <= 1/2: summed at W bits
		// and read at P, within 2 units
		static const Int& atan_tab(unsigned i) {
			static const std::array<Int, 17> table = [] {
				std::array<Int, 17> t{};
				t[0] = Int(0);
				for (unsigned k = 1; k <= 16; ++k) {
					const long long a = static_cast<long long>(k);
					const Int den(256 + a * a);
					Int term = (E::pow2(W) * Int(16 * a)) / den;              // x / (1 + x^2)
					Int sum(term);
					for (long long n = 1; ; ++n) {
						term = (term * Int(2 * n * a * a)) / (Int(2 * n + 1) * den);
						if (term.iszero()) break;
						sum += term;
					}
					sum >>= static_cast<int>(W - P);
					t[k] = sum;
				}
				return t;
			}();
			return table[i];
		}
	};

	// a value known to relative precision: (v +- e) 2^s, v >= 0
	template<typename Int>
	struct rel {
		Int v, e;
		int s;
	};

	// a relative value cut to at most `keep` significant bits; the error grows by a unit
	template<typename Int>
	inline rel<Int> rel_trim(const rel<Int>& a, int keep) {
		const int d = msb_of(a.v) + 1 - keep;
		if (d <= 0) return a;
		rel<Int> r{ a.v, a.e, a.s + d };
		r.v >>= d;
		r.e >>= d;
		r.e += Int(2);
		return r;
	}

	// a / b with at least P + 8 significant bits: Q = (a.v 2^K) / b.v, and its error from both.  Both
	// are cut to P + 16 bits first, so a 2P-bit product (a sine) fits the shifted numerator
	template<typename Int, unsigned P>
	inline rel<Int> rel_div(const rel<Int>& a0, const rel<Int>& b0) {
		const rel<Int> a = rel_trim(a0, static_cast<int>(P) + 16);
		const rel<Int> b = rel_trim(b0, static_cast<int>(P) + 16);
		int K = static_cast<int>(P) + 8 + msb_of(b.v) - msb_of(a.v);
		if (K < 0) K = 0;
		Int n(a.v);
		n <<= K;
		const Int Q = n / b.v;
		Int ea(a.e);
		ea <<= K;
		// Q (ea / a + eb / b) + 1, with a / b = Q 2^-K: ea 2^K / b + Q eb / b + 2
		const Int eQ = ea / b.v + (Q * b.e) / b.v + Int(2);
		return rel<Int>{ Q, eQ, a.s - b.s - K };
	}

	// r at P fraction bits, absolute, for |r| <= 1: the value and its error (units of 2^-P)
	template<typename Eng>
	inline typename Eng::Int rel_fixed(const rel<typename Eng::Int>& r, typename Eng::Int& err) {
		using Int = typename Eng::Int;
		bool inexact{ false };
		const Int V = Eng::shift(r.v, r.s + static_cast<int>(Eng::P_bits), inexact);
		const Int E = Eng::shift(r.e, r.s + static_cast<int>(Eng::P_bits), inexact);
		err = E + Int(1);
		return V;
	}

	// sin(r) = r S(r^2) and cos(r) = C(r^2) for |r| <= pi/4 + a little, r known relatively: sin as
	// a relative value, cos at P fraction bits
	template<typename Eng>
	inline rel<typename Eng::Int> sin_of(const rel<typename Eng::Int>& r) {
		using Int = typename Eng::Int;
		Int eRp;
		const Int Rp = rel_fixed<Eng>(r, eRp);
		const Int R2 = Eng::mul(Rp, Rp);                                   // error <= 2 eRp + 1
		Int S(Eng::S()), t(Eng::S());
		unsigned long long nterms = 0;
		for (long long n = 1; ; ++n) {
			t = Eng::mul(t, R2) / Int((2 * n) * (2 * n + 1));
			if (t.iszero()) break;
			if (n & 1) S -= t; else S += t;
			++nterms;
		}
		const Int eS = eRp + Int(static_cast<long long>(2 * nterms + 2));  // r^2's error moves S by <= r^2's / 6
		// (v +- e)(S +- eS): v S, with v eS + S e + e eS
		return rel<Int>{ r.v * S, r.v * eS + S * r.e + r.e * eS, r.s - static_cast<int>(Eng::P_bits) };
	}

	template<typename Eng>
	inline typename Eng::Int cos_of(const rel<typename Eng::Int>& r, typename Eng::Int& err) {
		using Int = typename Eng::Int;
		Int eRp;
		const Int Rp = rel_fixed<Eng>(r, eRp);
		const Int R2 = Eng::mul(Rp, Rp);
		Int C(Eng::S()), t(Eng::S());
		unsigned long long nterms = 0;
		for (long long n = 1; ; ++n) {
			t = Eng::mul(t, R2) / Int((2 * n - 1) * (2 * n));
			if (t.iszero()) break;
			if (n & 1) C -= t; else C += t;
			++nterms;
		}
		err = eRp + Int(static_cast<long long>(2 * nterms + 2));          // |d cos / dr| <= |r| < 1
		return C;
	}

	// atan(w) for w = W 2^-P in [0, 1 + a little], within eW: the nearest i/16 = c, then
	// atan(w) = atan(c) + atan(z), z = (w - c) / (1 + w c), |z| <= 1/31, and atan(z) by its series
	template<typename TE>
	inline typename TE::Int atan_fixed(const typename TE::Int& W, const typename TE::Int& eW, typename TE::Int& err) {
		using Int = typename TE::Int;
		constexpr unsigned P = TE::P_bits;
		Int i16(W);
		i16 >>= static_cast<int>(P - 5);                                   // 32 w
		long long i = (static_cast<long long>(i16) + 1) / 2;               // nearest i/16
		if (i > 16) i = 16;
		Int C(i);
		C <<= static_cast<int>(P - 4);
		const bool zneg = W < C;
		const Int num = zneg ? C - W : W - C;
		const Int den = TE::S() + TE::mul(W, C);
		const Int Z = TE::div(num, den);                                   // |z|: error <= 2 eW + 2
		const Int Z2 = TE::mul(Z, Z);
		Int A(Z), pw(Z);
		unsigned long long nterms = 0;
		for (long long n = 3; ; n += 2) {
			pw = TE::mul(pw, Z2);
			const Int term = pw / Int(n);
			if (term.iszero()) break;
			if ((n / 2) & 1) A -= term; else A += term;
			++nterms;
		}
		err = Int(2) * eW + Int(static_cast<long long>(2 * nterms + 8));
		const Int& T = TE::atan_tab(static_cast<unsigned>(i));
		return zneg ? T - A : T + A;
	}

	// atan(s) for a small s known relatively (s < 1/32): s A(s^2), A = sum (-1)^n s^2n / (2n + 1)
	template<typename TE>
	inline rel<typename TE::Int> atan_small(const rel<typename TE::Int>& s) {
		using Int = typename TE::Int;
		Int eSp;
		const Int Sp = rel_fixed<TE>(s, eSp);
		const Int S2 = TE::mul(Sp, Sp);
		Int A(TE::S()), t(TE::S());
		unsigned long long nterms = 0;
		for (long long n = 1; ; ++n) {
			t = TE::mul(t, S2);
			const Int term = t / Int(2 * n + 1);
			if (term.iszero()) break;
			if (n & 1) A -= term; else A += term;
			++nterms;
		}
		const Int eA = eSp + Int(static_cast<long long>(2 * nterms + 2));
		return rel<Int>{ s.v * A, s.v * eA + A * s.e + s.e * eA, s.s - static_cast<int>(TE::P_bits) };
	}

	// atan(s) for any s >= 0 known relatively, as a relative value: s < 1/32 by the series (relative,
	// for any small s), s <= 1 by atan_fixed, s > 1 as pi/2 - atan(1/s), the last two at P fraction bits
	template<typename TE>
	inline rel<typename TE::Int> atan_any(const rel<typename TE::Int>& s) {
		using Int = typename TE::Int;
		constexpr int P = static_cast<int>(TE::P_bits);
		if (s.v.iszero()) return rel<Int>{ Int(0), s.e + Int(1), s.s };
		const int top = msb_of(s.v) + s.s;                                 // s in [2^top, 2^(top + 1))
		if (top <= -6) return atan_small<TE>(s);
		Int err;
		if (top < 0) {
			Int eW;
			const Int W = rel_fixed<TE>(s, eW);
			const Int A = atan_fixed<TE>(W, eW, err);
			return rel<Int>{ A, err, -P };
		}
		const rel<Int> one{ Int(1), Int(0), 0 };
		const rel<Int> inv = rel_div<Int, TE::P_bits>(one, s);
		Int eW;
		const Int W = rel_fixed<TE>(inv, eW);
		const Int A = atan_fixed<TE>(W, eW, err);
		return rel<Int>{ TE::pi_half_P() - A, err + Int(1), -P };
	}

	// |x| = N 2^q reduced by pi/2: the quadrant k mod 4 and the remainder r = r' pi/2, |r'| <= 1/2,
	// with its sign, as a relative value of P + 16 bits.  False when the bits of 2/pi that the
	// engine's second evaluation (P = 2 nb + 96) would need are past the table: both evaluations
	// draw the same line, so whether an argument is in the domain does not depend on how close its
	// result lies to a hex-digit boundary.
	template<typename TE>
	inline bool reduce_pi_half(const typename TE::Int& N, int q, unsigned& quadrant, bool& rneg, rel<typename TE::Int>& r) {
		using Int = typename TE::Int;
		constexpr long long P = TE::P_bits;
		constexpr long long nb = TE::nb;
		constexpr long long FB = P + nb + 64;
		constexpr long long FB_last = (2 * nb + 96) + nb + 64;
		if (q + FB_last + nb + 2 > static_cast<long long>(trig_table_bits)) return false;
		const long long j1 = q + FB + nb + 2;
		const long long j0 = (q - 1 > 1) ? q - 1 : 1;
		const Int T = table_window<Int>(two_over_pi_hex, static_cast<unsigned>(j0), static_cast<unsigned>(j1));
		Int Y = N * T;                                                     // x (2/pi) 2^(j1 - q)
		Y >>= static_cast<int>(nb + 2);                                    // at FB bits, within 2 units
		Int hi(Y);
		hi >>= static_cast<int>(FB + 2);
		hi <<= static_cast<int>(FB + 2);
		Y -= hi;                                                           // mod 4
		Int half(1);
		half <<= static_cast<int>(FB - 1);
		Int k(Y + half);
		k >>= static_cast<int>(FB);                                        // the nearest integer, 0 .. 4
		quadrant = static_cast<unsigned>(static_cast<long long>(k)) & 3u;
		k <<= static_cast<int>(FB);
		rneg = Y < k;
		Int mag = rneg ? k - Y : Y - k;                                    // |r'| 2^FB, within 2
		// cut to P + 8 significant bits: the error stays below 3 units of the kept ones
		int d = msb_of(mag) - static_cast<int>(P + 8);
		Int e(2);
		if (d > 0) { mag >>= d; e = Int(1) + (Int(2) >> d); } else d = 0;
		const Int& H = TE::pi_half_P();                                    // within 1
		r = rel_trim(rel<Int>{ mag * H, e * H + mag + e, d - static_cast<int>(FB) - static_cast<int>(P) }, static_cast<int>(P) + 16);
		return true;
	}

}}} // namespace sw::universal::hfloat_kernel
