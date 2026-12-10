#pragma once
// hex_kernel.hpp: hexadecimal-native exponential, logarithm and square root kernels for hfloat (#2167)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The hfloat math library used to be hfloat(std::f(double(x))): 53 bits, so hfp128 kept 16 of its
// 34 digits and hfp64's log near 1 lost all of them.  These kernels stay in the format's own
// radix.  An hfloat 0.f 16^e is the integer f times 2^(4e - fbits), a power of 16 being a power of
// 2, so an argument enters exactly.  A working value is an integer V read as V 2^-P, a binary fixed
// point with P fraction bits, and every operation is integer arithmetic on V (blockbinary limbs),
// each truncated, with a counted bound on the error in units of 2^-P.  A result leaves as an
// integer times a power of 2 and is truncated once to ndigits hex digits by the hfloat's own
// rounding step, as every System/360 result is (#2105).
//
// Truncation (Ziv): a kernel returns V and a bound err with the exact result strictly inside
// (V - err, V + err).  Truncation is monotone, so when V - err and V + err truncate to the same
// hfloat, so does the exact result.  The first try uses P = fbits + 40; the rare argument whose
// result lies too close to a hex-digit boundary is evaluated again with P = 2 fbits + 96, which is
// then truncated as it is.  The boundaries are representable values, so an exact representable
// result would never be decided: those (exp(0), exp2(k), exp10(k), log(1), log2(2^k),
// log10(10^k)) are produced exactly, and arguments so small that the result is within a unit of a
// boundary (exp(x) near 1, expm1(x) and log1p(x) near x) are answered from the sign of x.
//
// The reductions work on the binary exponent of the hex value:
//   log:   x = m 2^k, m in [1, 2); m divided by the exact 1 + i/16 into t in [1, 1 + 1/16), and
//          log(t) = 2 atanh((t - 1)/(t + 1)), each term gaining 10 bits.  Arguments within 1/16
//          of 1 go through log1p of the exact difference x - 1.
//   log1p: for |x| < 1/16, log1p(x) = x * 2 R A(z^2), R = 1/(2 + x), z = x R, A the atanh series
//          over z: the factor x stays exact, so the relative accuracy holds for any tiny x.
//   exp:   exp(x) = 2^k exp(y), k the nearest integer to x/ln(2), so 2^k goes into the result's
//          exponent with no conversion; |y| <= ln(2)/2 is divided by 2^8, its Taylor series
//          summed, and squared 8 times.
//   expm1: for |x| < 1/16, expm1(x) = x * G(x), G = sum x^n/(n + 1)!, again with x exact.
// The constants ln(2), ln(10) and ln(1 + i/16) are not tables: each is 2 atanh(a/b) of a small
// rational, summed once per precision at 48 bits past P and cached, so any width is covered.
#include <cerrno>
#include <bit>
#include <cstdint>
#include <array>
#include <universal/internal/blockbinary/blockbinary.hpp>

namespace sw { namespace universal { namespace hfloat_kernel {

// The fixed-point arithmetic with P fraction bits, for an hfloat of NB fraction bits.  Int holds
// 2 max(P, NB) + 160 bits: a product of two fixed-point values below 2^62 (the largest argument an
// exponential range check lets through), an exact argument times a constant, or an NB-bit
// significand times a factor.
template<unsigned P, unsigned NB = 0>
struct engine {
	static constexpr unsigned P_bits = P;     // the fraction bits, for the helpers outside the engine
	static constexpr unsigned width = (P > NB) ? P : NB;
	static constexpr unsigned nbits = (2u * width + 160u + 31u) / 32u * 32u;
	using Int = blockbinary<nbits, std::uint32_t, BinaryNumberType::Signed>;
	static constexpr unsigned Q = P + 32;     // the reductions' wider precision
	static constexpr unsigned W = Q + 16;     // the precision the constants are summed at

	static Int pow2(unsigned n) { Int r(1); r <<= static_cast<int>(n); return r; }
	static const Int& S() { static const Int s = pow2(P); return s; }

	// the position of the leading 1 bit of v > 0
	static int msb(const Int& v) {
		for (unsigned i = nbits - 1; i-- > 0;) if (v.at(i)) return static_cast<int>(i);
		return -1;
	}

	// N 2^s, truncated when s < 0; inexact is set when nonzero bits were dropped
	static Int shift(const Int& N, int s, bool& inexact) {
		inexact = false;
		Int r(N);
		if (s >= 0) { r <<= s; return r; }
		if (static_cast<unsigned>(-s) >= nbits - 1) { inexact = !N.iszero(); return Int(0); }
		r >>= -s;
		Int back(r);
		back <<= -s;
		inexact = !(back == N);
		return r;
	}

	// 2 atanh(a/b) at W fraction bits, 0 < a < b <= 47: each term is truncated twice (an error of
	// at most 2 units with the carried one), so the sum is within 4 n + 2 units, n < W/3 terms
	static Int atanh2(long long a, long long b) {
		const Int A(a), B(b), A2(a * a), B2(b * b);
		Int p = (pow2(W) * A) / B;
		Int sum(p);
		for (long long n = 3; ; n += 2) {
			p = (p * A2) / B2;
			const Int t = p / Int(n);
			if (t.iszero()) break;
			sum += t;
		}
		return sum + sum;
	}
	// a constant summed at W bits, read at f <= Q bits: the error is below 2 units of 2^-f
	static Int at(const Int& w, unsigned f) { Int r(w); r >>= static_cast<int>(W - f); return r; }
	static const Int& ln2_W()  { static const Int c = atanh2(1, 3); return c; }                      // ln(2)
	static const Int& ln2_Q()  { static const Int c = at(ln2_W(), Q); return c; }
	static const Int& ln2_P()  { static const Int c = at(ln2_W(), P); return c; }
	static const Int& ln10_Q() { static const Int c = at(Int(3) * ln2_W() + atanh2(1, 9), Q); return c; } // 3 ln(2) + ln(5/4)
	static const Int& ln10_P() { static const Int c = at(Int(3) * ln2_W() + atanh2(1, 9), P); return c; }
	// ln(1 + i/16) = 2 atanh(i/(32 + i)), i = 0..15
	static const Int& ln1p(unsigned i) {
		static const std::array<Int, 16> table = [] {
			std::array<Int, 16> t{};
			t[0] = Int(0);
			for (unsigned k = 1; k < 16; ++k) t[k] = at(atanh2(k, 32 + k), P);
			return t;
		}();
		return table[i];
	}

	// a fraction register of any width, as an Int
	template<typename Wide>
	static Int from(const Wide& f) {
		Int r(0);
		for (unsigned i = 0; i < 32u * Wide::L && i < nbits - 1; ++i) if (f.test(i)) r.setbit(i, true);
		return r;
	}

	// a fixed-point product and quotient of nonnegative values, truncated
	static Int mul(const Int& a, const Int& b) { Int r = a * b; r >>= static_cast<int>(P); return r; }
	static Int div(const Int& a, const Int& b) { Int n(a); n <<= static_cast<int>(P); return n / b; }

	//////////////////////////////////////////////////////////////////////////////////////
	// log(m) for m = M 2^-P in [1, 2): the value and its error bound, in units of 2^-P
	static Int log_mantissa(const Int& M, unsigned long long eM, unsigned long long& err) {
		Int d = M - S();
		d >>= static_cast<int>(P - 4);
		const unsigned i = static_cast<unsigned>(static_cast<long long>(d));   // m in [1 + i/16, 1 + (i+1)/16)
		Int C(static_cast<long long>(i));
		C <<= static_cast<int>(P - 4);
		C += S();                                                // 1 + i/16, exact
		const Int T = div(M, C);                                 // t in [1, 1 + 1/16): error eM + 1
		Int Zn = T - S();
		Zn <<= static_cast<int>(P);
		const Int Z = Zn / (T + S());                            // z < 1/33: error <= eM + 2
		const Int Z2 = mul(Z, Z);                                // error <= 2
		Int A(Z), pw(Z);
		unsigned long long nterms = 0;
		for (long long n = 3; ; n += 2) {
			pw = mul(pw, Z2);                                    // error <= 2
			const Int term = pw / Int(n);
			if (term.iszero()) break;
			A += term;
			++nterms;
		}
		// A: Z's error, 2 per term, and the tail below one unit; log(t) = 2A, plus the constant
		err = 2 * (eM + 2 + 2 * nterms + 3) + 2;
		return A + A + ln1p(i);
	}

	// log(x), x = N 2^q > 0 not within 1/16 of 1: |log(x)| >= 0.06, the magnitude and its sign
	static Int log(const Int& N, int q, bool& neg, unsigned long long& err) {
		const int nb = msb(N);
		const long long k = static_cast<long long>(q) + nb;          // x = m 2^k, m in [1, 2)
		bool inexact{ false };
		const Int M = shift(N, static_cast<int>(P) - nb, inexact);
		const Int L = log_mantissa(M, inexact ? 1 : 0, err);
		const unsigned long long ak = static_cast<unsigned long long>(k < 0 ? -k : k);
		Int K = Int(static_cast<long long>(ak)) * ln2_Q();
		K >>= 32;                                                    // |k| ln(2): error <= 2
		err += 2;
		neg = (k < 0);
		return neg ? K - L : K + L;      // |k| ln(2) > log(m) when k < 0
	}

	// the factor F with log1p(x) = x F, for |x| < 1/16, x = (-1)^neg N 2^q; F near 1
	static Int log1p_factor(const Int& N, int q, bool neg, unsigned long long& err) {
		bool inexact{ false };
		const Int X = shift(N, q + static_cast<int>(P), inexact);   // |x|: error <= 1
		const Int two(2);
		const Int D = neg ? two * S() - X : two * S() + X;          // 2 + x
		const Int R = div(S(), D);                                  // 1/(2 + x), near 0.5: error <= 2
		const Int Z = mul(X, R);                                    // |z| <= 0.033: error <= 2
		const Int Z2 = mul(Z, Z);                                   // error <= 2
		Int A(S()), pw(S());
		unsigned long long nterms = 0;
		for (long long n = 3; ; n += 2) {
			pw = mul(pw, Z2);
			const Int term = pw / Int(n);
			if (term.iszero()) break;
			A += term;
			++nterms;
		}
		err = 2 * nterms + 8 + 2 * (2 + nterms);                    // F = 2 R A: R's error and A's
		Int F = two * R * A;
		F >>= static_cast<int>(P);
		return F;
	}

	// the factor G with expm1(x) = x G, for |x| < 1/16; G near 1
	static Int expm1_factor(const Int& N, int q, bool neg, unsigned long long& err) {
		bool inexact{ false };
		const Int X = shift(N, q + static_cast<int>(P), inexact);
		Int pos(S()), negsum(0), t(S());
		unsigned long long nterms = 0;
		for (long long n = 1; ; ++n) {
			Int tx = t * X;
			tx >>= static_cast<int>(P);
			t = tx / Int(n + 1);                                    // x^n / (n + 1)!
			if (t.iszero()) break;
			if (neg && (n & 1)) negsum += t; else pos += t;
			++nterms;
		}
		err = 2 * nterms + 4;
		return pos - negsum;
	}

	// exp(y) for y = (-1)^neg Y 2^-P, |y| <= 0.35: the value E, in [0.7, 1.42], and its error
	static Int exp_core(const Int& Y, bool neg, unsigned long long eY, unsigned long long& err) {
		Int U(Y);
		U >>= 8;                                                    // error <= eY/256 + 1
		Int E(S()), t(S());
		unsigned long long nterms = 0;
		for (long long n = 1; ; ++n) {
			Int tu = t * U;
			tu >>= static_cast<int>(P);
			t = tu / Int(n);
			if (t.iszero()) break;
			E += t;
			++nterms;
		}
		// the 8 squarings double the relative error each time, plus a unit, and E <= 1.42:
		// 2^8 * 1.42 < 400
		const unsigned long long e0 = 2 * nterms + eY / 256 + 3;
		for (int s = 0; s < 8; ++s) E = mul(E, E);
		err = 400 * (e0 + 1);
		if (neg) { Int one(S()); one <<= static_cast<int>(P); E = one / E; err += 1; }   // 1/E <= 1 <= E keeps the bound
		return E;
	}

	// log(w) for w = W 2^-P >= 1 + 1/16 known within eW units: the value and its error.  w is
	// normalized to m 2^k, m in [1, 2), so log(w) = log(m) + k ln(2); log's slope is at most 1 on
	// [1, 2), so W's error carries over unscaled (#2175: asinh and acosh)
	static Int log_of(const Int& W, unsigned long long eW, unsigned long long& err) {
		const int k = msb(W) - static_cast<int>(P);
		Int M(W);
		M >>= k;
		const unsigned long long eM = ((k < 64) ? (eW >> k) : 0) + 2;
		Int L = log_mantissa(M, eM, err);
		Int K = Int(static_cast<long long>(k)) * ln2_Q();
		K >>= 32;
		err += 2;
		return L + K;
	}

	// exp(a) for a = (-1)^neg A 2^-Q with error eA (units of 2^-Q): E 2^-P 2^k
	static Int exp_reduced(const Int& A, bool neg, unsigned long long eA, long long& k, unsigned long long& err) {
		const Int& L = ln2_Q();
		const long long kk = static_cast<long long>((A + L / Int(2)) / L);   // nearest multiple of ln(2)
		const Int KL = Int(kk) * L;
		bool yneg = false;
		Int YQ;
		if (A < KL) { YQ = KL - A; yneg = true; } else { YQ = A - KL; }
		const unsigned long long eYQ = eA + 2 * static_cast<unsigned long long>(kk) + 1;
		Int Y(YQ);
		Y >>= 32;
		const unsigned long long eY = (eYQ >> 32) + 1;
		k = neg ? -kk : kk;
		return exp_core(Y, yneg != neg, eY, err);
	}
};

// the position of the leading 1 bit of v > 0, for an integer of any width; -1 for zero.  The sign
// bit is not read.  Limb by limb: the kernels call it on every trim.
template<typename Int>
inline int msb_of(const Int& v) {
	constexpr unsigned bib = Int::bitsInBlock;
	for (unsigned b = Int::nrBlocks; b-- > 0;) {
		std::uint64_t x = static_cast<std::uint64_t>(v.block(b));
		const unsigned lo = b * bib;
		if (lo + bib > Int::nbits - 1) {                                  // the block holding the sign bit
			const unsigned keep = Int::nbits - 1 - lo;
			x &= (keep >= 64) ? ~0ull : ((1ull << keep) - 1ull);
		}
		if (x != 0) return static_cast<int>(lo) + static_cast<int>(std::bit_width(x)) - 1;
	}
	return -1;
}

// a nonnegative integer in another width; the value must fit
template<typename To, typename From>
inline To recast(const From& v) {
	To r(0);
	for (unsigned i = 0; i + 1 < From::nbits && i + 1 < To::nbits; ++i) if (v.at(i)) r.setbit(i, true);
	return r;
}

// floor(sqrt(v)) for v >= 0: Newton's iteration from above, which decreases to the floor
template<typename Int>
inline Int isqrt(const Int& v) {
	if (v.iszero()) return Int(0);
	Int x(1);
	x <<= (msb_of(v) + 2) / 2;                                        // 2^ceil(bits / 2) > sqrt(v)
	for (;;) {
		Int y = x + v / x;
		y >>= 1;
		if (!(y < x)) return x;
		x = y;
	}
}

// 2^g mod m for m >= 1, by squaring: an exponent gap of the whole range takes a few dozen products.
// Int holds twice m's bits.
template<typename Int>
inline Int pow2_mod(unsigned long long g, const Int& m) {
	if (m == Int(1)) return Int(0);
	Int r(1), b(2);
	b = b % m;
	while (g != 0) {
		if (g & 1ull) r = (r * b) % m;
		b = (b * b) % m;
		g >>= 1;
	}
	return r;
}

// the trailing zero bits of N > 0, moved into q
template<typename Int>
inline void strip(Int& N, int& q) {
	if (N.iszero()) return;
	while (!N.at(0)) { N >>= 1; ++q; }
}

// the hfloat (-1)^neg V 2^scale2, truncated to ndigits hex digits.  A result past the format's
// range saturates or becomes zero, with errno = ERANGE.
template<typename Hfloat, typename Int>
inline Hfloat chop(bool neg, int scale2, const Int& V) {
	hfloat_detail::wide<Int::nbits> w;
	int top = -1;
	for (unsigned i = 0; i + 1 < Int::nbits; ++i) if (V.at(i)) { w.set(i); top = static_cast<int>(i); }
	if (top >= 0) {
		const long long t = static_cast<long long>(top) + scale2;    // the value lies in [2^t, 2^(t+1))
		if (t >= 4LL * Hfloat::emax || t < 4LL * (Hfloat::emin - 1)) errno = ERANGE;
	}
	Hfloat r;
	r.assign_truncated(neg, w, scale2);
	return r;
}

// an hfloat as an engine integer N with x = (-1)^s N 2^q
template<typename Eng, typename Hfloat>
inline typename Eng::Int significand_of(const Hfloat& x, bool& s, int& q) {
	int e{ 0 };
	typename Hfloat::frac_t f;
	x.decode_normalized(s, e, f);
	q = 4 * e - static_cast<int>(Hfloat::fbits);
	return Eng::from(f);
}

// the position of the leading bit of |x| (|x| in [2^t, 2^(t+1))), for x != 0
template<typename Hfloat>
inline int top_bit(const Hfloat& x) {
	bool s{ false };
	int e{ 0 };
	typename Hfloat::frac_t f;
	x.decode_normalized(s, e, f);
	return f.msb() + 4 * e - static_cast<int>(Hfloat::fbits);
}

// the neighbour of x != 0 one unit away from zero (away) or toward it, exactly; past maxpos it
// stays at maxpos, and below the smallest normal it is zero (HFP has no subnormals)
template<typename Hfloat>
inline Hfloat step(const Hfloat& x, bool away) {
	constexpr unsigned fbits = Hfloat::fbits;
	bool s{ false };
	int e{ 0 };
	typename Hfloat::frac_t f;
	x.decode_normalized(s, e, f);
	hfloat_detail::wide<fbits + 4u> g = f.template resize<fbits + 4u>();
	int scale2 = 4 * e - static_cast<int>(fbits);
	if (away) {
		g.add(hfloat_detail::wide<fbits + 4u>::from_u64(1));        // may carry into a new hex digit
	}
	else {
		hfloat_detail::wide<fbits + 4u> lead;
		lead.set(fbits - 4u);
		if (g.compare(lead) == 0) {                                 // 16^(e-1): the next one down has a smaller unit
			g.clear();
			for (unsigned i = 0; i < fbits; ++i) g.set(i);
			scale2 -= 4;
		}
		else {
			g.decrement();
		}
	}
	Hfloat r;
	r.assign_truncated(s, g, scale2);
	return r;
}

// A result within a unit of 1: 1 itself, or a value just below it (below), truncated. In a format
// whose range ends below 1 (es = 1: hfloat<2,1> maxpos is 0.99609375), 1 lies past maxpos and
// saturates to it with ERANGE, as chop() does for a result of 1 or more and as error_and_gamma.cpp
// pins for hfloat<1,1>; a value just below 1 truncates to maxpos, in range. Hfloat(1) saturated
// without ERANGE, and step() then landed a unit below maxpos: cos was 0.9921875 (#2204).
template<typename Hfloat>
inline Hfloat one_or_range_error(bool below = false) {
	const Hfloat one(1);
	// decided in the format: hfloat<14,1> saturates 1 to maxpos = 1 - 2^-56, which double rounds to 1.0
	if (!one.isone()) {
		if (!below) errno = ERANGE;
		return Hfloat(SpecificValue::maxpos);
	}
	return below ? step(one, false) : one;
}

// A result that is the argument itself, for a tiny x: x, or zero with ERANGE when x lies below the
// smallest normal (an unnormalized encoding: HFP has no subnormals). Arithmetic flushes such a value
// (x * 1 is 0), and so do the shortcuts that step toward zero; the ones that returned x passed it
// through unchanged (#2204).
template<typename Hfloat>
inline Hfloat tiny_result(const Hfloat& x) {
	if (x.iszero()) return x;
	if (top_bit(x) < top_bit(Hfloat(SpecificValue::minpos))) { errno = ERANGE; return Hfloat(0); }
	return x;
}

// an integer result q, rounded to the format, or its saturation with ERANGE when |q| lies past
// maxpos. An in-range q the significand cannot hold exactly (hfloat<1,7> log2(2^17) = 17) is an
// ordinary rounding, not a range error
template<typename Hfloat>
inline Hfloat integer_or_range_error(int q) {
	const Hfloat r(q);
	if (q == 0) return r;
	// a format whose range ends below 1 holds no nonzero integer; decided in the format, as
	// double(maxpos) rounds hfloat<14,1>'s 1 - 2^-56 to 1.0 (#2204)
	if (!Hfloat(1).isone()) { errno = ERANGE; return r; }
	// otherwise maxpos >= 15: a log2 result, |q| <= 4 (emax + ndigits), lies well inside, and the
	// comparison through double decides only a q far past it
	const Hfloat top(SpecificValue::maxpos);
	if (static_cast<double>(q < 0 ? -q : q) > static_cast<double>(top)) errno = ERANGE;
	return r;
}

// Ziv's test: the exact result lies strictly inside (V - err, V + err), times 2^scale2
template<typename Hfloat, typename Int>
inline bool decide(Hfloat& r, bool neg, int scale2, const Int& V, const Int& err, bool last) {
	if (last) { r = chop<Hfloat>(neg, scale2, V); return true; }
	if (!(err < V)) return false;
	// the endpoints must agree in value and in range: near the overflow limit both can saturate to
	// maxpos while only one lies past 16^emax, and the result's ERANGE would then be the estimate's
	const int saved = errno;
	errno = 0;
	const Hfloat lo = chop<Hfloat>(neg, scale2, V - err);
	const bool rlo = (errno != 0);
	errno = 0;
	const Hfloat hi = chop<Hfloat>(neg, scale2, V + err);
	const bool rhi = (errno != 0);
	errno = saved;
	if (!(lo == hi) || rlo != rhi) return false;
	r = chop<Hfloat>(neg, scale2, V);                              // sets errno for a result out of range
	return true;
}

// A test hook: true skips the first evaluation, so a regression test can run its golden values
// through the second one, which otherwise runs only when the first cannot decide.  Never set it
// outside a test.
inline bool ziv_last_pass_only = false;

// Evaluate at P = fbits + 40, and again at P = 2 fbits + 96 when that is not decided.  The second
// evaluation is truncated as it is, without a test: with fbits + 96 guard bits, a result that is
// still undecided would have to lie within 2^-(2 fbits + 80) of a hex-digit boundary.
template<typename Hfloat, typename Kernel>
inline Hfloat ziv(const Kernel& kernel) {
	constexpr unsigned n = Hfloat::fbits;
	constexpr unsigned P1 = n + 40;
	constexpr unsigned P2 = 2 * n + 96;
	Hfloat r;
	if (!ziv_last_pass_only && kernel.template operator()<P1>(r, false)) return r;
	kernel.template operator()<P2>(r, true);
	return r;
}

}}} // namespace sw::universal::hfloat_kernel
