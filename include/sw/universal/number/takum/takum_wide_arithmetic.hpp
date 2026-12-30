#pragma once
// takum_wide_arithmetic.hpp: exact integer evaluation path for the linear takum
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// WHY THIS EXISTS
//
// takum<>'s arithmetic operators evaluated in a double.  That is a single rounding
// -- and therefore correct -- only while the operands themselves are exactly
// representable as doubles, which stops being true at the wide end of the format:
// a takum<nbits, rbits> significand is 1 + p bits with p reaching
// nbits - 2 - rbits, so takum<64,3> carries 60 bits against a double's 53 and both
// operands were quantized BEFORE the operation.  Adding zero was not a no-op
// there.  Issue #1300.
//
// WHAT IT DOES INSTEAD
//
// Everything a linear takum denotes is a dyadic rational:
//
//     |value| = (1 + M/2^p) * 2^c = S * 2^e     with  S = 2^p + M,  e = c - p
//
// so S is an integer below 2^62 and the arithmetic is integer arithmetic.  The
// four operations produce an exact (or exactly-tracked) 128-bit result:
//
//     multiply   the 124-bit integer product of the two significands, exact
//     divide     128 quotient bits developed by restoring division, plus a
//                sticky remainder
//     add / sub  both terms aligned into a 128-bit window, with a sticky bit for
//                whatever falls below it
//     sqrt       a 64-bit integer root of the significand shifted into 128 bits,
//                plus a sticky remainder
//     rsqrt      the integer root of 2^M / S, both remainders folded into one
//                sticky bit
//
// and all of them then take the SAME tail: normalize, round to odd at qbits, and
// hand the result to takum_codec::encode_fraction(), which performs the one
// rounding the target layout actually calls for.
//
// WHY ROUND TO ODD
//
// The tail narrows twice -- 128 bits to qbits here, qbits to p in the codec -- and
// two roundings to nearest disagree with one whenever the exact value sits near a
// tie at the p-bit boundary.  That is not a corner case; the same double rounding
// left 1.8% of cross-conversions off by an ulp before takum_cross_conversion.hpp
// adopted round-to-odd.  Truncating and forcing the low bit instead makes the
// subsequent round-to-nearest-even agree with rounding the exact value directly,
// provided qbits >= p + 2 (see qbits below).
//
// WHY NOT A DOUBLE-DOUBLE
//
// #1300 first proposed evaluating in dd_cascade.  Its ~106 bits restore + - /, but
// the exact product of two 60-bit significands is 120 bits, and while an exact TIE
// is safe there (a tie needs exactly p+1 significant bits, which dd holds exactly)
// a NEAR-tie is not: the exact product can sit 2^-120 from a tie point, below
// dd_cascade's own 2^-104 error.  Integers have no such hole, cost no dependency
// in the core header, and stay usable in a constant-evaluated context.  This is
// the same argument that made takum_log's multiply and divide exact in #1312.
//
// NOT A GENERAL-PURPOSE 128-BIT LIBRARY
//
// u128 below carries exactly the operations this path needs, with the
// preconditions this path guarantees.  It is not a substitute for
// internal/uint128.hpp or for blockbinary<>.

#include <bit>
#include <cassert>
#include <cstdint>

namespace sw { namespace universal { namespace takum_wide {

// ---------------------------------------------------------------------------
// u128: a 128-bit unsigned integer, hi:lo
// ---------------------------------------------------------------------------

struct u128 {
	uint64_t hi;
	uint64_t lo;
};

constexpr u128 make_u128(uint64_t v) noexcept { return u128{ 0ull, v }; }

constexpr bool iszero(const u128& v) noexcept { return (v.hi | v.lo) == 0ull; }

constexpr bool less(const u128& a, const u128& b) noexcept {
	return (a.hi != b.hi) ? (a.hi < b.hi) : (a.lo < b.lo);
}

// Pre: the sum fits 128 bits.  Every caller reserves a bit for the carry.
constexpr u128 add(const u128& a, const u128& b) noexcept {
	u128 r{ a.hi + b.hi, a.lo + b.lo };
	if (r.lo < a.lo) ++r.hi;
	return r;
}

// Pre: a >= b.
constexpr u128 sub(const u128& a, const u128& b) noexcept {
	u128 r{ a.hi - b.hi, a.lo - b.lo };
	if (a.lo < b.lo) --r.hi;
	return r;
}

// Pre: s < 128, and no significant bit is shifted out of the 128-bit value.
//
// The low word's own overflow is intended and is not that: `v.lo << s` drops the
// bits the `v.hi` term simultaneously carries up, which is what makes this a
// 128-bit shift rather than two 64-bit ones.  Unsigned overflow is defined, so
// this is clean under -fsanitize=undefined; -fsanitize=integer reports it, since
// that group flags defined wraparound too.
constexpr u128 shift_left(const u128& v, unsigned s) noexcept {
	if (s == 0u) return v;
	if (s >= 64u) return u128{ v.lo << (s - 64u), 0ull };
	return u128{ (v.hi << s) | (v.lo >> (64u - s)), v.lo << s };
}

// Pre: s < 128.  Bits shifted out are lost; ask any_low_bits() first if they matter.
constexpr u128 shift_right(const u128& v, unsigned s) noexcept {
	if (s == 0u) return v;
	if (s >= 64u) return u128{ 0ull, v.hi >> (s - 64u) };
	return u128{ v.hi >> s, (v.lo >> s) | (v.hi << (64u - s)) };
}

// Is any of the low s bits set?  This is the sticky bit of a right shift by s.
constexpr bool any_low_bits(const u128& v, unsigned s) noexcept {
	if (s == 0u) return false;
	if (s >= 128u) return !iszero(v);
	if (s >= 64u) {
		if (v.lo != 0ull) return true;
		const unsigned t = s - 64u;
		return (t == 0u) ? false : ((v.hi & ((1ull << t) - 1ull)) != 0ull);
	}
	return (v.lo & ((1ull << s) - 1ull)) != 0ull;
}

constexpr bool bit_at(const u128& v, unsigned i) noexcept {
	return (i >= 64u) ? (((v.hi >> (i - 64u)) & 1ull) != 0ull)
	                  : (((v.lo >> i) & 1ull) != 0ull);
}

// Index of the highest set bit.  Pre: v != 0.
constexpr unsigned msb_index(const u128& v) noexcept {
	const uint64_t w    = (v.hi != 0ull) ? v.hi : v.lo;
	const unsigned base = (v.hi != 0ull) ? 64u : 0u;
	return base + 63u - static_cast<unsigned>(std::countl_zero(w));
}

// The exact 128-bit product of two 64-bit values, via 32-bit halves.  No
// __int128 and no intrinsic, so this is portable and constant-evaluable.
constexpr u128 mul64(uint64_t a, uint64_t b) noexcept {
	const uint64_t a0 = a & 0xFFFFFFFFull, a1 = a >> 32;
	const uint64_t b0 = b & 0xFFFFFFFFull, b1 = b >> 32;
	const uint64_t p00 = a0 * b0;
	const uint64_t p01 = a0 * b1;
	const uint64_t p10 = a1 * b0;
	const uint64_t p11 = a1 * b1;
	const uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFull) + (p10 & 0xFFFFFFFFull);
	const uint64_t lo  = (p00 & 0xFFFFFFFFull) | (mid << 32);
	const uint64_t hi  = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
	return u128{ hi, lo };
}

// floor(sqrt(R)), digit by digit, two radicand bits per root bit.  inexact is set
// when R is not a perfect square.  The root is below 2^64 for any R < 2^128; the
// running remainder never exceeds twice the partial root, so after the shift by
// two it stays below 2^67 and the trial 4 * root + 1 below 2^65.
constexpr uint64_t isqrt128(const u128& R, bool& inexact) noexcept {
	u128     rem{ 0ull, 0ull };
	uint64_t root = 0ull;
	for (int i = 63; i >= 0; --i) {
		rem = shift_left(rem, 2u);
		rem.lo |= (bit_at(R, static_cast<unsigned>(2 * i + 1)) ? 2ull : 0ull)
		        | (bit_at(R, static_cast<unsigned>(2 * i))     ? 1ull : 0ull);
		const u128 trial = add(shift_left(make_u128(root), 2u), make_u128(1ull));
		root <<= 1;
		if (!less(rem, trial)) { rem = sub(rem, trial); root |= 1ull; }
	}
	inexact = !iszero(rem);
	return root;
}

// ---------------------------------------------------------------------------
// Values
// ---------------------------------------------------------------------------

// A decoded takum operand:  value = (-1)^sign * S * 2^e,
// with S = 2^p + M in [2^p, 2^(p+1)) -- the significand with its implicit bit
// restored -- and e = c - p.  S < 2^62 for every supported configuration.
struct operand {
	uint64_t S;
	int64_t  e;
	bool     sign;
};

// A partially evaluated result:  value = (-1)^sign * (V + theta) * 2^e,
// with theta in [0,1) and theta > 0 exactly when inexact is set.
//
// Carrying the residue as a flag rather than a value is all round-to-odd needs:
// it asks only whether anything was discarded, never how much.
struct wide_value {
	u128     V;
	int64_t  e;
	bool     sign;
	bool     inexact;
};

template<typename Codec>
constexpr operand decode_operand(bool sign, uint64_t magnitude) noexcept {
	const auto d = Codec::decode(magnitude);
	return operand{ (1ull << d.p) | d.M_bits,
	                d.c - static_cast<int64_t>(d.p),
	                sign };
}

constexpr wide_value widen(const operand& x) noexcept {
	return wide_value{ make_u128(x.S), x.e, x.sign, false };
}

// |v| = (V + theta) * 2^e for a finite, nonzero floating-point v of any binary format (#2335), with
// V the top 128 bits of the significand and inexact set when bits below them were dropped (binary128
// keeps 113, x87 64, so neither drops any).  The scaling is by powers of two only, which a binary
// format performs exactly while the value stays normal: v is scaled TOWARD [2^63, 2^64), never past
// its range, so a subnormal v only grows.  Constant-evaluable: no frexp.
template<typename Real>
constexpr wide_value decompose_binary(Real v) noexcept {
	const bool sign = v < Real(0);
	if (sign) v = -v;
	int64_t e = 0;
	const Real two64 = Real(18446744073709551616.0);                  // 2^64, exact in every binary format
	const Real two63 = Real(9223372036854775808.0);
	const Real two_m64 = Real(1) / two64;                               // 2^-64, exact
	while (v >= two64) { v *= two_m64; e += 64; }                      // v >= 2^64: the product stays >= 1
	while (v < Real(1)) { v *= two64; e -= 64; }
	// v in [1, 2^64): to [2^63, 2^64) by 2^32, 2^16, ... 2^1, at most six steps (#2360: one bit at a
	// time took up to 63, which made long double to takum 4x slower than double)
	// below 2^(64 - k), v takes the step 2^k: every factor is a power of two, so every product is exact
	if (v < Real(4294967296.0))          { v *= Real(4294967296.0); e -= 32; }
	if (v < Real(281474976710656.0))     { v *= Real(65536.0);      e -= 16; }
	if (v < Real(72057594037927936.0))   { v *= Real(256.0);        e -= 8; }
	if (v < Real(1152921504606846976.0)) { v *= Real(16.0);         e -= 4; }
	if (v < Real(4611686018427387904.0)) { v *= Real(4.0);          e -= 2; }
	if (v < two63)                       { v *= Real(2.0);          e -= 1; }
	// The integer part through int64_t: a conversion of a value past 2^63 to or from uint64_t takes a
	// slow path on x87. t = v - 2^63 is exact (both are multiples of v's ulp), and so is t - ti.
	const Real t = v - two63;
	const int64_t ti = static_cast<int64_t>(t);
	const uint64_t hi = static_cast<uint64_t>(ti) | (uint64_t(1) << 63);
	const Real r = (t - static_cast<Real>(ti)) * two64;               // the bits below 2^0, in [0, 2^64)
	uint64_t lo = 0;
	bool inexact = false;
	if (r != Real(0)) {                                                // binary128: x87 and double have none
		const bool top = r >= two63;
		const Real rt = top ? r - two63 : r;
		const int64_t ri = static_cast<int64_t>(rt);
		lo = static_cast<uint64_t>(ri) | (top ? (uint64_t(1) << 63) : uint64_t(0));
		inexact = (rt - static_cast<Real>(ri)) != Real(0);
	}
	return wide_value{ u128{ hi, lo }, e - 64, sign, inexact };
}

// ---------------------------------------------------------------------------
// The three producers
// ---------------------------------------------------------------------------

// Exact: the integer product of the significands, at most 124 bits.
constexpr wide_value multiply(const operand& a, const operand& b) noexcept {
	return wide_value{ mul64(a.S, b.S), a.e + b.e, a.sign != b.sign, false };
}

// S_a / S_b developed to 128 quotient bits with a sticky remainder.
// Pre: b.S != 0 (the caller has already turned x/0 into NaR).
constexpr wide_value divide(const operand& a, const operand& b) noexcept {
	// (S_a << 64) / S_b by restoring division.  The running remainder stays below
	// the divisor, which is under 2^62, so doubling it cannot overflow a uint64_t.
	// The quotient is at most (2^62 << 64) / 1 = 2^126 and cannot overflow either.
#if defined(__SIZEOF_INT128__)
	// Two 128/64 divisions, one per 64-bit quotient digit (#2335: the bit-serial loop below took
	// 128 steps, 8x a multiply).  The first remainder is below S_b < 2^62, so the second dividend
	// rem * 2^64 fits 126 bits.
	__extension__ typedef unsigned __int128 native_u128;   // __extension__: no -Wpedantic warning
	const uint64_t qhi = a.S / b.S, r1 = a.S % b.S;
	const native_u128 n2 = static_cast<native_u128>(r1) << 64;
	const uint64_t qlo = static_cast<uint64_t>(n2 / b.S), rem = static_cast<uint64_t>(n2 % b.S);
	return wide_value{ u128{ qhi, qlo }, a.e - b.e - 64, a.sign != b.sign, rem != 0ull };
#else
	const u128 num = shift_left(make_u128(a.S), 64u);
	u128 q{ 0ull, 0ull };
	uint64_t rem = 0ull;
	for (int i = 127; i >= 0; --i) {
		rem = (rem << 1) | (bit_at(num, static_cast<unsigned>(i)) ? 1ull : 0ull);
		q = shift_left(q, 1u);
		if (rem >= b.S) { rem -= b.S; q.lo |= 1ull; }
	}
	return wide_value{ q, a.e - b.e - 64, a.sign != b.sign, rem != 0ull };
#endif
}

// sqrt(S * 2^e) developed to a 64-bit root with a sticky remainder.
// Pre: the operand is positive; the caller turns sqrt of a negative into NaR.
//
// The radicand is shifted into the top of 128 bits by 64 or 65, whichever leaves
// the exponent even so that it halves exactly.  S < 2^62 keeps it below 2^127, and
// S >= 2^p makes the root at least 2^((p + 64) / 2): never fewer than p + 2 bits
// for p <= 61, which is what round-to-odd at qbits needs to stand in for the
// discarded remainder.
constexpr wide_value sqrt(const operand& a) noexcept {
	const unsigned sh = ((a.e & 1) == 0) ? 64u : 65u;
	bool inexact = false;
	const uint64_t root = isqrt128(shift_left(make_u128(a.S), sh), inexact);
	return wide_value{ make_u128(root), (a.e - static_cast<int64_t>(sh)) / 2, false, inexact };
}

// 1 / sqrt(S * 2^e) = sqrt(2^M / S) * 2^(-(M + e) / 2), with M chosen so that M + e
// is even and Q = floor(2^M / S) has 126 or 127 bits.  Its 63-bit root carries
// p + 2 bits with room to spare.
//
// Two truncations, one sticky bit.  With 2^M / S = Q + f, f in [0,1):
// root <= sqrt(Q) <= sqrt(Q + f) < root + 1, because Q + f < Q + 1 <= (root + 1)^2;
// and sqrt(Q + f) == root only when f == 0 and Q == root^2.  So the true value lies
// strictly inside (root, root + 1) exactly when either remainder is nonzero, which
// is all round-to-odd asks.
// Pre: the operand is positive.
constexpr wide_value rsqrt(const operand& a) noexcept {
	unsigned p = 0;                                     // S in [2^p, 2^(p+1))
	while ((a.S >> (p + 1)) != 0ull) ++p;
	int64_t M = static_cast<int64_t>(p) + 126;
	if (((M + a.e) & 1) != 0) ++M;                      // Q <= 2^(M-p) <= 2^127
	// 2^M / S by restoring division, one numerator bit at a time: the numerator is
	// a single one followed by M zeros, too wide to hold.  The remainder stays below
	// S < 2^62, so doubling it cannot overflow.
	u128     Q{ 0ull, 0ull };
	uint64_t rem = 0ull;
#if defined(__SIZEOF_INT128__)
	// 64 numerator bits at a time (#2335): the numerator 2^M has M + 1 <= 190 bits, three digits at
	// most, and every remainder is below S < 2^62, so rem * 2^64 + digit fits 126 bits.  Q < 2^128,
	// so the digits above its low two are zero.
	{
		__extension__ typedef unsigned __int128 native_u128;   // __extension__: no -Wpedantic warning
		const int64_t ndigits = (M / 64) + 1;                      // the digit holding 2^M is the top one
		for (int64_t d = ndigits - 1; d >= 0; --d) {
			const uint64_t digit = (d == M / 64) ? (1ull << static_cast<unsigned>(M % 64)) : 0ull;
			const native_u128 n = (static_cast<native_u128>(rem) << 64) | digit;
			const uint64_t qd = static_cast<uint64_t>(n / a.S);
			rem = static_cast<uint64_t>(n % a.S);
			Q = u128{ Q.lo, qd };                                  // shift in the next quotient digit
		}
	}
#else
	for (int64_t i = M; i >= 0; --i) {
		rem = (rem << 1) | ((i == M) ? 1ull : 0ull);
		Q = shift_left(Q, 1u);
		if (rem >= a.S) { rem -= a.S; Q.lo |= 1ull; }
	}
#endif
	bool inexact = false;
	const uint64_t root = isqrt128(Q, inexact);
	return wide_value{ make_u128(root), -(M + a.e) / 2, false, inexact || rem != 0ull };
}

// Align two exact terms into a 128-bit window and combine them.  Handles addition,
// subtraction (subtract == true negates b), and the accumulate step of fma, whose
// first term is a 124-bit product rather than a bare significand.
//
// Pre: neither V is zero, and both terms are exact.  An inexact input would break
// the "at most one term is truncated" argument the subtraction path rests on.
constexpr wide_value sum(const wide_value& a, const wide_value& b0, bool subtract) noexcept {
	assert(!iszero(a.V) && !iszero(b0.V));
	assert(!a.inexact && !b0.inexact);

	wide_value b = b0;
	if (subtract) b.sign = !b.sign;

	// Anchor the window on whichever term has the higher leading bit and let it
	// land on bit 126, leaving bit 127 free so a magnitude sum cannot carry out.
	const unsigned ka   = msb_index(a.V);
	const unsigned kb   = msb_index(b.V);
	const int64_t  topA = a.e + static_cast<int64_t>(ka);
	const int64_t  topB = b.e + static_cast<int64_t>(kb);
	const int64_t  top  = (topA >= topB) ? topA : topB;
	const int64_t  base = top - 126;

	// Bring both terms onto the common base.  A term shifts left by
	// (its top) - base, which is at most 126 and therefore loses nothing; only a
	// term whose top is strictly below `top` can shift right.  So the truncated
	// term, when there is one, is strictly the smaller of the two in magnitude:
	// its leading bit sits below the other's, and both are positioned exactly.
	auto place = [base](const wide_value& t, bool& lost) -> u128 {
		const int64_t s = t.e - base;
		if (s >= 0) { lost = false; return shift_left(t.V, static_cast<unsigned>(s)); }
		if (-s >= 128) { lost = true; return u128{ 0ull, 0ull }; }
		const unsigned r = static_cast<unsigned>(-s);
		lost = any_low_bits(t.V, r);
		return shift_right(t.V, r);
	};
	bool lostA = false, lostB = false;
	const u128 A = place(a, lostA);
	const u128 B = place(b, lostB);

	if (a.sign == b.sign) {
		return wide_value{ add(A, B), base, a.sign, lostA || lostB };
	}

	// Magnitudes subtract.  Order them first: equal tops mean both were placed
	// exactly and a direct comparison decides, including the exactly-cancelling
	// case; unequal tops decide it outright.
	bool aLarger = true;
	if (topA == topB) {
		if (less(A, B))      aLarger = false;
		else if (less(B, A)) aLarger = true;
		else return wide_value{ u128{ 0ull, 0ull }, base, false, false };  // exact cancellation
	}
	else {
		aLarger = (topA > topB);
	}

	const u128 L       = aLarger ? A : B;
	const u128 S       = aLarger ? B : A;
	const bool inexact = aLarger ? lostB : lostA;   // only the smaller term can be truncated

	// The subtrahend's discarded residue theta lies in (0,1), so the exact
	// difference is (L - S - 1) + (1 - theta): one less than the integer
	// difference, and still inexact.
	u128 V = sub(L, S);
	if (inexact) {
		// L - S - 1 cannot underflow.  L's leading bit is at 126 and the truncated
		// term carries at most 124 significant bits below bit 125, so
		// S <= 2^126 - 4 while L >= 2^126.
		assert(!iszero(V));
		V = sub(V, make_u128(1ull));
	}
	return wide_value{ V, base, aLarger ? a.sign : b.sign, inexact };
}

// ---------------------------------------------------------------------------
// The shared tail
// ---------------------------------------------------------------------------

// Fraction width handed to encode_fraction().  Two bits wider than the widest
// trailing field any supported layout produces -- p reaches maxCharBits, which is
// nbits - 2 - rbits and therefore 61 at nbits = 64, rbits = 1 -- which is exactly
// the headroom round-to-odd needs to be equivalent to a single rounding.
inline constexpr unsigned qbits = 63;

// Normalize, round to odd at qbits, and let the codec perform the one rounding
// the layout calls for.  Pre: r.V != 0 (zero has no (c, m) and is the caller's
// business, since the codec owns no storage).
template<typename Codec>
constexpr typename Codec::encoded encode(const wide_value& r) noexcept {
	assert(!iszero(r.V));

	const unsigned k = msb_index(r.V);
	const int64_t  c = r.e + static_cast<int64_t>(k);

	// The bits below the leading one, as a qbits numerator.
	uint64_t N    = 0ull;
	bool     lost = r.inexact;
	if (k >= qbits) {
		const unsigned drop = k - qbits;
		lost = lost || any_low_bits(r.V, drop);
		N = shift_right(r.V, drop).lo & ((1ull << qbits) - 1ull);  // strip the leading one
	}
	else {
		// k < qbits < 64, so the whole value sits in the low word
		N = (r.V.lo & ((1ull << k) - 1ull)) << (qbits - k);
	}
	if (lost) N |= 1ull;   // round to odd

	return Codec::encode_fraction(c, N, qbits);
}

}}} // namespace sw::universal::takum_wide
