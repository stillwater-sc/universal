#pragma once
// exact_mixed.hpp: exact microfloat arithmetic and comparison with double and integer operands
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A microfloat, a double and an integer are all dyadic: s m 2^e with an integer m below 2^64. The sum,
// product and quotient of two of them is formed here with every bit below the 53rd folded into a sticky
// bit, and handed back as a double rounded to odd. The microfloat's conversion from double rounds to odd
// again into float and then to nearest, even, into the format; round-to-odd at 53 bits and then at 24
// bits, both at least two bits past any microfloat significand, is the exact result rounded once. A
// plain double operation rounds to nearest first: e4m3fn(1) + (0.0625 + 2^-40) landed on the tie at
// 1.0625 and went to 1.0, not 1.125 (#2371). Comparisons are exact in the same representation.
#include <cstdint>
#include <limits>
#include <universal/utility/bit_cast.hpp>

namespace sw { namespace universal { namespace microfloat_detail {

	// s m 2^e; m == 0 is zero
	struct dyadic {
		bool negative = false;
		std::uint64_t m = 0;
		int e = 0;
	};

	// a finite double, exactly
	inline constexpr dyadic dyadic_of(double x) noexcept {
		const std::uint64_t bits = sw::bit_cast<std::uint64_t>(x);
		dyadic d;
		d.negative = (bits >> 63) != 0u;
		const unsigned field = static_cast<unsigned>((bits >> 52) & 0x7FFu);
		const std::uint64_t frac = bits & ((1ull << 52) - 1u);
		if (field == 0u) { d.m = frac; d.e = -1074; }
		else { d.m = frac | (1ull << 52); d.e = static_cast<int>(field) - 1075; }
		return d;
	}

	template<typename Integer>
	inline constexpr dyadic dyadic_of_integer(Integer x) noexcept {
		if constexpr (std::is_enum_v<Integer>) {              // an unscoped enum: its underlying value
			return dyadic_of_integer(static_cast<std::underlying_type_t<Integer>>(x));
		}
		dyadic d;
		if constexpr (std::is_signed_v<Integer>) {
			const long long v = static_cast<long long>(x);
			d.negative = v < 0;
			d.m = d.negative ? (0ull - static_cast<std::uint64_t>(v)) : static_cast<std::uint64_t>(v);
		}
		else {
			d.m = static_cast<std::uint64_t>(x);
		}
		return d;
	}

	inline constexpr unsigned bitlength(std::uint64_t v) noexcept {
		unsigned b = 0;
		for (; v != 0u; v >>= 1) ++b;
		return b;
	}

	// m shifted so that its leading bit is at position top, the exponent following
	inline constexpr dyadic normalized(dyadic d, unsigned top) noexcept {
		const unsigned b = bitlength(d.m);
		if (b == 0u) return d;
		if (b - 1u < top) { d.m <<= (top - (b - 1u)); d.e -= static_cast<int>(top - (b - 1u)); }
		return d;                                             // only ever shifts up: nothing is lost
	}

	// s m 2^e, with sticky standing for nonzero bits below m, as a double rounded to odd. Beyond
	// double's range the value is clamped to the largest finite double, which every microfloat
	// overflows on, and far below it to 2^-1000, which every microfloat rounds to zero; the sign stays.
	inline constexpr double odd_double(bool negative, std::uint64_t m, int e, bool sticky) noexcept {
		if (m == 0u) return negative ? -0.0 : 0.0;          // only with sticky == false
		const dyadic d = normalized(dyadic{ negative, m, e }, 63u);
		std::uint64_t q = d.m >> 11;                          // 53 bits
		if ((d.m & 0x7FFu) != 0u || sticky) q |= 1u;          // round to odd
		const int E = d.e + 63;                               // the leading bit's exponent
		const std::uint64_t sign = negative ? (1ull << 63) : 0u;
		if (E > 1023) return sw::bit_cast<double>(sign | 0x7FEFFFFFFFFFFFFFull);
		if (E < -1000) return sw::bit_cast<double>(sign | (static_cast<std::uint64_t>(1023 - 1000) << 52));
		return sw::bit_cast<double>(sign | (static_cast<std::uint64_t>(E + 1023) << 52) | (q & ((1ull << 52) - 1u)));
	}

	// 128-bit unsigned, for the alignment of a sum and the remainder of a quotient
	struct u128 { std::uint64_t hi = 0, lo = 0; };
	inline constexpr bool ge(u128 a, u128 b) noexcept { return a.hi != b.hi ? a.hi > b.hi : a.lo >= b.lo; }
	inline constexpr u128 add(u128 a, u128 b) noexcept {
		u128 r{ a.hi + b.hi, a.lo + b.lo };
		if (r.lo < a.lo) ++r.hi;
		return r;
	}
	inline constexpr u128 sub(u128 a, u128 b) noexcept {   // a >= b
		u128 r{ a.hi - b.hi, a.lo - b.lo };
		if (a.lo < b.lo) --r.hi;
		return r;
	}
	// v >> k, with the bits shifted out jammed into the last bit
	inline constexpr u128 shr_jam(u128 v, unsigned k) noexcept {
		if (k == 0u) return v;
		if (k >= 128u) return u128{ 0u, (v.hi | v.lo) != 0u ? 1u : 0u };
		bool lost = false;
		u128 r;
		if (k >= 64u) {
			lost = v.lo != 0u || (k > 64u && (v.hi & ((1ull << (k - 64u)) - 1u)) != 0u);
			r = u128{ 0u, (k == 64u) ? v.hi : (v.hi >> (k - 64u)) };
		}
		else {
			lost = (v.lo & ((1ull << k) - 1u)) != 0u;
			r = u128{ v.hi >> k, (v.lo >> k) | (v.hi << (64u - k)) };
		}
		if (lost) r.lo |= 1u;
		return r;
	}
	// s (v 2^e) as a double rounded to odd, for a 128-bit v
	inline constexpr double odd_double128(bool negative, u128 v, int e) noexcept {
		if (v.hi == 0u) return odd_double(negative, v.lo, e, false);
		const unsigned shift = bitlength(v.hi);               // keep the top 64 bits
		const u128 t = shr_jam(v, shift);
		return odd_double(negative, t.lo, e + static_cast<int>(shift), false);
	}

	// a + b, for nonzero a and b: each significand fits 64 bits; the larger is placed with its leading
	// bit at 125, where it loses nothing, and the smaller is shifted to it, its bits past the 128-bit
	// window jammed into the last bit, 61 bits below the larger's leading bit
	inline constexpr double add_odd(dyadic a, dyadic b) noexcept {
		a = normalized(a, 63u);
		b = normalized(b, 63u);
		if (a.e < b.e || (a.e == b.e && a.m < b.m)) { const dyadic t = a; a = b; b = t; }   // |a| >= |b|
		const unsigned d = static_cast<unsigned>(a.e - b.e);
		const u128 A{ a.m >> 2, a.m << 62 };                  // leading bit at 125
		const u128 B = shr_jam(u128{ b.m >> 2, b.m << 62 }, d);
		const int e = a.e - 62;
		if (a.negative == b.negative) return odd_double128(a.negative, add(A, B), e);
		const u128 D = sub(A, B);
		if (D.hi == 0u && D.lo == 0u) return 0.0;             // exact cancellation: +0
		return odd_double128(a.negative, D, e);
	}

	// a * b, for nonzero a and b
	inline constexpr double mul_odd(dyadic a, dyadic b) noexcept {
		const std::uint64_t a0 = a.m & 0xFFFFFFFFull, a1 = a.m >> 32, b0 = b.m & 0xFFFFFFFFull, b1 = b.m >> 32;
		const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
		const std::uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFull) + (p10 & 0xFFFFFFFFull);
		const std::uint64_t hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
		const std::uint64_t lo = (mid << 32) | (p00 & 0xFFFFFFFFull);
		const bool negative = a.negative != b.negative;
		int e = a.e + b.e;
		if (hi == 0u) return odd_double(negative, lo, e, false);
		const unsigned shift = bitlength(hi);                 // 1..64: keep the top 64 bits
		const std::uint64_t m = (shift == 64u) ? hi : ((hi << (64u - shift)) | (lo >> shift));
		const bool sticky = (shift == 64u) ? (lo != 0u) : ((lo & ((1ull << shift) - 1u)) != 0u);
		e += static_cast<int>(shift);
		return odd_double(negative, m, e, sticky);
	}

	// a / b, for nonzero a and b: 64 quotient bits by long division, the remainder as the sticky bit
	inline constexpr double div_odd(dyadic a, dyadic b) noexcept {
		a = normalized(a, 63u);
		b = normalized(b, 63u);
		const u128 B{ 0u, b.m };
		u128 r{ 0u, a.m };                                    // r < 2 b: a / b in (1/2, 2)
		std::uint64_t q = 0;
		for (unsigned i = 0; i < 64u; ++i) {
			q <<= 1;
			if (ge(r, B)) { r = sub(r, B); q |= 1u; }
			r = u128{ (r.hi << 1) | (r.lo >> 63), r.lo << 1 };
		}
		return odd_double(a.negative != b.negative, q, a.e - b.e - 63, (r.hi | r.lo) != 0u);
	}

	// -1, 0, 1 as a <, ==, > b, for finite a and b
	inline constexpr int compare(dyadic a, dyadic b) noexcept {
		const bool az = a.m == 0u, bz = b.m == 0u;
		if (az && bz) return 0;
		const bool an = a.negative && !az, bn = b.negative && !bz;
		if (an != bn) return an ? -1 : 1;
		int mag = 0;                                          // |a| against |b|
		if (az) mag = -1;
		else if (bz) mag = 1;
		else {
			a = normalized(a, 63u);
			b = normalized(b, 63u);
			if (a.e != b.e) mag = (a.e < b.e) ? -1 : 1;
			else if (a.m != b.m) mag = (a.m < b.m) ? -1 : 1;
		}
		return an ? -mag : mag;
	}

	// ---------------------------------------------------------------------------------------------
	// long double operands (#2371 review). A long double has up to 113 bits (binary128), past the
	// 64 of a dyadic, and the bits past 64 matter: 2 - (2 + 2^-111) is -2^-111, which a sticky bit
	// at 2^-62 would round to -minpos. So a long double is held in 128 bits, and the operations with
	// it are carried out there, one operand being a microfloat value, which has at most 8 bits.
	//
	// IBM double-double (106 digits, ppc64le) is hi + lo, two doubles, and lo can lie thousands of bits
	// below hi. When hi + lo does not fit 113 bits, hi is held and lo is an infinitesimal of lo's sign:
	// an exact result moves by it toward its sign. That decides as lo would: op(x, hi), x a microfloat
	// value and hi a double, misses a microfloat boundary, if it misses, by at least 2^-61 of itself,
	// and lo is below 2^-112 of hi.

	// s m 2^e + tail e, e an infinitesimal of the sign of tail
	struct wide {
		bool negative = false;
		u128 m{};
		int e = 0;
		int tail = 0;
	};

	inline constexpr unsigned bitlength128(u128 v) noexcept { return v.hi != 0u ? 64u + bitlength(v.hi) : bitlength(v.lo); }
	inline constexpr u128 shl128(u128 v, unsigned k) noexcept {   // k < 128, no bit shifted out
		if (k == 0u) return v;
		if (k >= 64u) return u128{ v.lo << (k - 64u), 0u };
		return u128{ (v.hi << k) | (v.lo >> (64u - k)), v.lo << k };
	}
	inline constexpr bool is_zero(u128 v) noexcept { return v.hi == 0u && v.lo == 0u; }
	inline constexpr wide normalized128(wide w, unsigned top) noexcept {
		const unsigned b = bitlength128(w.m);
		if (b != 0u && b - 1u < top) { w.m = shl128(w.m, top - (b - 1u)); w.e -= static_cast<int>(top - (b - 1u)); }
		return w;                                             // only ever shifts up
	}
	inline constexpr wide wide_of(dyadic d) noexcept { return wide{ d.negative, u128{ 0u, d.m }, d.e, 0 }; }

	// a finite IEEE long double (binary64, x87 extended, binary128): exact, in 113 bits. The scaling by
	// powers of two is exact, and its exponent, past double's, fits the int.
	inline constexpr wide wide_of_ieee_long_double(long double v) noexcept {
		wide w;
		if (v == 0.0L) return w;
		w.negative = v < 0.0L;
		long double a = w.negative ? -v : v;
		int e = 0;
		while (a < 1.0L)       { a *= 0x1p64L;  e -= 64; }
		while (a >= 0x1p176L)  { a *= 0x1p-64L; e += 64; }
		while (a >= 0x1p113L)  { a *= 0.5L;     ++e; }
		while (a < 0x1p112L)   { a *= 2.0L;     --e; }
		// a in [2^112, 2^113) is an integer, at most 113 bits: its two halves are exact
		const std::uint64_t hi = static_cast<std::uint64_t>(a * 0x1p-64L);
		const long double rest = a - static_cast<long double>(hi) * 0x1p64L;
		w.m = u128{ hi, static_cast<std::uint64_t>(rest) };
		w.e = e;
		return w;
	}

	// trailing zeros moved into the exponent
	inline constexpr wide stripped(wide w) noexcept {
		if (is_zero(w.m)) return w;
		while ((w.m.lo & 1u) == 0u) { w.m = shr_jam(w.m, 1u); ++w.e; }
		return w;
	}
	// a finite double-double hi + lo, exactly when it fits 113 bits, else hi and lo's sign as the tail
	inline constexpr wide wide_of_double_pair(double hi, double lo) noexcept {
		wide h = wide_of(dyadic_of(hi));
		if (hi == 0.0 || lo == 0.0) return h;
		wide l = wide_of(dyadic_of(lo));
		h = normalized128(h, 112u);                           // hi's 53 bits at the top of 113
		l = stripped(l);                                      // lo's last nonzero bit at 2^l.e
		if (l.e < h.e) {                                      // lo's bits reach below the 113-bit window
			h.tail = (lo < 0.0) ? -1 : 1;
			return h;
		}
		const u128 L = shl128(l.m, static_cast<unsigned>(l.e - h.e));   // |lo| <= ulp(hi) / 2: fits
		h.m = (h.negative == l.negative) ? add(h.m, L) : sub(h.m, L);
		return h;
	}

	template<typename LongDouble = long double>
	inline constexpr wide wide_of_long_double(LongDouble v) noexcept {
		if constexpr (std::numeric_limits<LongDouble>::digits == 106) {   // IBM double-double
			const double hi = static_cast<double>(v);
			return wide_of_double_pair(hi, static_cast<double>(v - static_cast<LongDouble>(hi)));
		}
		else {
			return wide_of_ieee_long_double(v);
		}
	}

	// an exact or jammed result, before its rounding to odd: s m 2^e, sticky for bits lost below m
	struct wide_result {
		bool negative = false;
		u128 m{};
		int e = 0;
		bool sticky = false;
	};

	// v >> k with the bits shifted out jammed into the last bit, and whether any was nonzero
	inline constexpr u128 shr_lost(u128 v, unsigned k, bool& lost) noexcept {
		if (k == 0u) lost = false;
		else if (k >= 128u) lost = !is_zero(v);
		else if (k >= 64u) lost = v.lo != 0u || (k > 64u && (v.hi & ((1ull << (k - 64u)) - 1u)) != 0u);
		else lost = (v.lo & ((1ull << k) - 1u)) != 0u;
		return shr_jam(v, k);
	}

	// a + b: both placed with their leading bit at 125 at most, the smaller shifted to the larger
	inline constexpr wide_result add_wide(wide a, wide b) noexcept {
		a = normalized128(a, 125u);
		b = normalized128(b, 125u);
		if (a.e < b.e || (a.e == b.e && !ge(a.m, b.m))) { const wide t = a; a = b; b = t; }   // |a| >= |b|
		const unsigned d = static_cast<unsigned>(a.e - b.e);
		bool lost = false;
		const u128 B = (d == 0u) ? b.m : shr_lost(b.m, d, lost);
		wide_result r{ a.negative, {}, a.e, lost };
		r.m = (a.negative == b.negative) ? add(a.m, B) : sub(a.m, B);
		return r;
	}

	inline constexpr u128 mul64(std::uint64_t a, std::uint64_t b) noexcept {
		const std::uint64_t a0 = a & 0xFFFFFFFFull, a1 = a >> 32, b0 = b & 0xFFFFFFFFull, b1 = b >> 32;
		const std::uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
		const std::uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFull) + (p10 & 0xFFFFFFFFull);
		return u128{ p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32), (mid << 32) | (p00 & 0xFFFFFFFFull) };
	}
	// a * b: exact when the significands fit 125 bits together (a microfloat value's 8 and a long
	// double's 113 do), else the longer is shortened first, its lost bits the sticky bit
	inline constexpr wide_result mul_wide(wide a, wide b) noexcept {
		a = stripped(a);
		b = stripped(b);
		if (bitlength128(a.m) > bitlength128(b.m)) { const wide t = a; a = b; b = t; }   // a the shorter
		bool lost = false, lostA = false;
		if (bitlength128(a.m) > 62u) {                        // not with a microfloat value: a to 62 bits
			const unsigned k = bitlength128(a.m) - 62u;
			a.m = shr_lost(a.m, k, lostA);
			a.e += static_cast<int>(k);
		}
		const unsigned total = bitlength128(a.m) + bitlength128(b.m);
		if (total > 125u) {
			const unsigned k = total - 125u;
			b.m = shr_lost(b.m, k, lost);
			b.e += static_cast<int>(k);
		}
		lost = lost || lostA;
		const u128 lo = mul64(b.m.lo, a.m.lo), hi = mul64(b.m.hi, a.m.lo);   // a fits 64 bits now
		return wide_result{ a.negative != b.negative, u128{ lo.hi + hi.lo, lo.lo }, a.e + b.e, lost };
	}

	// a / b: 64 quotient bits by long division, the remainder as the sticky bit
	inline constexpr wide_result div_wide(wide a, wide b) noexcept {
		a = normalized128(a, 125u);
		b = normalized128(b, 125u);
		u128 r = a.m;                                         // r < 2 b: a / b in (1/2, 2)
		std::uint64_t q = 0;
		for (unsigned i = 0; i < 64u; ++i) {
			q <<= 1;
			if (ge(r, b.m)) { r = sub(r, b.m); q |= 1u; }
			r = shl128(r, 1u);                                // r < b < 2^126: no bit shifted out
		}
		return wide_result{ a.negative != b.negative, u128{ 0u, q }, a.e - b.e - 63, !is_zero(r) };
	}

	// the result rounded to odd, moved first by an infinitesimal of the sign of dir when it is exact
	inline constexpr double finish(wide_result r, int dir) noexcept {
		if (is_zero(r.m)) {                                   // exact cancellation
			if (dir == 0) return 0.0;
			return odd_double(dir < 0, 1u, -1100, false);     // +-2^-1000: every microfloat's +-0
		}
		if (r.sticky) { r.m.lo |= 1u; return odd_double128(r.negative, r.m, r.e); }
		if (dir != 0) {
			// the leading bit at 125: one unit in the last place there is far below every rounding
			const unsigned b = bitlength128(r.m);
			if (b > 126u) {
				bool lost = false;
				r.m = shr_lost(r.m, b - 126u, lost);
				r.e += static_cast<int>(b - 126u);
				if (lost) { r.m.lo |= 1u; return odd_double128(r.negative, r.m, r.e); }
			}
			else {
				r.m = shl128(r.m, 126u - b);
				r.e -= static_cast<int>(126u - b);
			}
			const bool away = (dir > 0) != r.negative;        // the infinitesimal grows |r|
			if (!away) r.m = sub(r.m, u128{ 0u, 1u });
			r.m.lo |= 1u;
		}
		return odd_double128(r.negative, r.m, r.e);
	}

	// -1, 0, 1 as a <, ==, > b, for finite a and b
	inline constexpr int compare_wide(wide a, wide b) noexcept {
		const bool az = is_zero(a.m), bz = is_zero(b.m);
		int c = 0;
		if (az && bz) c = 0;
		else {
			const bool an = a.negative && !az, bn = b.negative && !bz;
			if (an != bn) return an ? -1 : 1;
			int mag = 0;
			if (az) mag = -1;
			else if (bz) mag = 1;
			else {
				a = normalized128(a, 125u);
				b = normalized128(b, 125u);
				if (a.e != b.e) mag = (a.e < b.e) ? -1 : 1;
				else if (!(a.m.hi == b.m.hi && a.m.lo == b.m.lo)) mag = ge(a.m, b.m) ? 1 : -1;
			}
			c = an ? -mag : mag;
		}
		if (c != 0) return c;
		const int t = a.tail - b.tail;                        // equal heads: the tails decide
		return (t > 0) ? 1 : (t < 0 ? -1 : 0);
	}

	inline constexpr int sign_of(const wide& w) noexcept { return w.negative ? -1 : 1; }

	// x op y, each given as a double (for NaN, inf and zero, and their signs) and as a wide (for a
	// finite value); a finite long double's double is its sign, +-1, since it can lie past double's range
	inline constexpr double exact_op_wide(char op, double x, const wide& wx, double y, const wide& wy) noexcept {
		auto nonfinite = [](double v) { return v != v || v == std::numeric_limits<double>::infinity() || v == -std::numeric_limits<double>::infinity(); };
		const bool xz = is_zero(wx.m) && wx.tail == 0, yz = is_zero(wy.m) && wy.tail == 0;
		if (!nonfinite(x) && !nonfinite(y) && (op == '+' || op == '-') && (xz != yz)) {
			// one zero: the other operand, exactly
			if (!xz) return finish(wide_result{ wx.negative, wx.m, wx.e, false }, wx.tail);
			const bool flip = (op == '-');
			return finish(wide_result{ flip != wy.negative, wy.m, wy.e, false }, flip ? -wy.tail : wy.tail);
		}
		if (nonfinite(x) || nonfinite(y) || xz || yz) {
			switch (op) {
			case '+': return x + y;
			case '-': return x - y;
			case '*': return x * y;
			default:  return x / y;
			}
		}
		switch (op) {
		case '+': return finish(add_wide(wx, wy), wx.tail + wy.tail);
		case '-': { wide ny = wy; ny.negative = !ny.negative; ny.tail = -wy.tail; return finish(add_wide(wx, ny), wx.tail + ny.tail); }
		case '*': return finish(mul_wide(wx, wy), wx.tail * sign_of(wy) + wy.tail * sign_of(wx));
		default:  return finish(div_wide(wx, wy), wx.tail * sign_of(wy) - wy.tail * sign_of(wx));
		}
	}

	// x op y as a double rounded to odd; a NaN, an infinity or a zero operand takes the double
	// operation, which is exact for them
	inline constexpr double exact_op(char op, double x, const dyadic& dx, double y, const dyadic& dy) noexcept {
		const bool special = (x != x) || (y != y) || dx.m == 0u || dy.m == 0u ||
			x == std::numeric_limits<double>::infinity() || x == -std::numeric_limits<double>::infinity() ||
			y == std::numeric_limits<double>::infinity() || y == -std::numeric_limits<double>::infinity();
		const bool nonfinite = (x != x) || (y != y) ||
			x == std::numeric_limits<double>::infinity() || x == -std::numeric_limits<double>::infinity() ||
			y == std::numeric_limits<double>::infinity() || y == -std::numeric_limits<double>::infinity();
		if (!nonfinite && (op == '+' || op == '-') && ((dx.m == 0u) != (dy.m == 0u))) {
			// one zero: the other operand, exactly (a wide integer is not exact in its double)
			if (dx.m != 0u) return odd_double(dx.negative, dx.m, dx.e, false);
			return odd_double((op == '-') != dy.negative, dy.m, dy.e, false);
		}
		if (special) {
			switch (op) {
			case '+': return x + y;
			case '-': return x - y;
			case '*': return x * y;
			default:  return x / y;
			}
		}
		switch (op) {
		case '+': return add_odd(dx, dy);
		case '-': { dyadic ny = dy; ny.negative = !ny.negative; return add_odd(dx, ny); }
		case '*': return mul_odd(dx, dy);
		default:  return div_odd(dx, dy);
		}
	}

}}} // namespace sw::universal::microfloat_detail
