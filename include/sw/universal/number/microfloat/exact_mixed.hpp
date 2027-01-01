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
