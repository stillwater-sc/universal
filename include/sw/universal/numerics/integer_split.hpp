#pragma once
// integer_split.hpp: a 64-bit integer as an exact sum of two doubles
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <concepts>
#include <cstdint>
#include <type_traits>
#include <universal/numerics/error_free_ops.hpp>   // two_sum, quick_two_sum, is_finite_cx

namespace sw { namespace universal {

	// The multi-double types (dd, qd, dd_cascade, td_cascade, qd_cascade) hold every 64-bit integer
	// exactly in two limbs. Their integer constructors stored double(v) alone, or formed the
	// remainder in integer arithmetic that overflows when double(v) rounds up to 2^63 or 2^64:
	// dd(2^53 + 1) was 2^53, and dd(2^64 - 1) was 2^64 (#2205).
	//
	// The two 32-bit halves are each a double, and hi * 2^32 keeps its low 32 bits zero, so
	// |hi * 2^32| >= |lo| whenever hi is nonzero and a fast two-sum joins them exactly.
	struct integer_split_limbs {
		double high;
		double low;
	};

	constexpr integer_split_limbs split_unsigned_integer(std::uint64_t v) noexcept {
		const double h = static_cast<double>(v >> 32) * 4294967296.0;   // exact: 32 bits times 2^32
		const double l = static_cast<double>(v & 0xFFFF'FFFFull);        // exact: 32 bits
		const double s = h + l;
		return { s, l - (s - h) };
	}

	constexpr integer_split_limbs split_signed_integer(std::int64_t v) noexcept {
		// the magnitude in unsigned arithmetic, which is defined for INT64_MIN as well
		const std::uint64_t m = (v < 0) ? (0ull - static_cast<std::uint64_t>(v)) : static_cast<std::uint64_t>(v);
		integer_split_limbs r = split_unsigned_integer(m);
		if (v < 0) { r.high = -r.high; r.low = -r.low; }
		return r;
	}

	// An integer wider than 64 bits (__int128 under gnu++20, where std::integral holds for it) in a
	// multi-double type Real: the magnitude is taken 64 bits at a time from the top, each chunk
	// exact through Real's 64-bit constructor, and joined by an exact multiply by 2^64 and one add
	// per chunk. Casting it to long long dropped the high bits, so dd(1) + 2^100 was 1 (#2259).
	template<typename Real, std::integral Integer>
	constexpr Real wide_integer_to_multidouble(Integer v) {
		static_assert(sizeof(Integer) > 8, "wide_integer_to_multidouble is for integers wider than 64 bits");
		using U = std::make_unsigned_t<Integer>;
		bool negative = false;
		U m = static_cast<U>(v);
		if constexpr (std::is_signed_v<Integer>) {
			if (v < 0) { negative = true; m = static_cast<U>(U(0) - m); }
		}
		constexpr int chunks = static_cast<int>(sizeof(Integer) / 8);
		Real r(static_cast<unsigned long long>(m >> (64 * (chunks - 1))));
		for (int k = chunks - 2; k >= 0; --k) {
			r = r * 18446744073709551616.0;   // 2^64, exact
			r = r + Real(static_cast<unsigned long long>(m >> (64 * k)));
		}
		return negative ? -r : r;
	}

	// A wide integer against a double-double (dd, dd_cascade). Converting the integer first rounds
	// it to 106 bits, so x = dd(0) + w compared equal to a 127-bit w and x - w was 0 (#2325), the
	// problem #2227 removed for 64-bit integers. Instead, the magnitude splits into three 43-bit
	// chunks, each an exact double, and joins hi and lo of the double-double in an exact expansion
	// (Shewchuk's grow_expansion): its sign orders the two, and it rounds once to a double-double.
	struct wide_integer_expansion {
		double e[5];   // nonoverlapping, in increasing magnitude; zeros allowed
	};

	namespace integer_split_detail {
		// grow_expansion: add the double b to the n-component expansion e, exactly, giving n + 1
		constexpr void grow(double* e, int n, double b) noexcept {
			double q = b;
			for (int i = 0; i < n; ++i) {
				double h = 0.0;
				q = two_sum(q, e[i], h);
				e[i] = h;
			}
			e[n] = q;
		}
	}

	// the exact value of hi + lo + w, or of hi + lo - w; hi and lo must be finite
	template<std::integral Integer>
	constexpr wide_integer_expansion wide_integer_sum(double hi, double lo, Integer w, bool subtract) noexcept {
		static_assert(sizeof(Integer) > 8, "wide_integer_sum is for integers wider than 64 bits");
		using U = std::make_unsigned_t<Integer>;
		bool negative = false;
		U m = static_cast<U>(w);
		if constexpr (std::is_signed_v<Integer>) {
			if (w < 0) { negative = true; m = static_cast<U>(U(0) - m); }
		}
		if (subtract) negative = !negative;
		constexpr U mask = (U(1) << 43) - 1;
		const double sgn = negative ? -1.0 : 1.0;
		wide_integer_expansion r{};
		// the chunks are already a nonoverlapping expansion, in increasing magnitude
		r.e[0] = sgn * static_cast<double>(static_cast<std::uint64_t>(m & mask));
		r.e[1] = sgn * static_cast<double>(static_cast<std::uint64_t>((m >> 43) & mask)) * 8796093022208.0;           // 2^43
		r.e[2] = sgn * static_cast<double>(static_cast<std::uint64_t>(m >> 86)) * 77371252455336267181195264.0;       // 2^86
		integer_split_detail::grow(r.e, 3, lo);
		integer_split_detail::grow(r.e, 4, hi);
		return r;
	}

	// -1, 0 or +1: the sign of the exact value of the expansion
	constexpr int expansion_sign(const wide_integer_expansion& x) noexcept {
		for (int i = 4; i >= 0; --i) {
			if (x.e[i] > 0.0) return 1;
			if (x.e[i] < 0.0) return -1;
		}
		return 0;
	}

	// the expansion as a double-double: the components summed from the smallest, so the result is
	// zero only when the exact value is, and within an ulp of the double-double otherwise
	constexpr integer_split_limbs expansion_to_pair(const wide_integer_expansion& x) noexcept {
		double hi = x.e[0], lo = 0.0;
		for (int i = 1; i < 5; ++i) {   // a double-double plus a double, as dd's operator+= does
			double err = 0.0;
			const double sum = two_sum(hi, x.e[i], err);
			hi = quick_two_sum(sum, err + lo, lo);
		}
		return { hi, lo };
	}

	// the order of hi + lo against a wide integer w: -1, 0, +1, or 2 when hi is NaN
	template<std::integral Integer>
	constexpr int wide_integer_order(double hi, double lo, Integer w) noexcept {
		if (hi != hi) return 2;
		if (!is_finite_cx(hi)) return hi > 0.0 ? 1 : -1;
		return expansion_sign(wide_integer_sum(hi, lo, w, true));
	}

}} // namespace sw::universal
