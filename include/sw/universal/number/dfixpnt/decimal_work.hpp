#pragma once
// decimal_work.hpp: exact unsigned decimal integers for dfixpnt's conversions and native operands
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A dmag<L> is an unsigned integer of at most L decimal digits, one digit a byte, least significant
// first. Its operations are exact: products and quotients by powers of two run in chunks of 28 bits,
// long division by repeated subtraction of a divisor of any width. A result past L digits keeps its
// low L digits, which is the Modulo wrap, and sets `lost`. dfixpnt sizes L so that nothing is lost.
#include <array>
#include <cstdint>
#include <type_traits>

namespace sw { namespace universal {

// the native operands of dfixpnt's mixed arithmetic (native_arithmetic.hpp, #2370)
template<typename Native>
concept dfixpnt_native_operand = std::is_integral_v<Native> || std::is_same_v<Native, float> || std::is_same_v<Native, double> ||
	std::is_same_v<Native, long double> || (std::is_enum_v<Native> && std::is_convertible_v<Native, int>);

namespace dfixpnt_detail {

template<unsigned L>
struct dmag {
	std::array<std::uint8_t, L> d{};   // least significant digit first
	unsigned n = 0;                    // the number of digits up to the highest nonzero one; 0 is zero
	bool lost = false;                 // a digit was carried out past L

	constexpr bool iszero() const { return n == 0; }
	constexpr void normalize() { while (n > 0 && d[n - 1] == 0) --n; }
	constexpr unsigned digit(unsigned i) const { return i < L ? d[i] : 0u; }

	static constexpr dmag from_u64(std::uint64_t v) {
		dmag r;
		for (unsigned i = 0; i < L && v != 0; ++i) { r.d[i] = static_cast<std::uint8_t>(v % 10u); v /= 10u; r.n = i + 1; }
		if (v != 0) r.lost = true;
		return r;
	}
	template<unsigned K>
	static constexpr dmag from(const dmag<K>& a) {
		dmag r;
		for (unsigned i = 0; i < K && i < a.n; ++i) {
			if (i < L) r.d[i] = a.d[i];
			else if (a.d[i] != 0) r.lost = true;
		}
		r.n = (a.n < L) ? a.n : L;
		r.lost = r.lost || a.lost;
		r.normalize();
		return r;
	}

	// this * 10^k
	constexpr void shift10(unsigned k) {
		if (n == 0 || k == 0) return;
		for (unsigned i = n; i-- > 0;) {
			if (i + k < L) d[i + k] = d[i];
			else if (d[i] != 0) lost = true;
		}
		for (unsigned i = 0; i < k && i < L; ++i) d[i] = 0;
		n = (n + k < L) ? n + k : L;
		normalize();
	}
	// floor(this / 10^k); sticky when a nonzero digit is dropped
	constexpr void drop10(unsigned k, bool& sticky) {
		if (k == 0) return;
		for (unsigned i = 0; i < k && i < n; ++i) if (d[i] != 0) sticky = true;
		for (unsigned i = 0; i < n; ++i) d[i] = (i + k < n) ? d[i + k] : 0;
		n = (n > k) ? n - k : 0;
	}
	// this * m, for m < 2^32
	constexpr void mul_small(std::uint64_t m) {
		std::uint64_t carry = 0;
		for (unsigned i = 0; i < n; ++i) {
			const std::uint64_t v = static_cast<std::uint64_t>(d[i]) * m + carry;
			d[i] = static_cast<std::uint8_t>(v % 10u);
			carry = v / 10u;
		}
		for (unsigned i = n; carry != 0; ++i) {
			if (i >= L) { lost = true; break; }
			d[i] = static_cast<std::uint8_t>(carry % 10u);
			carry /= 10u;
			n = i + 1;
		}
		normalize();
	}
	// this * 2^k
	constexpr void mul_pow2(unsigned k) {
		while (k > 0 && n > 0) {
			const unsigned c = k < 28u ? k : 28u;
			mul_small(std::uint64_t(1) << c);
			k -= c;
		}
	}
	// floor(this / 2^k); sticky when a nonzero bit is dropped
	constexpr void div_pow2(unsigned k, bool& sticky) {
		while (k > 0 && n > 0) {
			const unsigned c = k < 28u ? k : 28u;
			const std::uint64_t mask = (std::uint64_t(1) << c) - 1u;
			std::uint64_t rem = 0;
			for (unsigned i = n; i-- > 0;) {
				const std::uint64_t v = rem * 10u + d[i];
				d[i] = static_cast<std::uint8_t>(v >> c);
				rem = v & mask;
			}
			if (rem != 0) sticky = true;
			normalize();
			k -= c;
		}
	}
	template<unsigned K>
	constexpr void add(const dmag<K>& b) {
		unsigned carry = 0;
		const unsigned top = n > b.n ? n : b.n;
		unsigned i = 0;
		for (; i < top || carry != 0; ++i) {
			if (i >= L) { lost = true; break; }
			const unsigned v = d[i] + b.digit(i) + carry;
			d[i] = static_cast<std::uint8_t>(v % 10u);
			carry = v / 10u;
		}
		n = i < L ? i : L;
		lost = lost || b.lost;
		normalize();
	}
	// this - b, for this >= b
	template<unsigned K>
	constexpr void sub(const dmag<K>& b) {
		int borrow = 0;
		for (unsigned i = 0; i < n; ++i) {
			int v = static_cast<int>(d[i]) - static_cast<int>(b.digit(i)) - borrow;
			borrow = v < 0 ? 1 : 0;
			if (v < 0) v += 10;
			d[i] = static_cast<std::uint8_t>(v);
		}
		normalize();
	}
	// this - 1, for this >= 1
	constexpr void decrement() {
		for (unsigned i = 0; i < n; ++i) {
			if (d[i] != 0) { --d[i]; break; }
			d[i] = 9;
		}
		normalize();
	}
	// this + 1
	constexpr void increment() {
		for (unsigned i = 0; ; ++i) {
			if (i >= L) { lost = true; break; }
			if (d[i] < 9u) { ++d[i]; if (i + 1 > n) n = i + 1; break; }
			d[i] = 0;
		}
		normalize();
	}
};

// -1, 0, 1 as a <, ==, > b
template<unsigned La, unsigned Lb>
constexpr int compare(const dmag<La>& a, const dmag<Lb>& b) {
	if (a.n != b.n) return a.n < b.n ? -1 : 1;
	for (unsigned i = a.n; i-- > 0;) {
		if (a.d[i] != b.d[i]) return a.d[i] < b.d[i] ? -1 : 1;
	}
	return 0;
}

// a * b, schoolbook
template<unsigned L, unsigned La, unsigned Lb>
constexpr dmag<L> multiply(const dmag<La>& a, const dmag<Lb>& b) {
	dmag<L> r;
	if (a.n == 0 || b.n == 0) return r;
	for (unsigned i = 0; i < a.n; ++i) {
		if (a.d[i] == 0) continue;
		unsigned carry = 0;
		unsigned j = 0;
		for (; j < b.n || carry != 0; ++j) {
			const unsigned k = i + j;
			if (k >= L) { if (carry != 0 || (j < b.n && b.d[j] != 0)) r.lost = true; break; }
			const unsigned v = r.d[k] + static_cast<unsigned>(a.d[i]) * b.digit(j) + carry;
			r.d[k] = static_cast<std::uint8_t>(v % 10u);
			carry = v / 10u;
		}
	}
	r.n = (a.n + b.n < L) ? a.n + b.n : L;
	r.lost = r.lost || a.lost || b.lost;
	r.normalize();
	return r;
}

// floor(a / b) and the remainder, for b != 0: one quotient digit at a time, each by at most nine
// subtractions of b from a remainder below 10 b
template<unsigned L, unsigned Lb>
constexpr dmag<L> divide(const dmag<L>& a, const dmag<Lb>& b, dmag<Lb + 1>& rem) {
	dmag<L> q;
	rem = dmag<Lb + 1>{};
	for (unsigned i = a.n; i-- > 0;) {
		rem.shift10(1);
		rem.d[0] = a.d[i];
		if (rem.n == 0 && a.d[i] != 0) rem.n = 1;
		unsigned qd = 0;
		while (compare(rem, b) >= 0) { rem.sub(b); ++qd; }
		q.d[i] = static_cast<std::uint8_t>(qd);
		if (qd != 0 && q.n == 0) q.n = i + 1;
	}
	q.lost = a.lost;
	return q;
}

// round(F / 10), half away from zero: the digit dropped decides, a fraction of 1/2 or more is a digit
// of 5 or more
template<unsigned L>
constexpr void round_tenth(dmag<L>& f) {
	const bool up = f.digit(0) >= 5u;
	bool sticky = false;
	f.drop10(1, sticky);
	if (up) f.increment();
}

}}} // namespace sw::universal::dfixpnt_detail
