#pragma once
// exact_intermediate.hpp: mixed-type arithmetic and comparison in a blocktriple intermediate (#2209)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The mixed-type operators (mixed_arithmetic.hpp) compute an operation between two different Universal
// types in double when double holds both values, and otherwise converted both operands to the promoted
// type first. That conversion rounds, or truncates, one operand before the operation rounds again:
// integer<1100>(2) * fixpnt<32,16>(0.5) gave 0, because the promoted integer truncated 0.5 to 0.
//
// blocktriple is the library's unrounded (sign, scale, significand) intermediate, the one every
// cfloat and posit operator runs through. Here both operands are normalized exactly into one
// blocktriple layout wide enough for either (the ADD, MUL or DIV layout of the wider significand),
// the operation runs unrounded, as in each type's own operator, and the result is rounded once into
// the result type:
//   - + - * keep every bit (ADD keeps a sticky bit past the guard bits, which rounds correctly);
//   - / keeps 3 fbits + 4 quotient bits, enough to round correctly to the wider significand;
//   - cfloat and posit round through their own convert(blocktriple, T);
//   - integer truncates toward zero and saturates, the rule integer(double) follows (#2104, #2131).
//
// A source is a type with an exact normalize() to a REP blocktriple: cfloat, posit, integer and
// fixpnt. lns is not: its value 2^(m / 2^rbits) is not a binary fraction, and its normalize goes
// through double. An lns compares in the exponent domain instead (lns_compare below).

#include <cstddef>
#include <cstdint>
#include <array>
#include <compare>
#include <limits>
#include <type_traits>
#include <utility>
#include <universal/internal/blocktriple/blocktriple.hpp>
#include <universal/number/integer/integer_fwd.hpp>
#include <universal/number/fixpnt/fixpnt_fwd.hpp>
#include <universal/number/lns/lns_fwd.hpp>

namespace sw { namespace universal {

template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating> class cfloat;
template<unsigned nbits, unsigned es, typename bt> class posit;

namespace detail {

	// a type that normalizes exactly into a REP blocktriple: its significand width and block type
	template<typename T> struct triple_source : std::false_type {};
	template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
	struct triple_source<cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>> : std::true_type {
		static constexpr unsigned fbits = cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>::fbits;
		using block_type = bt;
	};
	template<unsigned nbits, unsigned es, typename bt>
	struct triple_source<posit<nbits, es, bt>> : std::true_type {
		static constexpr unsigned fbits = posit<nbits, es, bt>::fbits;
		using block_type = bt;
	};
	// integer: normalize() takes the magnitude's msb as the hidden bit, with nbits - 1 fraction bits
	template<unsigned nbits, typename bt, IntegerNumberType NumberType>
		requires (nbits >= 2)
	struct triple_source<integer<nbits, bt, NumberType>> : std::true_type {
		static constexpr unsigned fbits = nbits - 1;
		using block_type = bt;
	};
	// fixpnt: the magnitude has at most nbits significant bits, so nbits - 1 fraction bits hold it
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
		requires (nbits >= 2)
	struct triple_source<fixpnt<nbits, rbits, arithmetic, bt>> : std::true_type {
		static constexpr unsigned fbits = nbits - 1;
		using block_type = bt;
	};
	template<typename T>
	inline constexpr bool triple_source_v = triple_source<T>::value;

	template<typename T> struct is_integer_type : std::false_type {};
	template<unsigned nbits, typename bt, IntegerNumberType NumberType>
	struct is_integer_type<integer<nbits, bt, NumberType>> : std::true_type {};

	template<typename T> struct is_cfloat_family : std::false_type {};
	template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
	struct is_cfloat_family<cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>> : std::true_type {};

	template<typename T> struct is_posit_or_cfloat : std::false_type {};
	template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
	struct is_posit_or_cfloat<cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>> : std::true_type {};
	template<unsigned nbits, unsigned es, typename bt>
	struct is_posit_or_cfloat<posit<nbits, es, bt>> : std::true_type {};

	// a result type the intermediate can round into, once. A cfloat with one fraction bit rounds at its own
	// fbits in convert() and needs the hand-over universal_cast gives it (cast_via_blocktriple); it keeps
	// the promoted type here.
	template<typename R>
	constexpr bool triple_target() {
		if constexpr (!triple_source_v<R>) return false;
		else if constexpr (is_integer_type<R>::value) return true;
		else if constexpr (is_cfloat_family<R>::value) return R::fbits >= 2u;
		else return is_posit_or_cfloat<R>::value;
	}
	template<typename R>
	inline constexpr bool triple_target_v = triple_target<R>();

	// a finite, nonzero value: the intermediate takes only those; zeros, infinities and NaN keep the
	// types' own rules, through the promoted type
	template<typename T>
	constexpr bool is_regular(const T& v) noexcept {
		if (v.iszero()) return false;
		if constexpr (requires { v.isnar(); }) { if (v.isnar()) return false; }
		if constexpr (requires { v.isnan(); }) { if (v.isnan()) return false; }
		if constexpr (requires { v.isinf(); }) { if (v.isinf()) return false; }
		return true;
	}

	// v (regular) into the input layout of a blocktriple<F, op, bt>: the hidden bit at F plus the op's
	// input shift, as cfloat's normalizeAddition/Multiplication/Division place it
	template<BlockTripleOperator op, unsigned F, typename bt, typename T>
	constexpr void load_triple(const T& v, blocktriple<F, op, bt>& t) {
		constexpr unsigned Fv = triple_source<T>::fbits;
		static_assert(Fv <= F, "load_triple: the layout must be at least as wide as the source");
		blocktriple<Fv, BlockTripleOperator::REP, typename triple_source<T>::block_type> r;
		v.normalize(r);
		using Layout = blocktriple<F, op, bt>;
		constexpr unsigned shift = (op == BlockTripleOperator::ADD) ? Layout::rbits
		                         : (op == BlockTripleOperator::DIV) ? Layout::divshift : 0u;
		t.clear();
		t.setnormal();
		t.setsign(r.sign());
		t.setscale(r.scale());
		for (unsigned k = 0; k <= Fv; ++k) {   // from the hidden bit down
			if (r.test(Fv - k)) t.setbit(F + shift - k);
		}
		// MUL takes its operands at radix F; ADD and DIV at their output radix
		if constexpr (op == BlockTripleOperator::MUL) t.setradix(static_cast<int>(F));
		else t.setradix(Layout::radix);
	}

	// a blocktriple result into an integer: truncate toward zero, and saturate past the range, as
	// integer(double) does (convert_ieee). The value is the significand at its radix times 2^scale.
	template<typename Integer, unsigned F, BlockTripleOperator op, typename bt>
	constexpr Integer triple_to_integer(const blocktriple<F, op, bt>& z) {
		using Layout = blocktriple<F, op, bt>;
		constexpr int radix = Layout::radix;
		constexpr double inf = std::numeric_limits<double>::infinity();
		const bool negative = z.sign();
		if (z.iszero()) return Integer(0);
		int h = -1;   // the leading one
		for (int i = static_cast<int>(Layout::bfbits) - 1; i >= 0; --i) {
			if (z.test(static_cast<unsigned>(i))) { h = i; break; }
		}
		if (h < 0) return Integer(0);
		const long long top = static_cast<long long>(h) - radix + z.scale();   // weight of the leading one
		constexpr bool isSigned = std::numeric_limits<Integer>::is_signed;
		// the magnitude bits: nbits - 1 for a signed integer, nbits for the unsigned kinds
		constexpr long long capBits = static_cast<long long>(std::numeric_limits<Integer>::digits);
		// the integer's own rules for what does not fit: a value below 1 truncates to 0 (a NaturalNumber
		// gives NaNN, a WholeNumber 0), a negative value in an unsigned kind clamps, a large one saturates
		if (top < 0) return Integer(negative ? -0.5 : 0.5);
		if (negative && !isSigned) return Integer(-1.0);
		if (top >= capBits) return Integer(negative ? -inf : inf);
		Integer r(0);
		for (int i = h; i >= 0; --i) {
			const long long w = static_cast<long long>(i) - radix + z.scale();
			if (w < 0) break;
			if (z.test(static_cast<unsigned>(i))) r.setbit(static_cast<unsigned>(w));
		}
		if constexpr (!isSigned) {
			// all ones is past an unsigned kind's cap, as in convert_ieee
			Integer allOnes(0);
			for (unsigned i = 0; i < static_cast<unsigned>(capBits); ++i) allOnes.setbit(i);
			if (r == allOnes) return Integer(inf);
		}
		return negative ? -r : r;
	}

	// round the result once into R. cfloat's and posit's convert(blocktriple, T) read the rounding
	// position from the triple's own fbits, which their operators keep equal to theirs; a wider result
	// is handed over in a MUL window of R's width, as universal_cast's bridge does: the hidden bit at
	// 2 * fbits, and every bit below the window folded into bit 0, the sticky bit.
	template<typename R, unsigned F, BlockTripleOperator op, typename bt>
	constexpr R round_triple(const blocktriple<F, op, bt>& z) {
		if constexpr (is_integer_type<R>::value) {
			return triple_to_integer<R>(z);
		}
		else {
			using Layout = blocktriple<F, op, bt>;
			constexpr int TF = static_cast<int>(R::fbits);
			constexpr int TW = (TF >= 2) ? TF : 2;   // a posit with one fraction bit: a window of 2 (as the bridge)
			R r{};
			if (z.iszero()) { r.setzero(); return r; }
			int h = -1;   // the leading one
			for (int i = static_cast<int>(Layout::bfbits) - 1; i >= 0; --i) {
				if (z.test(static_cast<unsigned>(i))) { h = i; break; }
			}
			if (h < 0) { r.setzero(); return r; }
			blocktriple<static_cast<unsigned>(TW), BlockTripleOperator::MUL, typename R::BlockType> m;
			m.setnormal();
			m.setsign(z.sign());
			m.setscale(z.scale() + h - Layout::radix);
			m.setradix();
			for (int j = h; j >= 0; --j) {
				if (!z.test(static_cast<unsigned>(j))) continue;
				const int d = 2 * TW - (h - j);
				m.setbit(static_cast<unsigned>(d >= 0 ? d : 0));   // below the window: the sticky bit
			}
			convert(m, r);
			return r;
		}
	}

	// a op b, both regular, in the blocktriple layout of the wider significand, rounded once to R
	template<char op, typename R, typename T1, typename T2>
	constexpr R op_in_triple(const T1& a, const T2& b) {
		constexpr unsigned F1 = triple_source<T1>::fbits, F2 = triple_source<T2>::fbits;
		constexpr unsigned F = (F1 > F2) ? F1 : F2;
		using bt = typename triple_source<R>::block_type;
		if constexpr (op == '+' || op == '-') {
			blocktriple<F, BlockTripleOperator::ADD, bt> x, y, z;
			load_triple(a, x);
			load_triple(b, y);
			if constexpr (op == '-') y.setsign(!y.sign());
			z.add(x, y);
			return round_triple<R>(z);
		}
		else if constexpr (op == '*') {
			blocktriple<F, BlockTripleOperator::MUL, bt> x, y, z;
			load_triple(a, x);
			load_triple(b, y);
			z.mul(x, y);
			return round_triple<R>(z);
		}
		else {
			blocktriple<F, BlockTripleOperator::DIV, bt> x, y, z;
			load_triple(a, x);
			load_triple(b, y);
			z.div(x, y);
			return round_triple<R>(z);
		}
	}

	// whether a op b takes the intermediate: two sources, a result it rounds into, regular operands,
	// and a nonzero divisor (division by zero keeps the result type's own signal)
	template<typename R, typename T1, typename T2>
	inline constexpr bool triple_pair_v = triple_source_v<T1> && triple_source_v<T2> && triple_target_v<R>;

	template<typename R, typename T1, typename T2>
	constexpr bool takes_triple(const T1& a, const T2& b) noexcept {
		if constexpr (triple_pair_v<R, T1, T2>) return is_regular(a) && is_regular(b);
		else return false;
	}

	// two sources compare from their normalized forms, exactly: sign, then binade, then the significand
	// bits aligned at the hidden bit. a and b are regular.
	template<typename T1, typename T2>
	constexpr int compare_triple_magnitude(const T1& a, const T2& b) noexcept {
		constexpr unsigned F1 = triple_source<T1>::fbits, F2 = triple_source<T2>::fbits;
		blocktriple<F1, BlockTripleOperator::REP, typename triple_source<T1>::block_type> ra;
		blocktriple<F2, BlockTripleOperator::REP, typename triple_source<T2>::block_type> rb;
		a.normalize(ra);
		b.normalize(rb);
		if (ra.scale() != rb.scale()) return (ra.scale() > rb.scale()) ? 1 : -1;
		constexpr unsigned n = (F1 > F2) ? F1 : F2;
		for (unsigned k = 0; k <= n; ++k) {   // from the hidden bit down
			const bool x = (k <= F1) && ra.test(F1 - k);
			const bool y = (k <= F2) && rb.test(F2 - k);
			if (x != y) return x ? 1 : -1;
		}
		return 0;
	}

	template<typename T>
	constexpr int signum_of(const T& v) noexcept {
		if (v.iszero()) return 0;
		return v.sign() ? -1 : 1;
	}

	template<typename T>
	constexpr bool is_unordered_value(const T& v) noexcept {
		if constexpr (requires { v.isnar(); }) { if (v.isnar()) return true; }
		if constexpr (requires { v.isnan(); }) { if (v.isnan()) return true; }
		return false;
	}

	template<typename T>
	constexpr bool is_infinite_value(const T& v) noexcept {
		if constexpr (requires { v.isinf(); }) return v.isinf();
		else return false;
	}

	// a against b, two sources, exactly, with no conversion of either: integer<1100>(2^1099) against
	// fixpnt<32,16>(0.5) went through the promoted integer, which truncated 0.5 to 0 (#2209)
	template<typename T1, typename T2>
	constexpr std::partial_ordering source_compare(const T1& a, const T2& b) noexcept {
		if (is_unordered_value(a) || is_unordered_value(b)) return std::partial_ordering::unordered;
		const int sa = signum_of(a), sb = signum_of(b);
		if (sa != sb) return sa <=> sb;
		if (sa == 0) return std::partial_ordering::equivalent;
		const bool ia = is_infinite_value(a), ib = is_infinite_value(b);
		const int mag = (ia || ib) ? ((ia ? 1 : 0) - (ib ? 1 : 0)) : compare_triple_magnitude(a, b);
		return (sa > 0) ? (mag <=> 0) : (0 <=> mag);
	}

	////////////////////////////////////////////////////////////////////////////////////////////////
	// lns against a source, in the exponent domain
	//
	// An lns holds +-2^E with E = m / 2^rbits, a two's complement fixed-point exponent in the low nbits - 1
	// bits: floor(E) is its integer field, and the low rbits bits are its fraction. A source
	// y = +-f * 2^s with f in [1, 2). |x| against |y|: floor(E) against s first; in the same binade,
	// E - floor(E) against log2(f). log2(f) has binary digits d1 d2 ..., where squaring f and halving it
	// when it reaches 2 yields the next digit; the first digit that differs from the lns fraction's
	// orders them. f is not a power of two there, so log2(f) is irrational and never equals the fraction.
	//
	// f is a ratio of integers, so the squares are exact integers, but they double in width each step.
	// Past lns_compare_bits they are carried as a lower and an upper bound, truncated to that width;
	// a digit is taken when both bounds give it. Storage is fixed, so the comparison neither allocates
	// nor leaves constant evaluation (CodeRabbit on #2209). The bounds widen by about a bit per step,
	// so an undecided digit needs an lns with about lns_compare_bits fraction bits, or a square within
	// 2^-lns_compare_bits of 2: lns_compare then reports it undecided.

	inline constexpr unsigned lns_compare_bits = 2048;

	template<typename T> struct is_lns_type : std::false_type {};
	template<unsigned nbits, unsigned rbits, typename bt, auto... x>
	struct is_lns_type<lns<nbits, rbits, bt, x...>> : std::true_type {};

	// an unsigned integer of at most 2 * lns_compare_bits + 64 bits, 32-bit limbs, least significant first
	struct bounded_digits {
		static constexpr unsigned capacity = 2u * (lns_compare_bits / 32u) + 2u;
		std::array<std::uint32_t, capacity> limb{};
		unsigned n{ 0 };   // limbs in use

		constexpr unsigned bitlength() const noexcept {
			for (unsigned i = n; i-- > 0;) {
				if (limb[i] != 0) {
					unsigned b = 32;
					while (!((limb[i] >> (b - 1)) & 1u)) --b;
					return i * 32u + b;
				}
			}
			return 0;
		}
		constexpr bool test(unsigned k) const noexcept {
			return (k / 32u < n) && ((limb[k / 32u] >> (k % 32u)) & 1u);
		}
		constexpr void trim() noexcept { while (n > 0 && limb[n - 1] == 0) --n; }
		// the square, for n <= capacity / 2 limbs
		constexpr void square() noexcept {
			std::array<std::uint32_t, capacity> out{};
			for (unsigned i = 0; i < n; ++i) {
				std::uint64_t carry = 0;
				for (unsigned j = 0; j < n; ++j) {
					const std::uint64_t t = static_cast<std::uint64_t>(limb[i]) * limb[j] + out[i + j] + carry;
					out[i + j] = static_cast<std::uint32_t>(t);
					carry = t >> 32;
				}
				for (unsigned k = i + n; carry != 0 && k < capacity; ++k) {
					const std::uint64_t t = static_cast<std::uint64_t>(out[k]) + carry;
					out[k] = static_cast<std::uint32_t>(t);
					carry = t >> 32;
				}
			}
			limb = out;
			n = (2u * n < capacity) ? 2u * n : capacity;
			trim();
		}
		// shift right by s bits; true when a nonzero bit dropped
		constexpr bool shift_right(unsigned s) noexcept {
			bool sticky = false;
			for (unsigned k = 0; k < s; ++k) if (test(k)) { sticky = true; break; }
			const unsigned w = s / 32u, b = s % 32u;
			for (unsigned i = 0; i < n; ++i) {
				std::uint32_t v = 0;
				if (i + w < n) v = limb[i + w] >> b;
				if (b != 0 && i + w + 1 < n) v |= limb[i + w + 1] << (32u - b);
				limb[i] = v;
			}
			trim();
			return sticky;
		}
		constexpr void increment() noexcept {
			for (unsigned i = 0; i < capacity; ++i) {
				if (++limb[i] != 0) { if (i >= n) n = i + 1; return; }
			}
		}
	};

	// one bound of f = N / 2^q: square it, halve it at 2, truncate it to lns_compare_bits; the digit
	struct log2_digit_bound {
		bounded_digits N{};
		long long q{ 0 };
		bool upper{ false };

		constexpr void narrow() noexcept {
			const unsigned len = N.bitlength();
			if (len > lns_compare_bits) {
				const unsigned s = len - lns_compare_bits;
				const bool dropped = N.shift_right(s);
				if (upper && dropped) N.increment();
				q -= s;
			}
		}
		constexpr bool next_digit() noexcept {
			N.square();
			q *= 2;
			const bool digit = static_cast<long long>(N.bitlength()) >= q + 2;   // N / 2^q >= 2
			if (digit) ++q;
			narrow();
			return digit;
		}
	};

	// |x| (an lns) against |y| (a source), both regular; false when undecided
	template<typename L, typename Y>
	constexpr bool lns_magnitude_compare(const L& x, const Y& y, int& order) noexcept {
		constexpr unsigned R = L::rbits;
		constexpr unsigned top = L::nbits - 2;   // the exponent's sign bit
		constexpr unsigned Fy = triple_source<Y>::fbits;
		blocktriple<Fy, BlockTripleOperator::REP, typename triple_source<Y>::block_type> ry;
		y.normalize(ry);
		const long long sy = ry.scale();
		// floor(E) from the encoding: scale() is an int, and an integer field of 32 bits or more
		// wrapped there (CodeRabbit on #2209). Bits past the low 32 of the field that are not all the
		// sign put floor(E) beyond any int scale.
		const bool eneg = x.at(top);
		long long ei = 0;
		if constexpr (top < R) {
			ei = eneg ? -1 : 0;
		}
		else {
			constexpr unsigned hi = (top < R + 31u) ? top : R + 31u;
			for (unsigned i = hi; i <= top; ++i) {
				if (x.at(i) != eneg) { order = eneg ? -1 : 1; return true; }
			}
			for (unsigned i = R; i < hi; ++i) if (x.at(i)) ei += (1ll << (i - R));
			if (eneg) ei -= (1ll << (hi - R));
		}
		if (ei != sy) { order = (ei > sy) ? 1 : -1; return true; }
		// the lns fraction's digits, most significant first: bit R - 1 of the encoding down to bit 0
		bool fracZero = true;
		for (unsigned i = 0; i < R; ++i) if (x.at(i)) fracZero = false;
		// f's significand: the hidden bit and the fraction bits, trailing zeros dropped
		unsigned low = 0;
		while (low < Fy && !ry.test(low)) ++low;
		const bool fIsOne = (low == Fy);
		if (fracZero) { order = fIsOne ? 0 : -1; return true; }   // |x| = 2^s
		if (fIsOne) { order = 1; return true; }                    // |y| = 2^s < |x|
		const unsigned p = Fy - low;                                 // fraction bits of f
		// f = F / 2^p, F an integer of p + 1 bits; lower and upper bounds, equal while they fit
		log2_digit_bound lo{}, up{};
		up.upper = true;
		for (unsigned k = 0; k <= p; ++k) {
			if (ry.test(low + k)) {
				const unsigned w = k / 32u;
				if (w < bounded_digits::capacity) lo.N.limb[w] |= (std::uint32_t(1) << (k % 32u));
			}
		}
		lo.N.n = (p + 1 + 31) / 32;
		if (lo.N.n > bounded_digits::capacity) lo.N.n = bounded_digits::capacity;
		lo.q = p;
		if (p + 1 > lns_compare_bits) {
			// a source wider than the bounds: take the top lns_compare_bits bits of F
			lo.N = bounded_digits{};
			const unsigned s = p + 1 - lns_compare_bits;
			bool dropped = false;
			for (unsigned k = 0; k < s; ++k) if (ry.test(low + k)) dropped = true;
			for (unsigned k = 0; k < lns_compare_bits; ++k) {
				if (ry.test(low + s + k)) lo.N.limb[k / 32u] |= (std::uint32_t(1) << (k % 32u));
			}
			lo.N.n = lns_compare_bits / 32u;
			lo.N.trim();
			lo.q = static_cast<long long>(p) - s;
			up.N = lo.N;
			up.q = lo.q;
			if (dropped) up.N.increment();
		}
		else {
			up.N = lo.N;
			up.q = lo.q;
		}
		for (unsigned d = 0; d < R; ++d) {
			const bool dl = lo.next_digit();
			const bool du = up.next_digit();
			if (dl != du) return false;   // the bounds straddle 2
			const bool xd = x.at(R - 1 - d);
			if (dl != xd) { order = dl ? -1 : 1; return true; }
		}
		// every lns fraction digit matched: log2(f) > E - floor(E), as log2(f) is irrational
		order = -1;
		return true;
	}

	// x (an lns) against y (a source), exactly; false when undecided
	template<typename L, typename Y>
	constexpr bool lns_compare(const L& x, const Y& y, std::partial_ordering& result) noexcept {
		if (x.isnan()) { result = std::partial_ordering::unordered; return true; }
		if constexpr (requires { y.isnar(); }) { if (y.isnar()) { result = std::partial_ordering::unordered; return true; } }
		if constexpr (requires { y.isnan(); }) { if (y.isnan()) { result = std::partial_ordering::unordered; return true; } }
		if constexpr (requires { y.isinf(); }) { if (y.isinf()) { result = 0 <=> (y.sign() ? -1 : 1); return true; } }
		const int sx = signum_of(x), sy = signum_of(y);
		if (sx != sy || sx == 0) { result = sx <=> sy; return true; }
		int mag = 0;
		if (!lns_magnitude_compare(x, y, mag)) return false;
		result = (sx > 0) ? (mag <=> 0) : (0 <=> mag);
		return true;
	}

}  // namespace detail

}} // namespace sw::universal
