#pragma once
// decimal_to_binary.hpp: high-precision decimal-string to binary-mantissa converter
//                       (Phase B2a of issue #835)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under
// an MIT Open Source license.
//
// -----------------------------------------------------------------------------
// What this does
// -----------------------------------------------------------------------------
//
// Takes a decimal floating-point literal (via `string_parse::scan_decimal_float`)
// and produces an integer mantissa + binary scale + round/sticky bits with
// enough precision that any Universal number system can encode the result with
// correct round-to-nearest-even rounding.
//
// Specifically, given input "[+-]?int.frac[eE][+-]?exp" the converter
// produces a result satisfying
//
//     value = (-1)^negative * mantissa * 2^(binary_scale - target_mantissa_bits + 1)
//
// where `mantissa` is an integer whose MSB sits at bit position
// (target_mantissa_bits - 1) when the value is non-zero, plus a guard_bit and
// sticky_bit summarising the discarded tail. The caller -- posit, cfloat,
// fixpnt, dd, qd, ... -- applies its own encoding-specific rounding using
// these primitives.
//
// Algorithm
// ---------
// Build the input as an exact rational p/q (or just an integer p when the
// decimal exponent is non-negative) using multi-limb integer arithmetic
// (`einteger`). Then convert to the form (mantissa * 2^k) with rounding
// information by shifting and dividing in the bigint domain.
//
// For decimal exponent E >= 0:
//     V = M * 10^E = M * 2^E * 5^E
//     mantissa_unrounded = M * 5^E
//     binary_scale_of_LSB = E
//
// For decimal exponent E < 0:
//     V = M / 10^|E| = M / (2^|E| * 5^|E|)
//     We pick a shift K large enough that the precision-preserving quotient
//     (M << K) / 5^|E| has target_mantissa_bits + 2 valid bits. Then
//     mantissa_unrounded = (M << K) / 5^|E|,
//     binary_scale_of_LSB = -(K + |E|),
//     and the remainder of that division feeds the sticky bit.
//
// Normalize: shift the mantissa so its MSB sits at position
// (target_mantissa_bits - 1). Bits shifted off below feed the guard and
// sticky outputs.
//
// Limitations of this header
// --------------------------
// - Inputs producing more than INT64_MAX/INT64_MIN binary_scale saturate.
// - Empty mantissa (e.g. ".") is rejected upstream by scan_decimal_float.
// - "inf" / "nan" string literals are NOT handled here. Callers route them
//   separately if they want stream-extraction parity with native floats.

#include <cfloat>    // LDBL_MANT_DIG, DBL_MANT_DIG: the width the magnitude estimate is carried in
#include <cmath>     // std::ldexp; std::log2, std::floor, std::pow, std::nextafter for the magnitude estimate
#include <cstdint>
#include <limits>    // std::numeric_limits, for the estimate's error bound
#include <type_traits> // std::conditional_t
#include <string_view>
#include <universal/utility/string_parse.hpp>
// the ARITHMETIC core only: this header is reached from posit, cfloat, fixpnt, dd and
// qd, and the integer umbrella would put all five I/O-family headers into every one of
// those cores (#1334 Phase N). Nothing here needs integer's text or stream layers.
#include <universal/number/integer/core.hpp>

namespace sw { namespace universal { namespace decimal_to_binary {

// Internal big-integer width used for the decimal-to-binary computation.
//
// 2048 bits comfortably covers all IEEE double-range decimal exponents
// (the bigint can reach ~ headroom + 3 * |E| bits during the shift+divide,
// which for |E| <= ~500 stays well under the budget). For higher-precision
// targets (e.g., posit<256,*>) with extreme exponents, the public template
// overload below lets callers raise the budget.
//
// einteger<> (the elastic integer) is intentionally NOT used here: it
// currently produces incorrect results for certain large-operand division
// patterns this code path exercises (a separate issue, not in scope for
// this header). The fixed-width `integer<N>` path is bit-exact under both
// gcc and clang.
constexpr unsigned default_big_bits = 2048;

template<unsigned BigBits = default_big_bits>
using big_integer = sw::universal::integer<BigBits, std::uint32_t,
                                            sw::universal::IntegerNumberType::IntegerNumber>;

// Result of the conversion. See header doc for the contract.
//
// `mantissa` is stored as a wide fixed-size `integer<>` because that's the
// type the internal arithmetic uses; callers that only need a few-dozen
// significant bits can read them out via `mantissa.test(i)` or extract a
// uint64_t.
template<unsigned BigBits = default_big_bits>
struct basic_result {
	bool                       valid;        // input parsed and produced a finite value
	bool                       negative;     // sign bit
	bool                       is_zero;      // value is exactly zero (other fields then meaningless)
	std::int64_t               binary_scale; // 2^binary_scale = the MSB weight of `mantissa`
	big_integer<BigBits>       mantissa;     // normalized: MSB at position (target_mantissa_bits - 1)
	bool                       guard_bit;    // bit just below the LSB of mantissa
	bool                       sticky_bit;   // OR of every bit below the guard
};

// Default alias for the common case.
using result = basic_result<default_big_bits>;

namespace detail {

// Build the bigint M = int_digits || frac_digits (concatenated as a single
// integer value).
// Accumulate the decimal digits into a big integer, nine at a time.
//
// The obvious loop does one full-width bigint multiply per digit. At the default
// 2048 bits that is a 64x64 limb multiply for every character, and it dominated
// the parse of anything long: 147 usec for a 62-digit literal (universal#1319).
//
// Nine digits fit in a uint32 (10^9 < 2^32), so a chunk can be accumulated in
// machine arithmetic and folded in with a single big multiply, cutting the number
// of full-width multiplies by nine.
inline constexpr std::size_t CHUNK_DIGITS = 9;
inline constexpr int power_of_ten[CHUNK_DIGITS + 1] = {
	1, 10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000, 1000000000
};

template<unsigned BigBits>
inline constexpr big_integer<BigBits>
collect_digits(std::string_view int_part, std::string_view frac_part) {
	using Big = big_integer<BigBits>;

	Big M(0);
	auto absorb = [&M](std::string_view part) {
		std::size_t i = 0;
		while (i < part.size()) {
			std::size_t n = part.size() - i;
			if (n > CHUNK_DIGITS) n = CHUNK_DIGITS;
			int chunk = 0;
			for (std::size_t k = 0; k < n; ++k) chunk = chunk * 10 + static_cast<int>(part[i + k] - '0');
			M *= Big(power_of_ten[n]);
			M += Big(chunk);
			i += n;
		}
	};
	absorb(int_part);
	absorb(frac_part);
	return M;
}

// Multiply x in place by 5^e.
//
// Was a loop of e multiplications by the single-limb constant 5. Each step is
// cheap, but there are e of them: parsing 1e-300 spent 300 full-width multiplies
// here, and a 62-digit literal spent 144 usec of its 382 (universal#1319).
//
// Binary exponentiation needs O(log e) multiplications instead. The squarings are
// wider than a multiply by 5, but there are ~8 of them for e = 300 rather than 300.
// No new overflow exposure: the running base never exceeds 5^e, which the caller
// must already have room for.
template<unsigned BigBits>
inline constexpr void multiply_by_5_to_the_e(big_integer<BigBits>& x, std::int64_t e) {
	if (e <= 0) return;
	using Big = big_integer<BigBits>;
	Big base(5);
	while (e > 0) {
		if (e & 1) x *= base;
		e >>= 1;
		if (e > 0) base *= base;
	}
}

// Position of the most significant set bit, or -1 when x is zero.
//
// Walks blocks rather than bits. convert() and distill() both need this, and at
// the 2048-bit default working width the naive bit loop is 2048 iterations per
// call, several calls per parse (universal#1319).
template<unsigned BigBits>
inline constexpr int msb_position(const big_integer<BigBits>& x) noexcept {
	using Big = big_integer<BigBits>;
	static_assert(Big::bitsInBlock == 32u, "block scan assumes 32-bit limbs");
	for (int b = static_cast<int>(Big::nrBlocks) - 1; b >= 0; --b) {
		std::uint32_t blk = x.block(static_cast<unsigned>(b));
		if (blk != 0u) {
			int bit = 31;
			while (((blk >> bit) & 1u) == 0u) --bit;
			return b * 32 + bit;
		}
	}
	return -1;
}

// True when any bit strictly below position `limit` is set (the sticky test).
template<unsigned BigBits>
inline constexpr bool any_bit_below(const big_integer<BigBits>& x, int limit) noexcept {
	if (limit <= 0) return false;
	const int fullBlocks = limit / 32;
	for (int b = 0; b < fullBlocks; ++b) {
		if (x.block(static_cast<unsigned>(b)) != 0u) return true;
	}
	const int rest = limit % 32;
	if (rest > 0) {
		const std::uint32_t mask = (std::uint32_t{ 1 } << rest) - 1u;
		if ((x.block(static_cast<unsigned>(fullBlocks)) & mask) != 0u) return true;
	}
	return false;
}

// Number of bigint bits the conversion below actually needs.
//
// The widest intermediate is the numerator just before the division:
//   E >= 0:  M * 5^E                     ~ 3.33*digits + 2.33*E bits,
//            normalized up to target bits when the product is smaller
//   E <  0:  M << (target + 4 + 2.33*|E|) ~ 3.33*digits + target + 4 + 2.33*|E|
// Both estimates round up, and a 32-bit slack covers the rounding.
//
// This is an estimate of a *storage* requirement, so it must never come out
// too small: a shift that runs off the end of the fixed-width integer loses
// bits silently. test_decimal_to_binary_oracle checks the dispatched result
// against the undispatched 2048-bit path bit-for-bit.
// The digits that make up M. scan_decimal_float keeps leading zeros in int_part and frac_part,
// and they add nothing to M's size -- 0.000...0001 is M = 1 -- so counting them would ask for
// working bits a value does not need, and past the widest rung refuse a value that is only a
// digit long (#1504). They still count toward E, which uses frac_part's full length.
inline constexpr std::uint64_t significant_digits(const sw::universal::string_parse::decimal_float_scan& d) noexcept {
	std::uint64_t leading{ 0 };
	bool          seen{ false };
	for (char c : d.int_part)  { if (c != '0') { seen = true; break; } ++leading; }
	if (!seen) {
		for (char c : d.frac_part) { if (c != '0') { seen = true; break; } ++leading; }
	}
	const std::uint64_t total = static_cast<std::uint64_t>(d.int_part.size())
	                          + static_cast<std::uint64_t>(d.frac_part.size());
	return seen ? total - leading : 0u;
}

inline constexpr std::uint64_t required_working_bits(const sw::universal::string_parse::decimal_float_scan& d,
                                           unsigned target_mantissa_bits) noexcept {
	const std::uint64_t digits = significant_digits(d);
	// log2(10) ~= 3.3219, log2(5) ~= 2.3219, in 1/1024ths and rounded up.
	const std::uint64_t mbits = (digits * 3402u) / 1024u + 2u;
	const std::int64_t  E = static_cast<std::int64_t>(d.exp10)
	                      - static_cast<std::int64_t>(d.frac_part.size());
	const std::uint64_t target = static_cast<std::uint64_t>(target_mantissa_bits);

	std::uint64_t need{ 0 };
	if (E >= 0) {
		need = mbits + (static_cast<std::uint64_t>(E) * 2378u) / 1024u + 2u;
		if (need < target + 2u) need = target + 2u;
	}
	else {
		const std::uint64_t neg_E = static_cast<std::uint64_t>(-E);
		need = mbits + target + 4u + (neg_E * 2378u + 1023u) / 1024u;
	}
	return need + 32u;
}

// Copy a conversion produced at one working width into the caller's width.
// The normalized mantissa occupies target_mantissa_bits + 2 bits at most, and
// convert() only calls this once target_mantissa_bits fits the caller's width, so
// the copy is lossless in either direction: widening from a narrow speed-dispatch
// width, or narrowing from a working width wider than the caller's (#1504).
template<unsigned Out, unsigned Work>
inline constexpr basic_result<Out> rewidth(const basic_result<Work>& in) {
	basic_result<Out> out;
	out.valid        = in.valid;
	out.negative     = in.negative;
	out.is_zero      = in.is_zero;
	out.binary_scale = in.binary_scale;
	out.mantissa     = big_integer<Out>(in.mantissa);
	out.guard_bit    = in.guard_bit;
	out.sticky_bit   = in.sticky_bit;
	return out;
}

// The value of decimal text whose exact conversion needs more working bits than the widest
// rung convert() offers (#1504). Such input comes in two kinds, and they deserve different
// answers:
//
//  - A SHORT number with a HUGE exponent, like 1e100000 or 7e-15000. Every fixed-size parser
//    either saturates such a value -- to infinity, or to zero -- or, for a type with a very wide
//    exponent field, can hold it. Saturating needs only the binary exponent, and it can be had
//    exactly and cheaply, but only when the digits are known exactly: at most 19 significant
//    digits, which fit a uint64_t, with nothing nonzero after them. Then |value| = D * 10^q
//    EXACTLY, and floor(log2(D) + q log2(10)) is its binary exponent -- provided the floating
//    point error in that sum cannot straddle an integer, which is checked with an explicit error
//    bound rather than assumed. The mantissa is D's value to the estimate's precision, marked
//    sticky. This is what main used to produce by accident, through bits falling off the end.
//
//  - Anything else is refused. A digit string with more than 19 significant digits cannot be
//    reduced to D without dropping digits, and dropped digits can move the binary exponent: the
//    exact expansion of 2^-8000 and the same text with its last digit lowered share their first
//    19 digits, yet their exponents are -8000 and -8001. An estimate there would be exactly the
//    silent wrong answer #1504 is about. A result this path calls valid has an exact exponent.
template<unsigned BigBits>
inline constexpr basic_result<BigBits>
convert_by_magnitude(const sw::universal::string_parse::decimal_float_scan& d,
                     unsigned target_mantissa_bits) {
	basic_result<BigBits> out{};
	out.valid    = false;
	out.negative = d.negative;

	// the significant digits, at most 19 of them, and the decimal exponent of the last one kept
	constexpr int maxDigits = 19;             // 10^19 - 1 < 2^64
	std::uint64_t D{ 0 };
	int           used{ 0 };
	bool          inexact{ false };           // a nonzero digit past the ones D can hold
	std::int64_t  position = static_cast<std::int64_t>(d.int_part.size()) - 1;   // 10^position of the digit
	std::int64_t  q{ 0 };
	auto take = [&](char c) {
		const unsigned digit = static_cast<unsigned>(c - '0');
		if (used == 0 && digit == 0u) { --position; return; }   // a leading zero
		if (used < maxDigits) {
			D = D * 10u + digit;
			++used;
			q = position;
		}
		else if (digit != 0u) {
			inexact = true;                   // trailing zeros past the 19th are harmless; this is not
		}
		--position;
	};
	for (char c : d.int_part) take(c);
	for (char c : d.frac_part) take(c);
	if (used == 0) {   // every digit is zero, whatever the exponent
		out.is_zero = true;
		out.valid   = true;
		return out;
	}
	if (inexact) return out;   // refused: dropped digits can move the exponent
	// the estimate below is <cmath>, which a constant expression cannot call: a constant
	// evaluation refuses what only the estimate reaches (short digits, huge exponent)
	if (std::is_constant_evaluated()) return out;
	q += static_cast<std::int64_t>(d.exp10);

	// |value| = m * 2^e with m in [1, 2), from log2(D) + q * log2(10). The estimate is carried in
	// long double where that is wider than double, for a few more mantissa bits, and in double
	// where it is not: such a build gains nothing from long double, and on glibc with
	// -mlong-double-64 the long double math library does not even agree with the type --
	// log2l(1000) returns 1000 there. The choice follows the format, as #1534 has it.
	using Estimate = std::conditional_t<(LDBL_MANT_DIG > DBL_MANT_DIG), long double, double>;
	constexpr Estimate log2of10 = static_cast<Estimate>(3.321928094887362347870319429489390175864831393L);
	const Estimate L = std::log2(static_cast<Estimate>(D)) + static_cast<Estimate>(q) * log2of10;

	// The error in L comes from log2(D) (|log2 D| < 64), from the product q * log2(10) and the
	// constant itself (|q log2 10| < 3.33 |q|), and from the final sum; each is within a few ulps
	// of its own magnitude. Bound them all generously, and refuse if the bound reaches an integer:
	// a scale this path returns is exact, never a guess near a power of two.
	const Estimate eps   = std::numeric_limits<Estimate>::epsilon();
	const Estimate scale = static_cast<Estimate>(64) + static_cast<Estimate>(3.33L) * std::fabs(static_cast<Estimate>(q)) + std::fabs(L);
	const Estimate err   = static_cast<Estimate>(8) * eps * scale;
	const Estimate e     = std::floor(L);
	if (std::floor(L - err) != e || std::floor(L + err) != e) return out;   // refused: the floor is not certain

	Estimate m = std::pow(static_cast<Estimate>(2), L - e);
	if (m < static_cast<Estimate>(1)) m = static_cast<Estimate>(1);   // guard the rounding at the boundaries
	if (m >= static_cast<Estimate>(2)) m = std::nextafter(static_cast<Estimate>(2), static_cast<Estimate>(1));

	// place m's bits with the MSB at target_mantissa_bits - 1
	const std::uint64_t word = static_cast<std::uint64_t>(std::ldexp(m, 63));   // MSB at bit 63
	using Big = big_integer<BigBits>;
	const int top = static_cast<int>(target_mantissa_bits) - 1;
	Big mantissa(0);
	if (top >= 63) {
		mantissa = Big(word);
		mantissa <<= (top - 63);
	}
	else {
		const int rshift = 63 - top;
		mantissa = Big(word >> rshift);
		out.guard_bit = ((word >> (rshift - 1)) & 1u) != 0u;
	}
	out.mantissa     = mantissa;
	out.binary_scale = static_cast<std::int64_t>(e);
	out.sticky_bit   = true;   // the mantissa is an estimate: say so to whoever rounds it
	out.valid        = true;
	return out;
}

}  // namespace detail

// The conversion, carried out at a caller-chosen bigint width.
//
// `convert()` below is the entry point: it picks the narrowest width that can
// hold the intermediates and calls this. Use convert_at_width directly only to
// pin the width (the oracle test does, to check the dispatch against a fixed
// 2048-bit reference).
template<unsigned BigBits>
inline constexpr basic_result<BigBits>
convert_at_width(const sw::universal::string_parse::decimal_float_scan& d,
                 unsigned target_mantissa_bits) {
	using Big = big_integer<BigBits>;
	basic_result<BigBits> out;
	out.valid       = false;
	out.negative    = d.negative;
	out.is_zero     = false;
	out.binary_scale = 0;
	out.mantissa    = Big(0);
	out.guard_bit   = false;
	out.sticky_bit  = false;

	if (!d.valid) return out;

	// target_mantissa_bits == 0 is meaningless (no bits to populate). Values
	// above the internal bigint width can't be reached by normalization
	// without overflowing the storage. Either case is rejected up front so
	// the rest of the routine can assume target_mantissa_bits in [1, BigBits].
	if (target_mantissa_bits == 0u || target_mantissa_bits > BigBits) return out;

	// Build M as an integer; compute the effective decimal exponent E.
	Big M = detail::collect_digits<BigBits>(d.int_part, d.frac_part);
	{
		Big zero(0);
		if (M == zero) {
			// Zero value.
			out.is_zero = true;
			out.valid   = true;
			return out;
		}
	}
	// Effective base-10 exponent after concatenating fractional digits:
	//   value = M * 10^(d.exp10 - len(d.frac_part))
	std::int64_t E = static_cast<std::int64_t>(d.exp10)
	               - static_cast<std::int64_t>(d.frac_part.size());

	// Headroom: ask for target_mantissa_bits + 2 useful bits so the round
	// (just below the cut) and sticky (everything further below) bits are
	// reliable.
	const unsigned headroom = target_mantissa_bits + 2u;

	// Build value*2^scale as an integer in `num` (numerator).
	Big num = M;
	std::int64_t lsb_scale = 0;  // 2^lsb_scale = unit of LSB of `num`

	if (E >= 0) {
		// value = M * 10^E = M * 2^E * 5^E
		// num = M * 5^E,  lsb_scale = E.
		detail::multiply_by_5_to_the_e<BigBits>(num, E);
		lsb_scale = E;
	} else {
		// value = M / 10^|E| = M / (2^|E| * 5^|E|).
		//
		// We want num/denom = value * 2^K for some K large enough that the
		// quotient carries at least `headroom` precision bits AFTER dividing
		// by 5^|E| (which consumes ~|E| * log2(5) ~= |E| * 2.322 bits).
		//     value * 2^K = M * 2^K / (2^|E| * 5^|E|) = M * 2^(K - |E|) / 5^|E|
		// so the quotient has about bits(M) + shift - |E|*log2(5) bits, and
		// shift = headroom + ceil(|E| * log2(5)) + 2 covers `headroom` of them
		// for any M (bits(M) >= 1). The extra bits an integral shift of 3*|E|
		// would add are not free: they widen the numerator by ~0.68 bits per
		// decimal digit of exponent, and the division that follows is quadratic
		// in the limb count. At |E| = 317 that is the difference between a
		// 1024-bit working width and a 2048-bit one (universal#1319).
		//
		// 2378/1024 = 2.32227 > log2(5) = 2.321928, so the ceiling never
		// undershoots. required_working_bits() uses the same constant.
		std::int64_t neg_E = -E;
		const std::int64_t log2_of_5_to_the_E = (neg_E * 2378 + 1023) / 1024;
		const std::int64_t shift_amount = static_cast<std::int64_t>(headroom)
		                                + log2_of_5_to_the_E + 2;
		const std::int64_t K            = shift_amount + neg_E;
		num <<= static_cast<int>(shift_amount);
		Big denom(1);
		detail::multiply_by_5_to_the_e<BigBits>(denom, neg_E);
		// One long division, not two. operator/= and operator%= each run the full
		// algorithm and discard the half they were not asked for; idiv() returns
		// both. The remainder is only needed as a sticky bit, but computing it
		// separately doubled the cost of every parse with a negative exponent -
		// 23 of the 30 usec floor (universal#1319).
		auto division = sw::universal::idiv(num, denom);
		num = division.quot;
		const bool divide_residual = !division.rem.iszero();
		lsb_scale = -K;
		out.sticky_bit = divide_residual;
	}

	// Normalize: shift num so its MSB sits at position
	// (target_mantissa_bits - 1). Bits dropped off the bottom go into
	// guard and sticky.
	// Find MSB by linear scan from the top (integer<> doesn't expose a
	// dedicated findMsb in the same form as einteger; this is simple and
	// sufficient).
	int msb = detail::msb_position<BigBits>(num);
	int top = static_cast<int>(target_mantissa_bits) - 1;

	if (msb > top) {
		// Need to shift right by (msb - top). The bit at position
		// (msb - top - 1) is the guard; the OR of bits below is sticky.
		int rshift = msb - top;
		int guard_pos = rshift - 1;
		bool sticky = out.sticky_bit || detail::any_bit_below<BigBits>(num, guard_pos);
		bool guard = (guard_pos >= 0) ? num.at(static_cast<unsigned>(guard_pos)) : false;
		num >>= rshift;
		out.guard_bit  = guard;
		out.sticky_bit = sticky;
		lsb_scale += rshift;
	} else if (msb < top) {
		int lshift = top - msb;
		num <<= lshift;
		lsb_scale -= lshift;
	}

	out.mantissa     = num;
	out.binary_scale = lsb_scale + static_cast<std::int64_t>(target_mantissa_bits - 1);
	out.valid        = true;
	return out;
}

// Convert the components of a decimal-float scan into a normalized
// (sign, mantissa, binary_scale, guard, sticky) result with at least
// target_mantissa_bits significant bits of mantissa.
//
// `d` must be a successful `scan_decimal_float` result (d.valid == true).
// target_mantissa_bits is the count of explicit mantissa bits the caller
// wants (e.g., 24 for IEEE float, 53 for IEEE double, fbits+1 for a cfloat
// or fbits+regime+1 for a posit).
//
// Everything runs at the narrowest of a handful of bigint widths that can hold
// the intermediates. The width that matters is the numerator's, and it is set
// by the decimal exponent: "1.5" needs ~170 bits for a dd, 1e-300 needs ~1050.
// Running every parse at the 2048-bit worst case cost an order of magnitude on
// the common short inputs, because the bigint multiply and divide are quadratic
// in the limb count (universal#1319).
//
// The result is independent of the width chosen -- the working value is only
// ever wider than it needs to be -- so below the caller's BigBits this is purely
// a speed dispatch.
//
// ABOVE BigBits it is a correctness dispatch. Long decimal text needs more room
// than 2048 bits: the exact expansion of 2^-600 needs ~3500, of 2^-1074 (double's
// denorm_min) ~6200, and scientific notation across the x87 long double range
// ~11600. Running those at BigBits anyway -- which is what this used to do -- lets
// a shift run off the end of the integer, the bits vanish, and the result comes
// back valid and wrong: cfloat's parse() of 2^-600 returned 0 and reported success
// (#1504). The intermediates need the room, but the RESULT is still
// target_mantissa_bits + 2 bits, so a wider working width narrows back into the
// caller's BigBits without loss.
//
// Beyond the widest rung, see detail::convert_by_magnitude: a short number with a
// huge exponent (1e100000) gets its exact binary exponent and an approximate,
// sticky mantissa, so every parser saturates it as it always has; a digit string
// too long to convert exactly is refused, valid == false, and the parse fails
// rather than inventing a value.
inline constexpr unsigned widest_working_bits = 32768u;

template<unsigned BigBits = default_big_bits>
inline constexpr basic_result<BigBits>
convert(const sw::universal::string_parse::decimal_float_scan& d,
        unsigned target_mantissa_bits) {
	if (!d.valid || target_mantissa_bits == 0u || target_mantissa_bits > BigBits) {
		return convert_at_width<BigBits>(d, target_mantissa_bits);
	}
	const std::uint64_t need = detail::required_working_bits(d, target_mantissa_bits);
	if constexpr (BigBits > 256u) {
		if (need <= 256u)  return detail::rewidth<BigBits>(convert_at_width<256u>(d, target_mantissa_bits));
	}
	if constexpr (BigBits > 512u) {
		if (need <= 512u)  return detail::rewidth<BigBits>(convert_at_width<512u>(d, target_mantissa_bits));
	}
	if constexpr (BigBits > 1024u) {
		if (need <= 1024u) return detail::rewidth<BigBits>(convert_at_width<1024u>(d, target_mantissa_bits));
	}
	if constexpr (BigBits > 2048u) {
		if (need <= 2048u) return detail::rewidth<BigBits>(convert_at_width<2048u>(d, target_mantissa_bits));
	}
	if (need <= BigBits) return convert_at_width<BigBits>(d, target_mantissa_bits);

	// the intermediates need more than the caller's width: widen, then narrow the result back.
	// Two rungs, not the full power-of-two ladder, because every translation unit that parses
	// pays to instantiate each one. Measured on a minimal cfloat parse TU (2.88 s baseline) and on
	// the exact expansion of every power of two in double's range:
	//
	//   rungs                    compile     2098 long conversions
	//   4096/8192/16384/32768    +0.79 s     2.1 s
	//   8192/32768               +0.45 s     2.8 s
	//   32768                    +0.26 s    37.2 s
	//
	// 8192 covers every exact expansion in double's range (2^-1074 needs ~6200 bits) and 32768
	// covers scientific notation across x87 long double's (~11600). They are the widths areal's
	// parser already chose, so it can defer to this.
	if constexpr (BigBits < 8192u) {
		if (need <= 8192u)  return detail::rewidth<BigBits>(convert_at_width<8192u>(d, target_mantissa_bits));
	}
	if constexpr (BigBits < widest_working_bits) {
		if (need <= widest_working_bits) return detail::rewidth<BigBits>(convert_at_width<widest_working_bits>(d, target_mantissa_bits));
	}
	// past the widest rung: a short number with a huge exponent saturates from its magnitude, and
	// a digit string too long to convert exactly is refused rather than losing bits
	return detail::convert_by_magnitude<BigBits>(d, target_mantissa_bits);
}

// Convenience overload: parse the string in one call.
template<unsigned BigBits = default_big_bits>
inline constexpr basic_result<BigBits>
convert(std::string_view s, unsigned target_mantissa_bits) {
	auto scan = sw::universal::string_parse::scan_decimal_float(s);
	if (!scan.valid) {
		basic_result<BigBits> out{};
		out.valid = false;
		return out;
	}
	return convert<BigBits>(scan, target_mantissa_bits);
}

// ---------------------------------------------------------------------------
// distill: split a d2b conversion into N IEEE-754 doubles.
// ---------------------------------------------------------------------------
//
// Given a d2b conversion result (sign + bigint mantissa + binary_scale +
// guard/sticky), produces N doubles `out[0..N-1]` forming a canonical
// non-overlapping expansion whose sum equals the parsed value (rounded to
// the cumulative precision of the cascade, using round-to-nearest-even at
// each step).
//
// This is the bit-exact conversion path used by dd / qd / floatcascade
// parse() routines. It replaces the legacy `r *= pown(10, e)` step, whose
// pown computation accumulates ULP-level error for large |e|.
//
// Preconditions:
//   - d.valid == true (caller must check)
//   - convert() was called with target_mantissa_bits >= 53 * N + 10
//     so the bigint mantissa has enough explicit bits to feed N rounds
//     plus headroom for round/sticky. distill itself doesn't enforce this;
//     callers select target_mantissa_bits when calling convert().
//
// Postconditions:
//   - When d.is_zero: out[0..N-1] are all zero, and out[0] carries the value's sign: "-0" is
//     {-0.0, 0.0, ...}, as std::strtod gives -0.0 (#2246).
//   - Otherwise: out[0] is the round-to-nearest-double of the full value;
//     out[1] is the round-to-nearest-double of the residual; ...
//     out[N-1] is the round-to-nearest-double of the deepest residual.
//     Each out[i+1] is either 0 or satisfies |out[i+1]| <= ulp(out[i]) / 2.
//   - Components after the value has been exactly expressed are 0.0.
//
// Internal representation: we work with a SIGNED bigint residual. After
// each round-up at extraction, the residual can flip sign briefly; the
// next iteration's component then takes the opposite sign. This is the
// standard cascade canonicalization invariant.
template<unsigned BigBits, unsigned N>
inline void distill(const basic_result<BigBits>& d, double (&out)[N]) {
	for (unsigned i = 0; i < N; ++i) out[i] = 0.0;
	if (d.is_zero) {
		// a zero's sign lives in the leading limb (#2246)
		if (d.negative) out[0] = -0.0;
		return;
	}
	using Big = big_integer<BigBits>;

	// Find MSB position of the magnitude mantissa to anchor the binary scale.
	// The d2b normalization places the mantissa MSB at the bit position that
	// has weight 2^binary_scale.
	int top_msb = detail::msb_position<BigBits>(d.mantissa);
	if (top_msb < 0) return;  // is_zero should have caught this

	// mantissa.bit[k] has weight 2^(binary_scale - top_msb + k).
	const std::int64_t lsb_weight = d.binary_scale - static_cast<std::int64_t>(top_msb);

	// Initialize residual as the signed bigint magnitude.
	Big rem = d.mantissa;
	if (d.negative) rem = -rem;

	const Big zero(0);

	for (unsigned i = 0; i < N; ++i) {
		// Magnitude + sign of the current residual.
		bool neg = (rem < zero);
		Big abs_rem = neg ? -rem : rem;
		int msb = detail::msb_position<BigBits>(abs_rem);
		if (msb < 0) return;  // residual is exactly zero -- remaining out[] stay 0.0

		// Extract top up-to-53 bits of abs_rem at positions [extract_lo, msb].
		int extract_lo = (msb >= 52) ? (msb - 52) : 0;
		// A component in double's subnormal range has fewer than 53 bits: its last one weighs
		// 2^-1074. Cut there, so the one rounding below is the only one. The cut used to stay at
		// 53 bits and std::ldexp rounded the subnormal a second time, without the sticky bits:
		// 2.4703282292062328e-324 (just above half of denorm_min) read as 0, and
		// 1.2351641146031164e-323 (2.5 units plus a little) as 2 units (#2203). With the cut
		// here, the component is exact in double, so the residual below subtracts exactly the
		// value stored. The cut is capped at msb + 2, where nothing is left to extract or round.
		{
			const std::int64_t subnormal_lo = std::int64_t(-1074) - lsb_weight;
			if (subnormal_lo > extract_lo) {
				extract_lo = static_cast<int>((subnormal_lo < msb + 2) ? subnormal_lo : std::int64_t(msb) + 2);
			}
		}
		const int chunk_bits = (msb >= extract_lo) ? (msb - extract_lo + 1) : 0;  // in [0, 53]
		std::uint64_t chunk = 0;
		for (int k = 0; k < chunk_bits; ++k) {
			if (abs_rem.at(static_cast<unsigned>(extract_lo + k))) {
				chunk |= (std::uint64_t{1} << k);
			}
		}

		// Round-to-nearest-even: round_bit is the bit just below the cut;
		// sticky is the OR of all bits further below (in the bigint).
		bool round_bit = (extract_lo > 0 && extract_lo - 1 <= msb)
			? abs_rem.at(static_cast<unsigned>(extract_lo - 1))
			: false;
		bool sticky = detail::any_bit_below<BigBits>(abs_rem, extract_lo - 1);
		// The d2b guard/sticky bits are a tail of the value that lies BELOW position 0 of the
		// bigint, with the value's own sign. While the residual has that sign the tail adds to
		// its magnitude and counts as sticky. Once a round-up has flipped the residual's sign the
		// tail takes magnitude away, so an apparent exact tie in the bigint is below the tie and
		// rounds down. Only the first component used the tail, so a later limb rounded a tie the
		// tail had already broken: 1 + 2^-1075 + 10^-1500 read as {1, 0}, not {1, 2^-1074} (#2226).
		const bool tail = d.guard_bit || d.sticky_bit;
		const bool same_sign = (neg == d.negative);
		bool below_tie = false;
		if (tail) {
			if (same_sign) sticky = true;
			else if (round_bit && !sticky) below_tie = true;
		}
		const bool lsb_set = (chunk & 1u) != 0;
		const bool round_up = round_bit && !below_tie && (sticky || lsb_set);
		if (round_up) {
			++chunk;
			if (chunk == (std::uint64_t{1} << 53)) {
				// Mantissa overflowed: renormalize to 1.0 * 2^(exp+1).
				chunk = std::uint64_t{1} << 52;
				++msb;
				++extract_lo;
			}
		}

		// Construct the component as chunk * 2^(lsb_weight + extract_lo).
		// Clamp the std::ldexp exponent to the int range. For all realistic
		// inputs (|decimal exponent| <= ~308 for IEEE-double-range values)
		// the sum stays well within int, but defending against the extreme
		// case keeps the cast safe under any caller's target_mantissa_bits.
		const std::int64_t exp_check = lsb_weight + static_cast<std::int64_t>(extract_lo);
		double comp;
		{
			constexpr std::int64_t INT_MAX_V = static_cast<std::int64_t>((std::numeric_limits<int>::max)());
			constexpr std::int64_t INT_MIN_V = static_cast<std::int64_t>((std::numeric_limits<int>::min)());
			if (exp_check > INT_MAX_V) {
				comp = std::numeric_limits<double>::infinity();
			} else if (exp_check < INT_MIN_V) {
				comp = 0.0;
			} else {
				comp = std::ldexp(static_cast<double>(chunk), static_cast<int>(exp_check));
			}
		}
		if (neg) comp = -comp;
		out[i] = comp;
		// A component past double's range is the value's overflow: the value rounds to an
		// infinity of its own sign, and the residual against an infinite limb is meaningless.
		// Carrying on gave limbs such as {inf, -inf} for 1e400 in qd, or 5e330 in dd, which
		// sum to NaN and printed "nan" (#2226).
		if (std::isinf(comp)) {
			for (unsigned j = 0; j < N; ++j) out[j] = 0.0;
			out[0] = d.negative ? -std::numeric_limits<double>::infinity()
			                    : std::numeric_limits<double>::infinity();
			return;
		}

		// Subtract the rounded value from rem exactly. Skip the subtraction
		// if any bit position would exceed the bigint's storage; this only
		// triggers when chunk overflow during round-up pushed the MSB past
		// BigBits-1, which means subsequent components were going to be
		// dominated by an already-saturating value anyway.
		Big sub_val(0);
		bool out_of_range = false;
		for (int k = 0; k < 64; ++k) {
			if (chunk & (std::uint64_t{1} << k)) {
				const std::int64_t bit_idx = static_cast<std::int64_t>(extract_lo) + k;
				if (bit_idx < 0 || bit_idx >= static_cast<std::int64_t>(BigBits)) {
					out_of_range = true;
					break;
				}
				sub_val.setbit(static_cast<unsigned>(bit_idx), true);
			}
		}
		if (out_of_range) return;  // further components would be zero anyway
		if (neg) sub_val = -sub_val;
		rem -= sub_val;
	}
}

// ---------------------------------------------------------------------------
// parse_expansion: decimal text to a multi-double of N limbs (dd, qd, floatcascade)
// ---------------------------------------------------------------------------
//
// The mantissa width follows the string. A fixed 53 * N + 20 bits cut the value there, so a
// limb further below the leading one than that was dropped: dd(1, 2^-200) printed exactly, and
// its 201 digits read back as dd(1, 0) (#2226). A residual of the string's value against the
// limbs above it is zero or at least the weight of the string's last digit, so the string's own
// bits (log2(10) per significant digit) plus the last limb's 53 and headroom are enough.
//
// Trailing zeros of the fraction are dropped first: they add nothing to the value, and counted as
// digits they pushed a padded spelling of an ordinary value past the widest working width, where
// the parse is refused.
//
// The width is capped at 4096 - 64 bits. Every limb of an N-double expansion lies in double's
// range, 2^1024 down to 2^-1074, so a mantissa that deep below the leading digit holds every bit
// a limb can take: the extreme {2^1023, 2^-1074} spans 2098. Inputs that need no more than the
// default 2048 bits convert at that width.
//
// Returns false when the text is not a decimal number; out holds the limbs, all zero for zero.
template<unsigned N>
inline bool parse_expansion(std::string_view s, double (&out)[N]) {
	auto scan = sw::universal::string_parse::scan_decimal_float(s);
	for (unsigned i = 0; i < N; ++i) out[i] = 0.0;
	if (!scan.valid) return false;
	// int.frac * 10^exp10 is the value, so dropping a trailing fraction zero leaves exp10 alone;
	// with no fraction left, a trailing integer zero moves into exp10
	while (!scan.frac_part.empty() && scan.frac_part.back() == '0') scan.frac_part.remove_suffix(1);
	while (scan.frac_part.empty() && scan.int_part.size() > 1 && scan.int_part.back() == '0' &&
	       scan.exp10 < (std::numeric_limits<std::int32_t>::max)()) {
		scan.int_part.remove_suffix(1);
		++scan.exp10;
	}
	const std::uint64_t digits = detail::significant_digits(scan);
	const std::uint64_t floorBits = 53u * static_cast<std::uint64_t>(N) + 20u;   // the width this parse had
	std::uint64_t bits = floorBits + (digits * 3402u) / 1024u + 2u;
	constexpr std::uint64_t narrowCap = default_big_bits - 64u;
	constexpr unsigned wide = 2u * default_big_bits;
	if (bits > wide - 64u) bits = wide - 64u;
	// a long string must not go past the widest working width on account of the wider target:
	// the working width grows one for one with the target, so give back the excess, down to the
	// width this parse used to request, which every accepted string fit
	{
		const std::uint64_t need = detail::required_working_bits(scan, static_cast<unsigned>(bits));
		if (need > widest_working_bits) {
			const std::uint64_t excess = need - widest_working_bits;
			bits = (bits > floorBits + excess) ? bits - excess : floorBits;
		}
	}
	if (bits <= narrowCap) {
		const auto d = convert<default_big_bits>(scan, static_cast<unsigned>(bits));
		if (!d.valid) return false;
		distill(d, out);
		return true;
	}
	const auto d = convert<wide>(scan, static_cast<unsigned>(bits));
	if (!d.valid) return false;
	distill(d, out);
	return true;
}

}}}  // namespace sw::universal::decimal_to_binary
