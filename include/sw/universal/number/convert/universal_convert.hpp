#pragma once
// universal_convert.hpp: cross-type conversion functions for Universal number types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// This header provides universal_cast<Target>(source) -- an explicit,
// type-safe conversion between any two Universal number types.
//
// Conversion precision strategy (selected at compile time via if constexpr):
//
//   max(src_precision, tgt_precision) <= 52 bits              ->  double      (exact)
//   max(src_precision, tgt_precision) <= long double fraction  ->  long double (80-bit on x86/x87)
//   narrowing between dd/qd/cfloat past the intermediate        ->  round to odd in it, then once
//   wider, floating-point Target                               ->  a double expansion of the source
//   posit/cfloat source past double's range                    ->  blocktriple, rounded once (#2202)
//   otherwise                                                  ->  long double, or double without it
//
// Note: on MSVC and ARM, long double == double (both 64-bit), so those platforms
// get the same precision as the double path for the wider branch. Where LONG_DOUBLE_SUPPORT is 0
// (MSVC among them) the types leave out their long double conversions, so the wider branch uses
// double as well (#2107).
//
// The double expansion (#2133): past the intermediate's precision, universal_cast<qd>(dd) used to
// keep at most 64 bits on every platform. The source is now split into a sum of doubles, each the
// rounded remainder of the previous ones, with every step checked to reconstruct the source exactly,
// and the target accumulates the parts with at most one rounding, at the last part, so the result is
// the source rounded once in the target's own rounding. A target that holds the source's bits
// receives them all, dd -> qd keeps its 106. A narrowing cast to a target no wider than the
// intermediate rounds to odd in the intermediate and then once to the target (#2149); a narrowing
// cast to a wider target, as qd -> dd, accumulates the parts and is within one unit in the last place
// of the target. A source the split cannot represent exactly (a residual its arithmetic rounds,
// a value outside double's range or at the top of the source's, a NaN or infinity, a zero with its
// sign, a part the target flushes to zero) takes the long double or double path as before, so no
// conversion loses bits it used to keep. An integer or fixed-point target or source keeps that path
// too: a target would round each part on its own, and a source's conversion from double can saturate.
//
// Usage:
//   #include <universal/number/posit/posit.hpp>
//   #include <universal/number/cfloat/cfloat.hpp>
//   #include <universal/number/convert/universal_convert.hpp>
//
//   posit<32,2> p(3.14159);
//   auto c = universal_cast<cfloat<32,8>>(p);   // posit -> cfloat
//   auto q = universal_cast<posit<16,1>>(c);    // cfloat -> posit<16,1>

#include <type_traits>
#include <concepts>
#include <limits>
#include <cmath>
#include <universal/utility/directives.hpp>   // LONG_DOUBLE_SUPPORT
#include <universal/traits/cross_type_traits.hpp>
#include <universal/internal/blocktriple/blocktriple_fwd.hpp>
#include <universal/number/shared/specific_value_encoding.hpp>

namespace sw { namespace universal {

class dd;
class qd;
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating> class cfloat;
template<unsigned nbits, unsigned es, typename bt> class posit;

////////////////////////////////////////////////////////////////////
// detail: precision-aware intermediate cast helpers

namespace detail {

template<typename Float, typename Target, typename Source>
constexpr Target cast_via(const Source& src) noexcept {
	return Target(static_cast<Float>(src));
}

// the fraction bits the long double / double intermediate carries
inline constexpr unsigned intermediate_fraction_bits =
#if LONG_DOUBLE_SUPPORT
	static_cast<unsigned>(std::numeric_limits<long double>::digits - 1);
#else
	52u;
#endif

// The double expansion is an opt-in for binary floating-point types whose every value is an exact
// sum of doubles and whose conversion from a double in range is exact or correctly rounded: dd, qd
// and cfloat. A structural test admits types where that fails and the checks cannot tell (#2133):
//   - an integer source saturates in Source(h) (integer<64>: 2^63 - 1 splits as 2^63, which saturates
//     back), and an unsigned kind's subtraction is domain checked (NaturalNumber 42 - 42 throws);
//   - a logarithmic source is not a finite sum of doubles: Source(double(lns sqrt(2))) rounds back to
//     the same lns, so the split reports one exact part, sqrt(2) to 53 bits;
//   - hfloat truncates and saturates where double(maxpos) rounds up to 2^60, so a saturated part
//     reads as exact.
template<typename T> struct is_binary_expansion_type : std::false_type {};
template<> struct is_binary_expansion_type<dd> : std::true_type {};
template<> struct is_binary_expansion_type<qd> : std::true_type {};
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
struct is_binary_expansion_type<cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>> : std::true_type {};

template<typename Target, typename Source>
concept double_expansion_castable = is_binary_expansion_type<Target>::value && is_binary_expansion_type<Source>::value &&
	std::numeric_limits<Source>::is_specialized && std::numeric_limits<Target>::is_specialized &&
	requires(const Source& s, double d, Target& t) {
		Source(d);
		{ s - s } -> std::convertible_to<Source>;
		{ s + s } -> std::convertible_to<Source>;
		{ s == s } -> std::convertible_to<bool>;
		Target(d);
		t += Target(d);
	};

// src as a sum of doubles, accumulated in Target; false when the split is not exact
template<typename Target, typename Source>
constexpr bool cast_via_double_expansion(const Source& src, Target& out) noexcept {
	constexpr unsigned srcPrec = precision_bits_v<Source>;
	constexpr int maxParts = static_cast<int>(srcPrec / 53u) + 3;
	constexpr double dmax = std::numeric_limits<double>::max();
	// a part at the top of the source's range may saturate in Source(h) and still reconstruct: decline it
	const double sourceTop = static_cast<double>(std::numeric_limits<Source>::max()) * 0.5;
	double parts[maxParts]{};
	int n = 0;
	Source rest = src;
	while (n < maxParts && !rest.iszero()) {
		const double h = static_cast<double>(rest);
		if (!(h >= -dmax && h <= dmax) || h == 0.0) return false;   // NaN, infinity, or underflow
		if (!(h < sourceTop && h > -sourceTop)) return false;        // near the source's max: may saturate
		const Source hs(h);
		const Source next = rest - hs;
		if (!(hs + next == rest)) return false;   // the source's arithmetic rounded the residual
		parts[n++] = h;
		rest = next;
	}
	if (n == 0 || !rest.iszero()) return false;   // a zero keeps its sign on the plain path
	// Every part converts to the target exactly, or the expansion declines: a part that overflows
	// (dd(2^400, -2^340) -> hfloat<6,7> summed maxpos and maxneg to 0) or flushes to 0. When every
	// addition but the last is exact, the result is the source's value rounded once, to nearest. A
	// rounding before the last part leaves the result within one unit in the last place of the target
	// (the parts that follow are each below the rounded sum's last place): it used to decline, but the
	// plain path keeps only the intermediate's 64 or 53 bits, so qd -> dd lost 40 bits for two values
	// in three (#2149). Narrowing casts to a target the intermediate can round once to never get here
	// (cast_round_once), so this happens only for targets wider than the intermediate.
	// a part within a factor of two of the target's max() is declined before it converts: saturation
	// there can round back to h on the way to double
	const double targetTop = static_cast<double>(std::numeric_limits<Target>::max()) * 0.5;
	auto exactPart = [targetTop](double h, Target& part) {
		if (!(h < targetTop && h > -targetTop)) return false;
		part = Target(h);
		return static_cast<double>(part) == h;
	};
	Target t{};
	if (!exactPart(parts[0], t)) return false;
	for (int i = 1; i < n; ++i) {
		Target part{};
		if (!exactPart(parts[i], part)) return false;
		t += part;
	}
	out = t;
	return true;
}

// The two I values around src, for rounding src once at I's precision. Every decision compares
// values of the source type, never a residual: a no-subnormal cfloat flushes src - I(src) to zero
// (cfloat<128,5> holding 1 + 2^-24 + 2^-60), and dd/qd compare limbs, so the source is first put in
// canonical form (qd(1, 2^-23, 2^-24, 0) is 1 + 2^-23 + 2^-24 in non-canonical limbs).
// I(src) only needs to be faithful, one of the two I values around src: a qd's limb sum may round
// twice. false for a zero, a value outside I's normal range, a NaN or an
// infinity, which keep the plain path, the sign of a zero included.
template<typename I, typename Source>
struct intermediate_bracket {
	I h{};               // I(src)
	I next{};            // the I neighbour of h on src's side; == h when src is exact
	bool exact = false;
	bool beyondMid = false, atMid = false;   // where src lies against the midpoint of h and next
};
// the source's value in canonical form, so that its comparisons compare values. dd and qd compare
// limbs, and their raw constructors take limbs unchecked: rebuild the value as the sum of its limbs,
// each a valid one-limb value, which keeps every limb whatever their order (adding zero ran qd's
// addition on qd(2^-60, 1, 2^-24, 0), whose first step requires the larger limb first, and lost
// 2^-60). A cfloat is its value already.
template<typename Source>
Source canonical_value(const Source& src) noexcept {
	if constexpr (std::is_same_v<Source, dd> || std::is_same_v<Source, qd>) {
		constexpr int limbs = std::is_same_v<Source, qd> ? 4 : 2;
		Source s(src[0]);
		for (int i = 1; i < limbs; ++i) s += Source(src[i]);
		return s;
	}
	else {
		return src;
	}
}

template<typename I, typename Source>
bool bracket_in_intermediate(const Source& src, intermediate_bracket<I, Source>& b) noexcept {
	// non-finite values keep the plain path before any source arithmetic: with
	// CFLOAT_THROW_ARITHMETIC_EXCEPTION a signalling NaN operand throws, which would terminate here
	const I h0 = static_cast<I>(src);
	if (!(std::fabs(h0) <= std::numeric_limits<I>::max())) return false;
	const Source s = canonical_value(src);
	const I h = static_cast<I>(s);
	if (!(std::fabs(h) >= std::numeric_limits<I>::min() && std::fabs(h) < std::numeric_limits<I>::max())) return false;
	const Source hs(h);
	if (static_cast<I>(hs) != h) return false;   // h is not a Source value: saturated or out of range
	b.h = h;
	if (hs == s) { b.next = h; b.exact = true; return true; }
	const bool up = hs < s;
	const I next = std::nextafter(h, up ? std::numeric_limits<I>::infinity() : -std::numeric_limits<I>::infinity());
	if (!(std::fabs(next) < std::numeric_limits<I>::max())) return false;
	// src against the midpoint of h and next, without a quantity a no-subnormal cfloat flushes: h + gap / 2
	// flushes the half gap (2^-53 is below cfloat<128,5>'s min normal). Compare src with half of each
	// end where those halves are exact, and 2 src with h + next where they are not (near the source's
	// min normal); the doubled form could overflow at the source's top, where the halves are exact.
	// Exact either way: one bit past I in a source wider than I.
	const Source ns(next);
	if (!(static_cast<I>(ns) == next)) return false;   // next is past the source's range: the plain path
	const Source hHalf = hs * Source(0.5), nHalf = ns * Source(0.5);
	b.next = next;
	if (hHalf + hHalf == hs && nHalf + nHalf == ns) {
		const Source mid = hHalf + nHalf;
		b.atMid = (s == mid);
		b.beyondMid = up ? (mid < s) : (s < mid);
		return true;
	}
	const Source twice = s + s, ends = hs + ns;
	if (!(static_cast<I>(ends) == h + next)) return false;   // overflowed: the plain path
	b.atMid = (twice == ends);
	b.beyondMid = up ? (ends < twice) : (twice < ends);
	return true;
}
template<typename I>
bool last_bit_is_odd(I x) noexcept {
	int e = 0;
	const I scaled = std::ldexp(std::frexp(x, &e), std::numeric_limits<I>::digits);   // the significand as an integer
	return std::fmod(scaled, I(2)) != I(0);
}

// src rounded to odd at I's precision: I(src) when that is exact, otherwise whichever of the two I
// values around src has an odd last bit. A value rounded to odd with at least two bits more than the
// target rounds to the target as src itself would, once, in any rounding, ties included (Boldo and
// Melquiond, "Emulation of FMA and correctly rounded sums: proved algorithms using rounding to odd",
// IEEE TC 2008).
template<typename I, typename Source>
bool round_to_odd_intermediate(const Source& src, I& out) noexcept {
	intermediate_bracket<I, Source> b;
	if (!bracket_in_intermediate<I>(src, b)) return false;
	out = (b.exact || last_bit_is_odd(b.h)) ? b.h : b.next;
	return true;
}

// src rounded to nearest, ties to even, at I's precision, for a target of I's own precision
template<typename I, typename Source>
bool round_to_nearest_intermediate(const Source& src, I& out) noexcept {
	intermediate_bracket<I, Source> b;
	if (!bracket_in_intermediate<I>(src, b)) return false;
	if (b.exact) out = b.h;
	else if (b.atMid) out = last_bit_is_odd(b.h) ? b.next : b.h;
	else out = b.beyondMid ? b.next : b.h;
	return true;
}

// A narrowing cast between binary expansion types that the double or long double intermediate would
// round twice: the intermediate rounds the source to nearest, and the target rounds that again, so a
// value just past a target tie lands on the tie and goes to even (#2149: dd(1 + 2^-24) + dd(2^-100)
// -> cfloat<32,8> gave 1, not 1 + 2^-23). Rounding to odd in the intermediate removes the second
// rounding error when the intermediate has two bits more than the target. A target as precise as
// double that holds every double gets the source rounded to nearest in double, which is final.
// Rounding to odd in long double needs a fixed-precision long double: the IBM double-double long
// double (POWER, 106 digits) is a sum of two doubles, with no fixed last place to make odd, and gcc
// reports it as is_iec559, so it is told apart by its digits.
inline constexpr bool long_double_rounds_to_odd =
#if LONG_DOUBLE_SUPPORT
	std::numeric_limits<long double>::digits != 106;
#else
	false;
#endif

// The target must be a fixed-precision binary format (cfloat): rounding to odd is undone only by a
// target that rounds to a fixed number of bits. dd and qd hold an unevaluated sum of doubles, so
// dd(long double) keeps the odd bit instead of rounding it away: with a binary128 long double
// (aarch64 Linux), qd(1 + 2^-80 + 2^-160 + 2^-240) -> dd gave (1, 2^-80 + 2^-112).
template<typename Target, typename Source>
inline constexpr bool narrowing_round_once_v =
	is_binary_expansion_type<Target>::value && is_binary_expansion_type<Source>::value &&
	!std::is_same_v<Target, dd> && !std::is_same_v<Target, qd> &&
	(precision_bits_v<Source> > 52u) && (precision_bits_v<Source> > precision_bits_v<Target>) &&
	((precision_bits_v<Target> <= 52u)
#if LONG_DOUBLE_SUPPORT
	 || (long_double_rounds_to_odd && precision_bits_v<Source> + 1u > static_cast<unsigned>(std::numeric_limits<long double>::digits) &&
	     precision_bits_v<Target> + 3u <= static_cast<unsigned>(std::numeric_limits<long double>::digits))
#endif
	);

// src rounded to nearest, ties to even, on the grid of p-bit significands (p <= 52), as a double: for
// a target with one bit less than double, where a double round to odd has one spare bit and needs
// two. The bracket comes from
// value comparisons in the source type, as in bracket_in_intermediate. false outside
// [2^-1000, 2^1000], where the grid's binade or the target's range could end: the plain path.
template<typename Source>
bool round_to_nearest_bits(const Source& src, int p, double& out) noexcept {
	const double h0 = static_cast<double>(src);
	if (!(std::fabs(h0) <= std::numeric_limits<double>::max())) return false;   // NaN, infinity
	const Source s = canonical_value(src);
	const bool negative = s < Source(0.0);
	const Source a = negative ? -s : s;   // the magnitude, exact
	const double h = static_cast<double>(a);
	if (!(h >= std::ldexp(1.0, -1000) && h <= std::ldexp(1.0, 1000))) return false;
	int e = 0;
	(void)std::frexp(h, &e);                     // h in [2^(e-1), 2^e)
	double unit = std::ldexp(1.0, e - p);        // the grid's spacing in that binade
	double lo = std::floor(h / unit) * unit;     // the grid point at or below h, exact
	if (a < Source(lo)) {                        // h rounded up onto lo: step down a point
		if (lo == std::ldexp(1.0, e - 1)) unit *= 0.5;   // into the binade below, half the spacing
		lo -= unit;
	}
	const double hi = lo + unit;
	const Source ls(lo), hs(hi);
	// both grid points must be source values: past the source's max(), Source(hi) is infinite, the
	// halves test accepts inf + inf == inf, and the midpoint lost the comparison (cfloat<128,5>
	// 2^16 - 2^-40 -> cfloat<57,5> gave maxpos instead of inf)
	if (!(static_cast<double>(ls) == lo && static_cast<double>(hs) == hi)) return false;
	double r = lo;
	if (!(a == ls)) {
		if (hs < a || a < ls) return false;     // not bracketed: the source's conversion was not faithful
		// a against the midpoint, as in bracket_in_intermediate: halves where they are exact, else
		// 2 a against lo + hi (a no-subnormal source flushes halves near its min normal)
		const Source lHalf = ls * Source(0.5), hHalf = hs * Source(0.5);
		bool above = false, atMid = false;
		if (lHalf + lHalf == ls && hHalf + hHalf == hs) {
			const Source mid = lHalf + hHalf;
			above = mid < a;
			atMid = (a == mid);
		}
		else {
			const Source twice = a + a, ends = ls + hs;
			if (!(static_cast<double>(ends) == lo + hi)) return false;
			above = ends < twice;
			atMid = (twice == ends);
		}
		if (above) r = hi;
		else if (atMid) r = (std::fmod(lo / unit, 2.0) == 0.0) ? lo : hi;
	}
	out = negative ? -r : r;
	return true;
}

// A target without subnormals flushes a value below its min normal to zero before rounding, so a
// source just below min() must not round up to it: cfloat<128,15>(2^-14 - 2^-69) -> cfloat<58,5>
// without subnormals is 0, not 2^-14. The round-to-nearest results r are checked against that rule;
// the round to odd keeps such a value below min() by itself (min() is even, its odd neighbour below).
// true, with out set to the target's own flush of the value, when the rule applies.
template<typename Target, typename Source>
bool flushed_below_target_min(const Source& src, double r, Target& out) noexcept {
	const double dmin = static_cast<double>(std::numeric_limits<Target>::min());
	if (std::fabs(r) != dmin) return false;
	if (!Target(dmin * 0.5).iszero()) return false;   // the target has subnormals there: r stands
	const Source s = canonical_value(src);
	const Source a = (s < Source(0.0)) ? -s : s;
	if (!(a < Source(dmin))) return false;
	out = Target(r * 0.5);   // below min(): the target's flush, sign included
	return true;
}

// Whether every finite value of T lies inside double's range, its lowest bit included: the scale of
// its largest binade is below 1024 and its lowest bit, min_exponent - digits, is at or above double's
// smallest subnormal, 2^-1074. A type outside it, posit<32,6> (maxpos 2^1920) or cfloat<32,12>
// (2^2047), lost its value in the double the cast went through: posit<32,6>(2^1920) -> cfloat<32,12>
// was inf, and cfloat<32,12>(2^-2055) -> posit<32,6> was 0, not minpos (#2202). A type without a
// numeric_limits specialization is assumed to fit, as before.
template<typename T>
constexpr bool fits_double_range() {
	if constexpr (std::is_object_v<T> && !std::is_array_v<T>) {
		if constexpr (std::numeric_limits<T>::is_specialized) {
			return std::numeric_limits<T>::max_exponent <= std::numeric_limits<double>::max_exponent &&
			       std::numeric_limits<T>::min_exponent - std::numeric_limits<T>::digits >=
			           std::numeric_limits<double>::min_exponent - std::numeric_limits<double>::digits;
		}
		else return true;
	}
	else return true;
}
template<typename T>
inline constexpr bool fits_double_range_v = fits_double_range<T>();

// The exact bridge between two binary floating-point types that decompose into a blocktriple and
// round out of one: the source's normalize() gives its sign, scale and every significand bit, and the
// target's convert() rounds that once, at any scale. An opt-in, like is_binary_expansion_type: posit
// and cfloat, whose normalize() is exact at their own fraction width. It carries a value past
// double's range (#2202), where the double intermediate overflows or flushes it.
template<typename T> struct is_blocktriple_bridge_type : std::false_type {};
template<unsigned nbits, unsigned es, typename bt>
struct is_blocktriple_bridge_type<posit<nbits, es, bt>> : std::true_type {};
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
struct is_blocktriple_bridge_type<cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>> : std::true_type {};

// The target rounds a blocktriple to the blocktriple's own fbits (roundingDecision), so the source's
// bits are handed over in a MUL blocktriple of the target's width: 2 * fbits fraction bits below the
// hidden bit, the source's bits below those folded into the lowest as a sticky bit. Handing over the
// source's REP blocktriple rounded at the source's width, and cfloat then masked the extra bits:
// posit<32,6>(1.5) -> cfloat<32,12> was 1 (CodeRabbit on #2208). 2 * fbits >= fbits + 2 keeps the
// round and sticky bits apart, which needs a target with at least 2 fraction bits; a target with one
// is rounded here, to nearest even, and handed over exact (posit<32,6> maxpos -> cfloat<14,12>).
template<typename T> struct is_cfloat_type : std::false_type {};
template<unsigned nbits, unsigned es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating>
struct is_cfloat_type<cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating>> : std::true_type {};

template<typename Target, typename Source>
concept blocktriple_castable = is_blocktriple_bridge_type<Target>::value && is_blocktriple_bridge_type<Source>::value &&
	requires { requires Target::fbits >= 1u; } &&
	requires(const Source& s, Target& t,
	         blocktriple<Source::fbits, BlockTripleOperator::REP, typename Source::BlockType>& r,
	         const blocktriple<Target::fbits, BlockTripleOperator::MUL, typename Target::BlockType>& m) {
		s.normalize(r);
		convert(m, t);
	};

// src rounded once to Target through the blocktriple bridge. false for a zero or a non-finite value,
// which keep the plain path (the double carries a zero's sign, an infinity and a NaN).
template<typename Target, typename Source>
constexpr bool cast_via_blocktriple(const Source& src, Target& out) noexcept {
	if (src.iszero()) return false;
	if constexpr (requires { src.isnar(); }) { if (src.isnar()) return false; }
	if constexpr (requires { src.isnan(); }) { if (src.isnan()) return false; }
	if constexpr (requires { src.isinf(); }) { if (src.isinf()) return false; }
	constexpr int SF = static_cast<int>(Source::fbits);
	constexpr int TF = static_cast<int>(Target::fbits);
	using TB = typename Target::BlockType;
	// the source's own block type: cfloat's wide normalize copies blocks by index, and a narrower
	// block type kept only the low bits of each (CodeRabbit on #2208)
	blocktriple<Source::fbits, BlockTripleOperator::REP, typename Source::BlockType> r;   // hidden bit at SF
	src.normalize(r);
	blocktriple<Target::fbits, BlockTripleOperator::MUL, TB> m;   // hidden bit at the radix, 2 * TF
	m.setnormal();
	m.setsign(r.sign());
	m.setscale(r.scale());
	m.setradix();
	if constexpr (TF >= 2) {
		for (int j = SF; j >= 0; --j) {
			if (!r.test(static_cast<unsigned>(j))) continue;
			const int d = 2 * TF - (SF - j);
			m.setbit(static_cast<unsigned>(d >= 0 ? d : 0));   // below the window: the sticky bit
		}
	}
	else {
		// one fraction bit: no room for both round and sticky bits, so a cfloat target is rounded to
		// nearest even here and handed the exact result. A posit is not: its precision tapers, and a
		// value rounded to one fraction bit can become a tie at a coarser regime (CodeRabbit on #2208).
		if constexpr (!is_cfloat_type<Target>::value) {
			// a posit with one fraction bit spans far less than double: past double's range the
			// value is past its maxpos or below its minpos, and a posit saturates to those
			// (cfloat<32,12>(2^1500) gave NaR through the double's infinity, CodeRabbit on #2208).
			// Inside double's range the plain path rounds once at the posit's own regime.
			if constexpr (requires { Target(SpecificValue::maxpos); out.scale(); }) {
				const Target mp(SpecificValue::maxpos), mn(SpecificValue::minpos);
				if (r.scale() > mp.scale() && r.scale() > 1023) { out = r.sign() ? -mp : mp; return true; }
				if (r.scale() < mn.scale() && r.scale() < -1074) { out = r.sign() ? -mn : mn; return true; }
			}
			return false;
		}
		else {
			const bool f = (SF >= 1) && r.test(static_cast<unsigned>(SF - 1));
			const bool guard = (SF >= 2) && r.test(static_cast<unsigned>(SF - 2));
			bool sticky = false;
			for (int j = SF - 3; j >= 0; --j) sticky = sticky || r.test(static_cast<unsigned>(j));
			constexpr int emin = std::numeric_limits<Target>::min_exponent - 1;   // smallest normal scale
			int scale = r.scale();
			bool frac = false;
			if (scale >= emin) {
				frac = f;
				if (guard && (sticky || f)) {
					if (f) { frac = false; ++scale; }   // 1.1 + ulp carries into 10.0
					else frac = true;
				}
			}
			else if (!Target::hasSubnormals) {
				return false;   // below the normal range of a cfloat without subnormals: its own rule
			}
			else if (scale == emin - 1) {
				// between the one subnormal, 2^(emin-1), and 2^emin: f is the rounding bit and the
				// subnormal is odd, so a set f rounds up, a tie included
				if (f) scale = emin;
			}
			else if (scale == emin - 2) {
				// between 0 and 2^(emin-1): the hidden bit is the rounding bit and 0 is even
				if (!(f || guard || sticky)) return false;   // a tie: zero, which the plain path signs
				scale = emin - 1;
			}
			else {
				return false;   // below half the subnormal: zero
			}
			m.setscale(scale);
			m.setbit(static_cast<unsigned>(2 * TF));   // hidden bit
			if (frac) m.setbit(static_cast<unsigned>(2 * TF - 1));
		}
	}
	convert(m, out);
	return true;
}

template<typename Target, typename Source>
bool cast_round_once(const Source& src, Target& out) noexcept {
	constexpr unsigned tgtPrec = precision_bits_v<Target>;
	if constexpr (tgtPrec + 3u <= 53u) {   // two bits to spare in a double (53 significand bits)
		double o = 0.0;
		if (round_to_odd_intermediate<double>(src, o)) {
			out = Target(o);
			return true;
		}
	}
	else if constexpr (tgtPrec == 52u) {   // double's own precision: one rounding to nearest
		double h = 0.0;
		if (round_to_nearest_intermediate<double>(src, h)) {
			if (flushed_below_target_min(src, h, out)) return true;
			const Target t(h);
			if (static_cast<double>(t) == h) {   // the target holds h: it has double's range there
				out = t;
				return true;
			}
		}
	}
	else if constexpr (tgtPrec == 51u) {
		// one bit less than double: a double round to odd lacks a spare bit, so round onto the target's
		// grid directly. On every platform, not only where long double is missing: Apple arm64 has a
		// long double, but it is a double, with no bits to spare either
		double r = 0.0;
		if (round_to_nearest_bits(src, static_cast<int>(tgtPrec) + 1, r)) {
			if (flushed_below_target_min(src, r, out)) return true;
			const Target t(r);
			if (static_cast<double>(t) == r) {   // the target holds r: it is a normal target value
				out = t;
				return true;
			}
		}
	}
#if LONG_DOUBLE_SUPPORT
	// past double's range or below its normal range, or when double has too few bits: round to odd in
	// a long double that has two bits to spare, when the source is wider than it (narrower sources
	// convert to long double exactly, and the plain path then rounds once)
	if constexpr (long_double_rounds_to_odd && precision_bits_v<Source> + 1u > static_cast<unsigned>(std::numeric_limits<long double>::digits) &&
	              tgtPrec + 3u <= static_cast<unsigned>(std::numeric_limits<long double>::digits)) {
		long double o = 0.0L;
		if (round_to_odd_intermediate<long double>(src, o)) {
			out = Target(o);
			return true;
		}
	}
#endif
	return false;   // the plain path
}

} // namespace detail

////////////////////////////////////////////////////////////////////
// universal_cast: explicit cross-type conversion
//
// Selects double or long double as the intermediate type based on
// the significand widths of Source and Target, determined at compile
// time via if constexpr. This avoids the double bottleneck for types
// whose precision exceeds double's 52-bit significand.

template<typename Target, typename Source>
	requires UniversalNumber<Source> && UniversalNumber<Target>
constexpr Target universal_cast(const Source& src) noexcept {
	// a zero goes through the intermediate as well, which carries its sign: Target{} turned -0 into +0
	// (#2059). precision_bits_v counts fraction bits, without the hidden bit, so <= 52 is what fits
	// a double's 53-bit significand.
	constexpr unsigned srcPrec = precision_bits_v<Source>;
	constexpr unsigned tgtPrec = precision_bits_v<Target>;
	constexpr unsigned maxPrec = (srcPrec > tgtPrec) ? srcPrec : tgtPrec;

	if constexpr (detail::narrowing_round_once_v<Target, Source>) {
		// a narrowing cast the intermediate would round twice: round once through it (#2149). It comes
		// before the double expansion, which declines for most such values and would cost the split
		if (!std::is_constant_evaluated()) {
			Target t{};
			if (detail::cast_round_once<Target>(src, t)) return t;
		}
	}
	if constexpr (maxPrec > detail::intermediate_fraction_bits && detail::double_expansion_castable<Target, Source>) {
		// wider than the intermediate: the double expansion, when the split is exact
		Target t{};
		if (detail::cast_via_double_expansion<Target>(src, t)) return t;
	}
	if constexpr (!detail::fits_double_range_v<Source> && detail::blocktriple_castable<Target, Source>) {
		// past double's range: the double would overflow or flush the value (#2202)
		Target t{};
		if (detail::cast_via_blocktriple<Target>(src, t)) return t;
	}
	if constexpr (maxPrec <= 52u || !LONG_DOUBLE_SUPPORT) {
		// Both types fit within double's 52-bit significand -- exact. Without long double
		// support the types have no long double conversion to go through.
		return detail::cast_via<double, Target>(src);
	}
	else {
		// Use long double (80-bit extended on x86/x87).
		// On MSVC/ARM where long double == double this is the same precision,
		// but the intent is preserved for platforms that support 80-bit.
#if LONG_DOUBLE_SUPPORT
		return detail::cast_via<long double, Target>(src);
#else
		return detail::cast_via<double, Target>(src);   // not reached: the branch above takes it
#endif
	}
}

////////////////////////////////////////////////////////////////////
// universal_assign: in-place cross-type assignment
//
// Same precision-aware intermediate selection as universal_cast.

template<typename Target, typename Source>
	requires UniversalNumber<Source> && UniversalNumber<Target>
constexpr Target& universal_assign(Target& tgt, const Source& src) noexcept {
	constexpr unsigned srcPrec = precision_bits_v<Source>;
	constexpr unsigned tgtPrec = precision_bits_v<Target>;
	constexpr unsigned maxPrec = (srcPrec > tgtPrec) ? srcPrec : tgtPrec;

	if constexpr (detail::narrowing_round_once_v<Target, Source>) {
		if (!std::is_constant_evaluated()) {
			Target t{};
			if (detail::cast_round_once<Target>(src, t)) {
				tgt = t;
				return tgt;
			}
		}
	}
	if constexpr (maxPrec > detail::intermediate_fraction_bits && detail::double_expansion_castable<Target, Source>) {
		Target t{};
		if (detail::cast_via_double_expansion<Target>(src, t)) {
			tgt = t;
			return tgt;
		}
	}
	if constexpr (!detail::fits_double_range_v<Source> && detail::blocktriple_castable<Target, Source>) {
		Target t{};
		if (detail::cast_via_blocktriple<Target>(src, t)) {
			tgt = t;
			return tgt;
		}
	}
	if constexpr (maxPrec <= 52u || !LONG_DOUBLE_SUPPORT) {
		tgt = static_cast<double>(src);
	}
	else {
#if LONG_DOUBLE_SUPPORT
		tgt = static_cast<long double>(src);
#endif
	}
	return tgt;
}

////////////////////////////////////////////////////////////////////
// convert_through_double: lower-level fallback for template contexts
// where concept constraints might interfere with overload resolution.
// Prefer universal_cast in new code.

template<typename Target, typename Source>
constexpr Target convert_through_double(const Source& src) noexcept {
	return Target(static_cast<double>(src));
}

}} // namespace sw::universal
