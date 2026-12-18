#pragma once
// mixed_arithmetic.hpp: mixed-type arithmetic operators for Universal number types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// This header provides binary arithmetic operators (+, -, *, /) and
// comparison operators (==, !=, <, <=, >, >=) for mixed Universal
// number type expressions.
//
// Promotion rule (promote_t in traits/cross_type_traits.hpp, #2059): the
// result type is the operand type that covers both operands, ranked by
// dynamic range first, then precision, with a tie-break that does not
// depend on operand order: a + b and b + a have the same type.
//
// Usage:
//   #include <universal/number/posit/posit.hpp>
//   #include <universal/number/cfloat/cfloat.hpp>
//   #include <universal/number/convert/mixed_arithmetic.hpp>
//
//   posit<32,2> p(3.14);
//   cfloat<32,8> c(2.71);
//   auto sum = p + c;    // result type: cfloat<32,8> (max_exponent 128 against posit's 120)

#include <type_traits>
#include <concepts>
#include <bit>
#include <compare>
#include <cstdint>
#include <cmath>
#include <limits>
#include <utility>
#include <universal/traits/cross_type_traits.hpp>
#include <universal/number/convert/universal_convert.hpp>
#include <universal/number/convert/exact_intermediate.hpp>   // the blocktriple intermediate (#2209)

namespace sw { namespace universal {

////////////////////////////////////////////////////////////////////
// Mixed-type arithmetic operators
//
// These are enabled only when:
//   1. Both operands satisfy UniversalNumber
//   2. The operands are different types (same-type ops are handled
//      by each number system's own operators)
//
// Two operand types whose every value a double holds (at most 52 fraction bits, inside its range)
// compute in double, where + - * / of the two is exact or rounded once, and the result is rounded
// to the promoted type. Any other pair is converted to the promoted type with universal_cast, which
// rounds once and keeps a value past double's range, and computes in that type's arithmetic: in
// double, cfloat<32,12>(2^1500) + posit<16,1>(1) overflowed to inf, and dd(1 + 2^-80) times
// cfloat<16,5>(1) lost its low limb (#2202). Converting a narrow pair to the promoted type first
// would round the wider operand before the operation rounds again (posit<32,2> + cfloat<32,8>).
//
// Two operands that normalize exactly into a blocktriple (cfloat, posit, integer, fixpnt), with a
// result cfloat, posit or integer, compute in the blocktriple intermediate instead when the checked
// double route cannot (exact_intermediate.hpp, #2209): both operands exactly, the operation unrounded,
// and one rounding into the result. The promoted type truncated or rounded one operand first:
// integer<1100>(2) * fixpnt<32,16>(0.5) gave 0. detail::mixed_binary and mixed_compound hold the order.

namespace detail {
	// an exact type (integer, fixpnt, rational): converting the other operand into it would truncate a
	// fraction before the operation, integer<64>(2) * fixpnt<32,16>(0.5) gave 0 (CodeRabbit on #2208)
	template<typename T>
	constexpr bool is_exact_type() {
		if constexpr (has_limits_v<T>) return std::numeric_limits<T>::is_exact;
		else return false;
	}

	// significand bits below the leading one: precision_bits_v reads fbits, the fraction alone for a
	// fixed-point type, so fixpnt<64,16> counted 16 and its 63-bit values took the double route
	// (CodeRabbit on #2209); numeric_limits<T>::digits - 1 counts its integer bits as well
	template<typename T>
	inline constexpr unsigned significand_bits_v = [] {
		unsigned b = precision_bits_v<T>;
		if constexpr (has_limits_v<T>) {
			constexpr int d = std::numeric_limits<T>::digits - 1;
			if (d > 0 && static_cast<unsigned>(d) > b) b = static_cast<unsigned>(d);
		}
		return b;
	}();

	// both types fit a double by range and precision. For a binary type every value is then a double, so
	// comparisons are exact in double; an lns value 2^(m / 2^rbits) is not, and its comparisons take
	// the exponent domain first (mixed_compare, CodeRabbit on #2209)
	template<typename T1, typename T2>
	inline constexpr bool exact_in_double_v =
		fits_double_range_v<T1> && fits_double_range_v<T2> &&
		significand_bits_v<T1> <= 52u && significand_bits_v<T2> <= 52u;

	// the arithmetic operators compute in double when every value of both is a double, or when one is
	// an exact type and both lie inside double's range: an exact promoted type would truncate the
	// other's fraction first. Past double's range the promoted type keeps the value: in double,
	// integer<64>(1) + cfloat<32,12>(2^1500) overflowed to inf (CodeRabbit on #2208)
	template<typename T1, typename T2>
	inline constexpr bool computes_in_double_v =
		exact_in_double_v<T1, T2> ||
		((is_exact_type<T1>() || is_exact_type<T2>()) && fits_double_range_v<T1> && fits_double_range_v<T2>);

	// an infinity of T, told apart from a finite value past double's range, which also reads as inf
	template<typename T>
	constexpr bool is_infinite(const T& v) noexcept {
		if constexpr (requires { v.isinf(); }) return v.isinf();
		else return false;
	}

	// operands of at most 52 fraction bits and a result of at most 50: double holds every value of either
	// operand inside its range, so a
	// pair of such values computes in double, as before #2202, where the promoted type would round the
	// narrower-range operand first: cfloat<16,12>(1) - cfloat<16,5>(1.0625) gave 0, as cfloat<16,12>
	// has 3 fraction bits (CodeRabbit on #2208). An inexact double result is rounded to odd from its
	// exact error, so the result type's rounding of it is the single correct one (that needs 2 bits
	// more than the result type: 50 + 2 <= 52; the operands only need to be doubles). A value past double's range, a result that overflows
	// or underflows it, or a zero divisor (the type's own division signals it) takes the promoted type.
	template<typename T1, typename T2, typename R>
	inline constexpr bool narrow_values_v =
		significand_bits_v<T1> <= 52u && significand_bits_v<T2> <= 52u && significand_bits_v<R> <= 50u;

	// a modular type wraps a result past its range and keeps the bits below the double's last place,
	// where round-to-odd puts its sticky bit, so an odd-rounded double does not round into it once:
	// fixpnt<32,4,Modulo> * fixpnt<31,4,Modulo>, 2^26 + 1/16 times 2^25 + 1/16, gave 6291456.5, not
	// 6291456 (CodeRabbit on #2263). Inside its range a fixed-point type of at most 50 significand bits
	// rounds two bits above the double's last place, and a saturating one clamps.
	template<typename T>
	inline constexpr bool wraps_v = [] {
		if constexpr (has_limits_v<T>) return std::numeric_limits<T>::is_modulo;
		else return false;
	}();

	// whether v is exactly the double d; an infinity only from an infinite v: a saturating cfloat's maxpos
	// converts to inf and saturates back to maxpos (CodeRabbit on #2208)
	template<typename T>
	constexpr bool exact_double(const T& v, double& d) {
		// a type without a constructor from double or an ==: no round trip to check, so no shortcut
		// (the round trip sits in the else branch: statements after an if constexpr are instantiated)
		if constexpr (!requires(double x, const T& t) { { T(x) == t } -> std::convertible_to<bool>; }) {
			return false;
		}
		else {
			d = static_cast<double>(v);
			if (d != d) return true;   // NaN, NaR: double propagates it
			constexpr double inf = std::numeric_limits<double>::infinity();
			if (d == inf || d == -inf) return is_infinite(v);
			return T(d) == v;
		}
	}

	// a and b split into high and low halves (Veltkamp), and the exact error of a * b - p (Dekker)
	constexpr double two_product_error(double a, double b, double p) {
		constexpr double splitter = 134217729.0;   // 2^27 + 1
		const double ta = splitter * a, ah = ta - (ta - a), al = a - ah;
		const double tb = splitter * b, bh = tb - (tb - b), bl = b - bh;
		return ((ah * bh - p) + ah * bl + al * bh) + al * bl;
	}

	template<char op, typename T1, typename T2>
	constexpr bool op_in_double(const T1& a, const T2& b, double& r) {
		double da{}, db{};
		if (!exact_double(a, da) || !exact_double(b, db)) return false;
		constexpr double inf = std::numeric_limits<double>::infinity();
		auto finite = [](double x) { return x > -inf && x < inf; };
		auto mag = [](double x) { return x < 0.0 ? -x : x; };
		// a NaN takes the type's own operator, which signals a signaling NaN (CodeRabbit on #2208)
		if (da != da || db != db) return false;
		if (!finite(da) || !finite(db)) {   // infinite operands: as double gives them
			switch (op) {
			case '+': r = da + db; break;
			case '-': r = da - db; break;
			case '*': r = da * db; break;
			default:  if (db == 0.0) return false; r = da / db; break;
			}
			return true;
		}
		if (op == '/' && db == 0.0) return false;
		// The Dekker split overflows near double's top, and its error terms underflow near its bottom: a
		// tiny operand read as exact. * and / scale both operands into [1, 2) by exact powers of two,
		// compute there, and scale the result back, which is exact while it stays a normal double; a
		// result that leaves the normal range declines. cfloat(1.5 * 2^-1000) * cfloat(1.0625) used to
		// decline and round 1.0625 to a narrow promoted type first (#2209).
		// a zero operand: the signed zero (or 0 / b), before any residual, whose split of a huge other
		// operand would overflow to a NaN error and move the zero to 2^-1074 (CodeRabbit on #2209)
		if ((op == '*' || op == '/') && (da == 0.0 || db == 0.0)) {
			r = (op == '*') ? da * db : da / db;
			return true;
		}
		int shift = 0;   // the result is r * 2^shift
		constexpr double hi = 0x1p995, lo = 0x1p-969;   // a constant expression has no frexp: these bounds
		if (op == '*' || op == '/') {
			if (std::is_constant_evaluated()) {
				if (mag(da) > hi || mag(db) > hi) return false;
				if (mag(da) < lo || mag(db) < lo) return false;
			}
			else {
				int ea = 0, eb = 0;
				da = std::frexp(da, &ea) * 2.0;   // [1, 2): exact
				db = std::frexp(db, &eb) * 2.0;
				shift = (op == '*') ? (ea - 1) + (eb - 1) : (ea - 1) - (eb - 1);
			}
		}
		double err = 0.0;
		switch (op) {
		case '+': case '-': {
			const double bb = (op == '+') ? db : -db;
			r = da + bb;
			const double bv = r - da, av = r - bv;
			err = (da - av) + (bb - bv);   // TwoSum: r + err == da + bb exactly
			break;
		}
		case '*':
			r = da * db;
			if (std::is_constant_evaluated() && r != 0.0 && mag(r) < lo) return false;
			err = two_product_error(da, db, r);
			break;
		default: {
			r = da / db;
			if (std::is_constant_evaluated() && ((r != 0.0 && mag(r) < lo) || mag(r) > hi)) return false;
			const double pe = two_product_error(r, db, r * db);
			const double rem = (da - r * db) - pe;   // da - r * db, exactly
			err = (db < 0.0) ? -rem : rem;            // the sign of da / db - r
			break;
		}
		}
		if (!finite(r)) return false;                                                // overflow
		if (r != 0.0 && mag(r) < std::numeric_limits<double>::min()) return false;   // subnormal
		if (r == 0.0 && (op == '*' || op == '/') && da != 0.0 && db != 0.0) return false;   // underflow
		if (err != 0.0) {
			// round to odd: an even r moves one ulp toward the exact value
			std::uint64_t u = std::bit_cast<std::uint64_t>(r);
			if ((u & 1u) == 0u) {
				const bool away = (r > 0.0) == (err > 0.0);   // the exact value is farther from zero
				u = away ? u + 1u : u - 1u;
				r = std::bit_cast<double>(u);
			}
		}
		if (shift != 0) {
			// r is in [0.5, 4): back to its binade, exactly while the result is a normal double
			int er = 0;
			(void)std::frexp(r, &er);
			const long long e = static_cast<long long>(er) + shift;   // r * 2^shift lies in [2^(e-1), 2^e)
			if (e > std::numeric_limits<double>::max_exponent) return false;        // overflow
			if (e - 1 < std::numeric_limits<double>::min_exponent - 1) return false;   // below the normals
			r = std::ldexp(r, shift);
		}
		return true;
	}


	template<typename R, typename T>
	constexpr R to_promoted(const T& v) noexcept {
		if constexpr (std::is_same_v<R, T>) return v;
		else return universal_cast<R>(v);
	}

	// x against y, exactly, for x of the promoted type R. y is converted to R; universal_cast rounds
	// monotonically, so a y that lands off x orders as its rounding does. When it lands on x, y is
	// compared in its own type with x converted back to it, which is x itself when Y holds x.
	template<typename R, typename Y>
	constexpr std::partial_ordering compare_promoted(const R& x, const Y& y) noexcept {
		const double dx = static_cast<double>(x), dy = static_cast<double>(y);
		if (dx != dx || dy != dy) return std::partial_ordering::unordered;   // NaN, NaR
		// an infinity orders before any conversion: posit has none, and cfloat(+inf) became NaR, which
		// orders below every posit (CodeRabbit on #2208)
		const bool xi = is_infinite(x), yi = is_infinite(y);
		if (xi || yi) {
			const int xs = xi ? (x.sign() ? -1 : 1) : 0, ys = yi ? (y.sign() ? -1 : 1) : 0;
			return xs <=> ys;
		}
		const R ry = universal_cast<R>(y);
		if (x < ry) return std::partial_ordering::less;
		if (ry < x) return std::partial_ordering::greater;
		if (!(x == ry)) return std::partial_ordering::unordered;
		// y rounded onto x. Where both are finite doubles that differ, their order is the values'
		// (rounding to double is monotone): the conversion back to Y may saturate, and fixpnt<32,16>
		// maxpos = 32768 - 2^-16 against cfloat<16,12>(32768) read as equal (CodeRabbit on #2208)
		const double inf = std::numeric_limits<double>::infinity();
		if (dx != dy && dx > -inf && dx < inf && dy > -inf && dy < inf) return dx <=> dy;
		// x converted back onto the end of Y's range may be a saturation, not x. Every finite Y lies at
		// or below 2^max_exponent in magnitude, so an x whose leading bit is past it lies past Y's end;
		// at it, x does too when Y's end lies below 2^max_exponent: fixpnt<64,16> maxpos is 2^47 - 2^-16,
		// and cfloat<16,12>(2^47) rounds from it and saturates back to it, with one double. lns<8,0>
		// holds 2^63 itself, with max_exponent 63; a Y of at most 53 digits says so exactly in double,
		// and a wider one (fixpnt, integer, posit) ends below 2^max_exponent (CodeRabbit on #2208)
		// zero has no scale to test against Y's ends: cfloat's -0 reports scale -1, and compared below
		// fixpnt<.,.>(0) (CodeRabbit on #2208); x == ry already, so the conversion back decides it
		if constexpr (std::numeric_limits<Y>::is_specialized && requires { x.scale(); x.iszero(); }) {
		  if (!x.iszero()) {
			constexpr int me = std::numeric_limits<Y>::max_exponent;
			const Y top = std::numeric_limits<Y>::max(), bottom = std::numeric_limits<Y>::lowest();
			// whether the end is 2^me itself: exactly in double for a Y of at most 53 digits; a wider Y
			// reaches it only with a two's complement lowest(), a power of two, which double holds
			auto endIsPow2 = [](const Y& end, bool isBottom) {
				if constexpr (me < 1024) {
					const double d = std::fabs(static_cast<double>(end));
					if (d != std::ldexp(1.0, me)) return false;
					return std::numeric_limits<Y>::digits <= 53 || isBottom;
				}
				else return false;
			};
			auto pastEnd = [&](const Y& end, bool isBottom) {
				const int sx = x.scale();
				if (sx > me) return true;
				if (sx < me) return false;
				return !endIsPow2(end, isBottom) || std::fabs(dx) > std::ldexp(1.0, me);
			};
			// whatever the conversion back gave: it saturates to the end, or wraps in Modulo, where
			// fixpnt<64,16> took cfloat<16,12>(2^47) to -2^47 (CodeRabbit on #2208)
			if (!x.sign() && pastEnd(top, false)) return std::partial_ordering::greater;
			if (x.sign() && pastEnd(bottom, true)) return std::partial_ordering::less;
			// x at an end that is 2^me itself (lns maxpos, a two's complement lowest()): x == ry and
			// |ry| <= 2^me make x exactly that end, and the conversion back may saturate short of it
			// (integer<64> clamps -2^63 to -(2^63 - 1), CodeRabbit on #2208): compare y with the end
			if (x.scale() == me) {
				if (!x.sign() && endIsPow2(top, false)) return (y == top) ? std::partial_ordering::equivalent : std::partial_ordering::greater;
				if (x.sign() && endIsPow2(bottom, true)) return (y == bottom) ? std::partial_ordering::equivalent : std::partial_ordering::less;
			}
		  }
		}
		const Y xy = universal_cast<Y>(x);
		if (xy < y) return std::partial_ordering::less;
		if (y < xy) return std::partial_ordering::greater;
		return std::partial_ordering::equivalent;
	}

	// two blocktriple-bridge types (posit, cfloat) compare from their normalized forms, with no
	// conversion that could round, overflow or flush either one: a cfloat with too few fraction bits
	// for the bridge converted through double, and 2^1600 compared below 2^1500 (CodeRabbit on #2208)
	template<typename T1, typename T2>
	concept bridge_comparable = is_blocktriple_bridge_type<T1>::value && is_blocktriple_bridge_type<T2>::value &&
		requires(const T1& a, const T2& b,
		         blocktriple<T1::fbits, BlockTripleOperator::REP, typename T1::BlockType>& ra,
		         blocktriple<T2::fbits, BlockTripleOperator::REP, typename T2::BlockType>& rb) {
			a.normalize(ra);
			b.normalize(rb);
		};

	template<typename T1, typename T2>
	constexpr std::partial_ordering bridge_compare(const T1& a, const T2& b) noexcept {
		const double da = static_cast<double>(a), db = static_cast<double>(b);
		if (da != da || db != db) return std::partial_ordering::unordered;   // NaN, NaR
		auto signum = [](const auto& v) { return v.iszero() ? 0 : (v.sign() ? -1 : 1); };
		const int sa = signum(a), sb = signum(b);
		if (sa != sb) return sa <=> sb;
		if (sa == 0) return std::partial_ordering::equivalent;
		const bool ia = is_infinite(a), ib = is_infinite(b);
		int mag = 0;   // |a| against |b|
		if (ia || ib) mag = (ia ? 1 : 0) - (ib ? 1 : 0);
		else {
			constexpr int F1 = static_cast<int>(T1::fbits), F2 = static_cast<int>(T2::fbits);
			blocktriple<T1::fbits, BlockTripleOperator::REP, typename T1::BlockType> ra;
			blocktriple<T2::fbits, BlockTripleOperator::REP, typename T2::BlockType> rb;
			a.normalize(ra);
			b.normalize(rb);
			if (ra.scale() != rb.scale()) mag = (ra.scale() > rb.scale()) ? 1 : -1;
			else {
				const int n = (F1 > F2) ? F1 : F2;
				for (int k = 0; k <= n && mag == 0; ++k) {   // from the hidden bit down
					const bool x = (k <= F1) && ra.test(static_cast<unsigned>(F1 - k));
					const bool y = (k <= F2) && rb.test(static_cast<unsigned>(F2 - k));
					if (x != y) mag = x ? 1 : -1;
				}
			}
		}
		return (sa > 0) ? (mag <=> 0) : (0 <=> mag);
	}

	// 0 / b, b regular: a zero of R with the quotient's sign (0 for a type without a signed zero)
	template<typename R, typename T1, typename T2>
	constexpr R zero_quotient(const T1& a, const T2& b) {
		R z = to_promoted<R>(a);
		if (b.sign()) z = -z;
		return z;
	}

	// a op= b in the left type's own compound operator: an accumulator may define += without +
	// (CodeRabbit on #2209)
	// the converted operand is a temporary, passed on as one: an op= taking X&& alone keeps compiling
	template<char op, typename X>
	constexpr void apply_compound(X& a, X&& b) {
		if constexpr (op == '+') a += std::move(b);
		else if constexpr (op == '-') a -= std::move(b);
		else if constexpr (op == '*') a *= std::move(b);
		else a /= std::move(b);
	}

	template<char op, typename X>
	constexpr X apply_op(const X& a, const X& b) {
		if constexpr (op == '+') return a + b;
		else if constexpr (op == '-') return a - b;
		else if constexpr (op == '*') return a * b;
		else return a / b;
	}

	// lhs op rhs, rounded once to the promoted type:
	//   - two blocktriple sources (cfloat, posit, integer, fixpnt) with a result the intermediate rounds
	//     into (cfloat, posit, integer): in double when the checked route is exact, otherwise in the
	//     blocktriple intermediate (#2209). The promoted type truncated or rounded one operand first:
	//     integer<1100>(2) * fixpnt<32,16>(0.5) gave 0, and integer<64> times fixpnt went through a double
	//     that does not hold every integer<64>;
	//   - otherwise in double when double holds both values, or for an exact type inside double's range,
	//     then the checked double route,
	//     then the promoted type. Zeros, infinities, NaN and a zero divisor take the promoted type, whose
	//     own operator gives them their meaning.
	template<char op, typename T1, typename T2>
	constexpr promote_t<T1, T2> mixed_binary(const T1& lhs, const T2& rhs) {
		using Result = promote_t<T1, T2>;
		if constexpr (triple_pair_v<Result, T1, T2>) {
			if constexpr (narrow_values_v<T1, T2, Result>) {
				double r{};
				if (op_in_double<op>(lhs, rhs, r)) return Result(r);
			}
			if (takes_triple<Result>(lhs, rhs)) return op_in_triple<op, Result>(lhs, rhs);
			// 0 / b for a nonzero b: the signed zero. The promoted type could turn b into a zero divisor:
			// integer<64>(0) / fixpnt<32,16>(0.5) truncated 0.5 to 0 and divided by it (CodeRabbit on #2209)
			if constexpr (op == '/') { if (lhs.iszero() && is_regular(rhs)) return zero_quotient<Result>(lhs, rhs); }
			return apply_op<op>(to_promoted<Result>(lhs), to_promoted<Result>(rhs));
		}
		else if constexpr (computes_in_double_v<T1, T2>) {
			// exact_in_double_v included: the values are doubles, and the double result rounds into Result,
			// rounded to odd first where the result type is narrow enough, so it rounds once (#2260). Not
			// for a modular result type (wraps_v)
			if constexpr (narrow_values_v<T1, T2, Result> && !wraps_v<Result>) {
				double r{};
				if (op_in_double<op>(lhs, rhs, r)) return Result(r);
			}
			return Result(apply_op<op>(static_cast<double>(lhs), static_cast<double>(rhs)));
		}
		else {
			if constexpr (narrow_values_v<T1, T2, Result>) {
				double r{};
				if (op_in_double<op>(lhs, rhs, r)) return Result(r);
			}
			return apply_op<op>(to_promoted<Result>(lhs), to_promoted<Result>(rhs));
		}
	}

	// lhs op= rhs, rounded once to the left's type. Two sources with a left type the intermediate rounds
	// into compute as the binary operators do; integer<64> *= fixpnt<32,16>(0.5) converted 0.5 to the
	// integer first and gave 0 (#2209). Other pairs as before: the right operand is converted to the left's
	// type, through double for two types that fit one, with universal_cast otherwise, which keeps a value
	// past double's range, then the left type's own operator. Computing in the promoted type would round
	// the left operand first: dd(1 + 2^-80) += cfloat<32,12>(0) lost the low limb, as promote_t ranks
	// cfloat<32,12> above dd by range (CodeRabbit on #2208).
	template<char op, typename T1, typename T2>
	constexpr void mixed_compound(T1& lhs, const T2& rhs) {
		// a source pair inside double's range too: integer<32> *= fixpnt<32,16>(0.5) converted 0.5 to the
		// integer first and gave 0 (CodeRabbit on #2209)
		if constexpr (triple_pair_v<T1, T1, T2>) {
			if constexpr (narrow_values_v<T1, T2, T1>) {
				double r{};
				if (op_in_double<op>(lhs, rhs, r)) { lhs = T1(r); return; }
			}
			if (takes_triple<T1>(lhs, rhs)) { lhs = op_in_triple<op, T1>(lhs, rhs); return; }
			if constexpr (op == '/') { if (lhs.iszero() && is_regular(rhs)) { lhs = zero_quotient<T1>(lhs, rhs); return; } }
			apply_compound<op>(lhs, to_promoted<T1>(rhs));
		}
		else if constexpr (computes_in_double_v<T1, T2>) {
			// the operation in double, rounded once into the left type: converting the right operand
			// first rounded it twice. cfloat<8,6> has one fraction bit, which the intermediate does not
			// round into (triple_target), and cfloat<8,6>(-24) -= cfloat<9,6>(56) rounded 56 to 64 and
			// -88 to -96, not -80 to -64 (#2260). NaN, a zero divisor and a result outside double's normal
			// range, which op_in_double declines, and infinite operands keep the left type's own operator,
			// as before: fixpnt<8,4,Saturate>(-1) += binary16(inf) is -1 + maxpos = 6.9375, and the double
			// route gave maxpos 7.9375 (CodeRabbit on #2263). Not for a modular left type (wraps_v).
			if constexpr (narrow_values_v<T1, T2, T1> && !wraps_v<T1>) {
				double r{};
				if (!is_infinite(lhs) && !is_infinite(rhs) && op_in_double<op>(lhs, rhs, r)) { lhs = T1(r); return; }
			}
			apply_compound<op>(lhs, T1(static_cast<double>(rhs)));
		}
		else {
			if constexpr (narrow_values_v<T1, T2, T1>) {
				double r{};
				if (op_in_double<op>(lhs, rhs, r)) { lhs = T1(r); return; }
			}
			apply_compound<op>(lhs, to_promoted<T1>(rhs));
		}
	}

	// lhs against rhs. Two types whose values all fit a double compare there, exactly, as do pairs with
	// an exact type (as before); others compare in the promoted type, which keeps their range: in double, cfloat<32,12>(2^1500) and
	// posit<32,6>(2^1600) were both inf and compared equal (#2202).
	template<typename T1, typename T2>
	constexpr std::partial_ordering mixed_compare(const T1& lhs, const T2& rhs) noexcept {
		// double only where it holds both exactly: integer<64>(2^53 + 1) == cfloat<32,8>(2^53) read as
		// equal through double (CodeRabbit on #2208); the promoted compare tells them apart
		if constexpr ((is_lns_type<T1>::value && triple_source_v<T2>) || (triple_source_v<T1> && is_lns_type<T2>::value)) {
			// an lns in the exponent domain: lns<24,0>(2^1100) against cfloat<32,12>(2^1100) went through
			// double, where the lns overflowed, and the two compared unordered; inside double's range the
			// double image of 2^(m / 2^rbits) is rounded, and a wide cfloat holds it (#2209)
			std::partial_ordering order = std::partial_ordering::unordered;
			if constexpr (is_lns_type<T1>::value) { if (lns_compare(lhs, rhs, order)) return order; }
			else { if (lns_compare(rhs, lhs, order)) return 0 <=> order; }
			// undecided within lns_compare_bits of the squares: unordered, never a false equality. A double
			// or promoted image of the lns is rounded, and the other operand can hold it (CodeRabbit on #2209)
			return std::partial_ordering::unordered;
		}
		else if constexpr (exact_in_double_v<T1, T2>) {
			return static_cast<double>(lhs) <=> static_cast<double>(rhs);
		}
		else if constexpr (bridge_comparable<T1, T2>) {
			return bridge_compare(lhs, rhs);
		}
		else if constexpr (triple_source_v<T1> && triple_source_v<T2>) {
			// from the normalized forms, no conversion: an integer past double's range against a fixpnt
			// went through the promoted integer, which truncated the fixpnt's fraction (#2209)
			return source_compare(lhs, rhs);
		}
		else {
			using R = promote_t<T1, T2>;
			if constexpr (std::is_same_v<R, T1>) return compare_promoted(lhs, rhs);
			else return 0 <=> compare_promoted(rhs, lhs);
		}
	}
}  // namespace detail

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr promote_t<T1, T2> operator+(const T1& lhs, const T2& rhs) {
	return detail::mixed_binary<'+'>(lhs, rhs);
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr promote_t<T1, T2> operator-(const T1& lhs, const T2& rhs) {
	return detail::mixed_binary<'-'>(lhs, rhs);
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr promote_t<T1, T2> operator*(const T1& lhs, const T2& rhs) {
	return detail::mixed_binary<'*'>(lhs, rhs);
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr promote_t<T1, T2> operator/(const T1& lhs, const T2& rhs) {
	return detail::mixed_binary<'/'>(lhs, rhs);
}

////////////////////////////////////////////////////////////////////
// Mixed-type comparison operators: exact (detail::mixed_compare)

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr bool operator==(const T1& lhs, const T2& rhs) {
	return detail::mixed_compare(lhs, rhs) == 0;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr bool operator!=(const T1& lhs, const T2& rhs) {
	return !(detail::mixed_compare(lhs, rhs) == 0);
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr bool operator<(const T1& lhs, const T2& rhs) {
	return detail::mixed_compare(lhs, rhs) < 0;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr bool operator<=(const T1& lhs, const T2& rhs) {
	return detail::mixed_compare(lhs, rhs) <= 0;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr bool operator>(const T1& lhs, const T2& rhs) {
	return detail::mixed_compare(lhs, rhs) > 0;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr bool operator>=(const T1& lhs, const T2& rhs) {
	return detail::mixed_compare(lhs, rhs) >= 0;
}

////////////////////////////////////////////////////////////////////
// Mixed-type compound assignment operators: rounded once to the left's type (detail::mixed_compound)

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr T1& operator+=(T1& lhs, const T2& rhs) {
	detail::mixed_compound<'+'>(lhs, rhs);
	return lhs;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr T1& operator-=(T1& lhs, const T2& rhs) {
	detail::mixed_compound<'-'>(lhs, rhs);
	return lhs;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr T1& operator*=(T1& lhs, const T2& rhs) {
	detail::mixed_compound<'*'>(lhs, rhs);
	return lhs;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr T1& operator/=(T1& lhs, const T2& rhs) {
	detail::mixed_compound<'/'>(lhs, rhs);
	return lhs;
}

}} // namespace sw::universal
