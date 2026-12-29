#pragma once
// accumulator.hpp: the quire as a pluggable super-accumulator
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A linear-algebra library that lets the caller choose how an inner product is
// accumulated (MTL5's mtl::math::accumulator_traits<Acc, Value>) needs four
// operations on the accumulator: clear it, assign one value, add a product, and
// round the result out once. For a quire these are free functions, found by
// argument-dependent lookup on the quire type, so the library names them and
// Universal defines them, and neither includes the other:
//
//     accumulator_clear(q)                           q = 0
//     accumulator_assign(q, v)                       q = v, exactly
//     accumulator_add_product(q, a, b)               q += a * b (see below)
//     accumulator_value(q, std::type_identity<R>{})  round q to R
//     accumulator_merge(q, other)                    q += other, exactly
//
// With this header, an MTL5 kernel instantiated as, for example,
//
//     using P = posit<32, 2>;
//     mtl::dot<quire<P>, P>(x, y);
//     sparse_lu_solve<quire<P>>(A, x, b);
//
// accumulates in the quire, with no bridge header in between. accumulator_merge
// combines the partial quires of a parallel or distributed reduction exactly, so
// the result doesn't depend on how the terms were split.
//
// What is exact depends on the number type's quire_mul. For posit, bposit,
// takum, cfloat and fixpnt the product is exact, so a sum of products is accumulated
// exactly and rounded once. For lns and dbns, quire_mul forms the product
// through double and rounds it (see lns/fdp.hpp and dbns/fdp.hpp): the
// accumulation of those rounded products is still exact, but each term carries
// one product rounding.
//
// accumulator_value rounds exactly once when the result is the element type
// (quire_resolve), float or double, an integral type (the integer-cast rule), or
// a type convert_to<>() reaches through double rounded to odd (at most 51
// significand bits inside double's range). A wider result type is reached
// through the correctly rounded double, so it may round twice.
//
// The functions apply to quire<NT, capacity, LimbType> whenever NT has an
// ADL-visible quire_mul and quire_resolve, which every Universal number type
// with a quire provides in its fdp.hpp (posit, bposit, takum, cfloat, fixpnt, lns,
// dbns). The element type must be exactly NT. Native float and double quires
// are excluded here: their quire_mul takes built-in types, so argument-
// dependent lookup can't find it from here. native/fdp.hpp, which
// quire/quire.hpp includes, gives them overloads of their own.
//
// Relates to stillwater-sc/mtl5#582

#include <cmath>
#include <concepts>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <universal/number/quire/quire_fwd.hpp>

namespace sw { namespace universal {
template<unsigned nbits, unsigned rbits, typename bt, auto... x> class lns;
template<unsigned nbits, unsigned fbbits, typename bt, auto... x> class dbns;
namespace detail {
	// a logarithmic type rounds its exponent, not a binary significand: a double rounded to odd does
	// not keep its rounding decisions (CodeRabbit on #2208)
	template<typename T> struct is_logarithmic_number : std::false_type {};
	template<unsigned nbits, unsigned rbits, typename bt, auto... x>
	struct is_logarithmic_number<lns<nbits, rbits, bt, x...>> : std::true_type {};
	template<unsigned nbits, unsigned fbbits, typename bt, auto... x>
	struct is_logarithmic_number<dbns<nbits, fbbits, bt, x...>> : std::true_type {};
}
}}

namespace sw { namespace universal {

// Does NT provide the exact product and the single round-out a quire needs?
template<typename NumberType, unsigned capacity, typename LimbType>
concept quire_accumulable = !std::is_arithmetic_v<NumberType> &&
	requires(const NumberType& a, const quire<NumberType, capacity, LimbType>& q) {
		quire_mul(a, a);
		{ quire_resolve(q) } -> std::convertible_to<NumberType>;
	};

/// q = 0
template<typename NumberType, unsigned capacity, typename LimbType>
	requires quire_accumulable<NumberType, capacity, LimbType>
void accumulator_clear(quire<NumberType, capacity, LimbType>& q) {
	q.clear();
}

/// q = v, exactly: v enters the quire as the unrounded product v * 1. A type that cannot hold 1
/// (fixpnt with rbits == nbits: fixpnt<8,8> holds at most 127/256, so 1 wraps to 0 in Modulo and
/// saturates in Saturate, and 0.25 was assigned as 0, #2202) takes the exact products v * 2^-k,
/// 2^k of them, with the largest 2^-k it holds. A type with no conversion from and to double takes
/// the product with its 1.
template<typename NumberType, unsigned capacity, typename LimbType, typename Value>
	requires quire_accumulable<NumberType, capacity, LimbType> && std::same_as<Value, NumberType>
void accumulator_assign(quire<NumberType, capacity, LimbType>& q, const Value& v) {
	q.clear();
	if constexpr (requires(double d, const NumberType& t) { NumberType(d); static_cast<double>(t); }) {
		for (int k = 0; k <= 8; ++k) {
			const double p = std::ldexp(1.0, -k);
			const NumberType scale(p);
			if (static_cast<double>(scale) != p) continue;
			// a saturated scale reads as p in double: fixpnt<64,64> stores 0.5 as 0.5 - 2^-64. Every finite
			// value lies below 2^max_exponent, so 2^-k is held only below it; fixpnt<2,1> holds max() = 0.5
			// itself (CodeRabbit on #2208)
			if constexpr (std::numeric_limits<NumberType>::is_specialized) {
				if (-k >= std::numeric_limits<NumberType>::max_exponent) continue;
			}
			for (int i = 0; i < (1 << k); ++i) q += quire_mul(v, scale);
			return;
		}
	}
	q += quire_mul(v, NumberType(1));   // no power of two down to 2^-8: the product with the type's 1
}

/// q += a * b. The product is exact for posit, bposit, takum, cfloat and fixpnt;
/// lns and dbns round it once in their quire_mul.
template<typename NumberType, unsigned capacity, typename LimbType, typename Value>
	requires quire_accumulable<NumberType, capacity, LimbType> && std::same_as<Value, NumberType>
void accumulator_add_product(quire<NumberType, capacity, LimbType>& q, const Value& a, const Value& b) {
	q += quire_mul(a, b);
}

/// Round a quire to float or double: to nearest, ties to even, once, including
/// gradual underflow. Reads the full quire, so the bits below the target's
/// precision decide the rounding rather than being dropped.
template<typename Real, typename NumberType, unsigned capacity, typename LimbType>
	requires std::is_floating_point_v<Real> && (std::numeric_limits<Real>::digits <= 64)
Real quire_round_to(const quire<NumberType, capacity, LimbType>& q) {
	using Quire = quire<NumberType, capacity, LimbType>;
	if (q.isnan()) return std::numeric_limits<Real>::quiet_NaN();
	if (q.isinf()) return q.sign() ? -std::numeric_limits<Real>::infinity() : std::numeric_limits<Real>::infinity();  // #2019
	if (q.isoverflow()) return q.sign() ? -std::numeric_limits<Real>::infinity() : std::numeric_limits<Real>::infinity();  // past the accumulator (#2094)
	if (q.iszero()) return q.sign() ? -Real(0) : Real(0);
	if constexpr (sizeof(Real) <= 8) {
		// float and double: convert_to rounds limb by limb, once, the same way (#2107, #2202)
		return q.template convert_to<Real>();
	}

	constexpr int digits = std::numeric_limits<Real>::digits;
	constexpr int emin   = std::numeric_limits<Real>::min_exponent - 1;  // scale of the smallest normal
	constexpr int radix  = static_cast<int>(Quire::radix_point);
	const auto& bits = q.accumulator();
	auto bit = [&](int e) {                       // the quire bit of weight 2^e
		int i = e + radix;
		return i >= 0 && i < static_cast<int>(Quire::qbits) && bits.test(static_cast<unsigned>(i));
	};

	const int s = q.scale();                      // weight of the leading one
	// lowest kept weight: digits bits below the leading one, but no finer than
	// the target's subnormal spacing
	int lsb = (s - digits + 1 > emin - digits + 1) ? s - digits + 1 : emin - digits + 1;

	std::uint64_t m = 0;
	for (int e = s; e >= lsb; --e) m = (m << 1) | (bit(e) ? 1u : 0u);
	const bool guard = bit(lsb - 1);
	bool sticky = false;
	for (int e = lsb - 2; e >= -radix && !sticky; --e) sticky = bit(e);
	if (guard && (sticky || (m & 1u))) {
		// a carry out of all-ones is 2^digits: for float and double that still
		// fits in m and converts exactly, but with a 64-bit significand (x87
		// long double) it would wrap, so renormalize to 2^(digits-1) * 2^(lsb+1)
		if (m == std::numeric_limits<std::uint64_t>::max()) {
			m = std::uint64_t(1) << 63;
			++lsb;
		}
		else {
			++m;
		}
	}

	Real r = std::ldexp(static_cast<Real>(m), lsb);  // exact, or overflows to inf
	return q.sign() ? -r : r;
}

/// The round-out. To the element type: quire_resolve, one rounding. To a type with a
/// quire_to(q, type_identity<Result>) found by ADL (fixpnt): that, one rounding. To float or
/// double: quire_round_to, one rounding. To an integral type or a narrow one:
/// convert_to, one rounding. To bool: whether the sum is nonzero. Otherwise through the correctly
/// rounded double, which may round twice.
template<typename NumberType, unsigned capacity, typename LimbType, typename Result>
	requires quire_accumulable<NumberType, capacity, LimbType>
Result accumulator_value(const quire<NumberType, capacity, LimbType>& q, std::type_identity<Result>) {
	if constexpr (std::is_same_v<Result, NumberType>) {
		return quire_resolve(q);
	}
	else if constexpr (requires { quire_to(q, std::type_identity<Result>{}); }) {
		// a number system that reads its own values out of any quire exactly (fixpnt, #2258), found by ADL
		return quire_to(q, std::type_identity<Result>{});
	}
	else if constexpr (std::is_same_v<Result, bool>) {
		return !q.iszero();   // nonzero, also below double's range (CodeRabbit on #2208)
	}
	else if constexpr (std::is_same_v<Result, float> || std::is_same_v<Result, double>) {
		return quire_round_to<Result>(q);
	}
	else if constexpr (std::is_integral_v<Result> ||
	                   (std::numeric_limits<Result>::is_specialized && sizeof(Result) <= 8 && quire_converts_through_double_v<Result> &&
	                    !detail::is_logarithmic_number<Result>::value)) {
		// once: convert_to rounds to odd through double, and Result's rounding of that is correct (a type
		// with numeric_limits, which says it rounds to its own digits; a wrapper of a double would keep
		// the odd bit, CodeRabbit on #2208); an
		// integral Result takes the integer-cast rule from every bit, not a 53-bit double (#2202)
		return q.template convert_to<Result>();
	}
	else {
		// a Result wider than double: through the correctly rounded double, which may round twice
		return static_cast<Result>(quire_round_to<double>(q));
	}
}

/// q += other, exactly: combines the partial quires of a split reduction
template<typename NumberType, unsigned capacity, typename LimbType>
	requires quire_accumulable<NumberType, capacity, LimbType>
void accumulator_merge(quire<NumberType, capacity, LimbType>& q, const quire<NumberType, capacity, LimbType>& other) {
	q += other;
}

}} // namespace sw::universal
