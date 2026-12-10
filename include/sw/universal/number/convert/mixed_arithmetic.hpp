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
#include <compare>
#include <universal/traits/cross_type_traits.hpp>
#include <universal/number/convert/universal_convert.hpp>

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

namespace detail {
	// an exact type (integer, fixpnt, rational): converting the other operand into it would truncate a
	// fraction before the operation, integer<64>(2) * fixpnt<32,16>(0.5) gave 0 (CodeRabbit on #2208)
	template<typename T>
	constexpr bool is_exact_type() {
		if constexpr (has_limits_v<T>) return std::numeric_limits<T>::is_exact;
		else return false;
	}

	// every value of T1 and of T2 is a double, or one of them is an exact type: the operators compute
	// in double, as they did before #2202
	template<typename T1, typename T2>
	inline constexpr bool computes_in_double_v =
		(fits_double_range_v<T1> && fits_double_range_v<T2> &&
		 precision_bits_v<T1> <= 52u && precision_bits_v<T2> <= 52u) ||
		is_exact_type<T1>() || is_exact_type<T2>();

	// an infinity of T, told apart from a finite value past double's range, which also reads as inf
	template<typename T>
	constexpr bool is_infinite(const T& v) noexcept {
		if constexpr (requires { v.isinf(); }) return v.isinf();
		else return false;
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
		const Y xy = universal_cast<Y>(x);
		if (xy < y) return std::partial_ordering::less;
		if (y < xy) return std::partial_ordering::greater;
		return std::partial_ordering::equivalent;
	}

	// lhs against rhs. Two types whose values all fit a double compare there, exactly, as do pairs with
	// an exact type (as before); others compare in the promoted type, which keeps their range: in double, cfloat<32,12>(2^1500) and
	// posit<32,6>(2^1600) were both inf and compared equal (#2202).
	template<typename T1, typename T2>
	constexpr std::partial_ordering mixed_compare(const T1& lhs, const T2& rhs) noexcept {
		if constexpr (computes_in_double_v<T1, T2>) {
			return static_cast<double>(lhs) <=> static_cast<double>(rhs);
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
	using Result = promote_t<T1, T2>;
	if constexpr (detail::computes_in_double_v<T1, T2>) return Result(static_cast<double>(lhs) + static_cast<double>(rhs));
	else return detail::to_promoted<Result>(lhs) + detail::to_promoted<Result>(rhs);
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr promote_t<T1, T2> operator-(const T1& lhs, const T2& rhs) {
	using Result = promote_t<T1, T2>;
	if constexpr (detail::computes_in_double_v<T1, T2>) return Result(static_cast<double>(lhs) - static_cast<double>(rhs));
	else return detail::to_promoted<Result>(lhs) - detail::to_promoted<Result>(rhs);
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr promote_t<T1, T2> operator*(const T1& lhs, const T2& rhs) {
	using Result = promote_t<T1, T2>;
	if constexpr (detail::computes_in_double_v<T1, T2>) return Result(static_cast<double>(lhs) * static_cast<double>(rhs));
	else return detail::to_promoted<Result>(lhs) * detail::to_promoted<Result>(rhs);
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr promote_t<T1, T2> operator/(const T1& lhs, const T2& rhs) {
	using Result = promote_t<T1, T2>;
	if constexpr (detail::computes_in_double_v<T1, T2>) return Result(static_cast<double>(lhs) / static_cast<double>(rhs));
	else return detail::to_promoted<Result>(lhs) / detail::to_promoted<Result>(rhs);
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
// Mixed-type compound assignment operators
//
// Two types that fit a double: the right operand converted to the left's type, then the left type's
// own operator, as before. Any other pair: a op= b is a = a op b, computed in the promoted type as
// the binary operator is, and rounded to the left operand's type.

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr T1& operator+=(T1& lhs, const T2& rhs) {
	if constexpr (detail::computes_in_double_v<T1, T2>) lhs += T1(static_cast<double>(rhs));
	else lhs = detail::to_promoted<T1>(lhs + rhs);
	return lhs;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr T1& operator-=(T1& lhs, const T2& rhs) {
	if constexpr (detail::computes_in_double_v<T1, T2>) lhs -= T1(static_cast<double>(rhs));
	else lhs = detail::to_promoted<T1>(lhs - rhs);
	return lhs;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr T1& operator*=(T1& lhs, const T2& rhs) {
	if constexpr (detail::computes_in_double_v<T1, T2>) lhs *= T1(static_cast<double>(rhs));
	else lhs = detail::to_promoted<T1>(lhs * rhs);
	return lhs;
}

template<typename T1, typename T2>
	requires UniversalNumber<T1> && UniversalNumber<T2>
	         && (!std::is_same_v<T1, T2>)
constexpr T1& operator/=(T1& lhs, const T2& rhs) {
	if constexpr (detail::computes_in_double_v<T1, T2>) lhs /= T1(static_cast<double>(rhs));
	else lhs = detail::to_promoted<T1>(lhs / rhs);
	return lhs;
}

}} // namespace sw::universal
