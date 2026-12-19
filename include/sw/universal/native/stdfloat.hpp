#pragma once
// stdfloat.hpp: construction from and conversion to the C++23 <stdfloat> types (#2266)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// C++23 (P1467) adds std::float16_t, std::bfloat16_t, std::float32_t, std::float64_t and
// std::float128_t. A Universal type cannot be built from std::float16_t or std::bfloat16_t with
// only its native constructors: P1467 ranks float16_t -> float above float16_t -> double, but not
// above float16_t -> int, so the int/long/unsigned constructors make the call ambiguous.
//
// Each number system adds three members, constrained on the concepts below:
//
//   template<stdfloat_type Real> X(Real v)              : X(stdfloat_carrier_t<Real>(v))
//   template<stdfloat_type Real> X& operator=(Real v)   { return *this = stdfloat_carrier_t<Real>(v); }
//   template<stdfloat_type Real> requires stdfloat_convertible<X, Real, dyadic>
//   explicit operator Real() const                      { return to_stdfloat<Real>(*this); }
//
// Into a Universal type: the carrier holds every value of the std type exactly (float16_t,
// bfloat16_t and float32_t widen to float, float64_t to double), so the value is rounded once, by
// the type's own float or double constructor: X(v) is X(float(v)), or X(double(v)) for float64_t.
//
// Out of a Universal type: float32_t and float64_t come from the type's own float and double
// conversions, and the cast to the std type is exact. They round as those conversions do: where a
// type's operator float goes through double (wide bposit and areal configurations), a value
// within half a double ulp of a float midpoint rounds twice, as float(x) does. float16_t and bfloat16_t go through double,
// which rounds only once when every value of the type is a double: every value is a dyadic
// rational (the dyadic argument, which each type states: false for lns, dbns, lindex, rational and
// the decimal types), the radix is 2, there are at most 53 digits, and the exponent range is
// inside double's. The conversion is not offered for other types, rather than offered with a
// second rounding: for those, static_cast<std::float16_t>(double(x)) states the double rounding.
//
// std::float128_t has no exact native carrier on every platform (long double has a 64-bit
// significand on x86), so it is not supported yet.
//
// Without C++23 <stdfloat> the concepts are never satisfied and the members never take part in
// overload resolution.
#include <limits>
#include <type_traits>
#if (__cplusplus > 202002L) && defined(__has_include)
#if __has_include(<stdfloat>)
#include <stdfloat>
// GCC defines the __STDCPP_*_T__ macros in the compiler, whatever the standard library: the
// types they name exist only when the library's <stdfloat> has been included as well
#define UNIVERSAL_HAS_STDFLOAT 1
#endif
#endif
#ifndef UNIVERSAL_HAS_STDFLOAT
#define UNIVERSAL_HAS_STDFLOAT 0
#endif

namespace sw { namespace universal {

	// stdfloat_carrier<T>::type is the native type that holds every value of the std type T
	template<typename T>
	struct stdfloat_carrier {};

#if UNIVERSAL_HAS_STDFLOAT && defined(__STDCPP_FLOAT16_T__)
	template<> struct stdfloat_carrier<std::float16_t>  { using type = float; };
#endif
#if UNIVERSAL_HAS_STDFLOAT && defined(__STDCPP_BFLOAT16_T__)
	template<> struct stdfloat_carrier<std::bfloat16_t> { using type = float; };
#endif
#if UNIVERSAL_HAS_STDFLOAT && defined(__STDCPP_FLOAT32_T__)
	template<> struct stdfloat_carrier<std::float32_t>  { using type = float; };
#endif
#if UNIVERSAL_HAS_STDFLOAT && defined(__STDCPP_FLOAT64_T__)
	template<> struct stdfloat_carrier<std::float64_t>  { using type = double; };
#endif

	// a C++23 extended floating-point type with an exact native carrier
	template<typename T>
	concept stdfloat_type = requires { typename stdfloat_carrier<T>::type; };

	template<typename T>
	using stdfloat_carrier_t = typename stdfloat_carrier<T>::type;

	// every value of T is a double: T's values are dyadic rationals (numeric_limits cannot say so:
	// lns and rational have radix 2 and few digits, yet 2^(1/256) and 1/3 are not doubles), the
	// radix is 2, there are at most 53 digits, and the exponent range is inside double's,
	// subnormals included
	template<typename T, bool dyadic>
	inline constexpr bool exact_in_double = dyadic &&
		std::numeric_limits<T>::is_specialized &&
		std::numeric_limits<T>::radix == 2 &&
		std::numeric_limits<T>::digits <= std::numeric_limits<double>::digits &&
		std::numeric_limits<T>::max_exponent <= std::numeric_limits<double>::max_exponent &&
		(static_cast<long long>(std::numeric_limits<T>::min_exponent) - std::numeric_limits<T>::digits) >=
			(static_cast<long long>(std::numeric_limits<double>::min_exponent) - std::numeric_limits<double>::digits);

	// the conversion from X to the std type Real rounds once
	template<typename X, typename Real, bool dyadic>
	concept stdfloat_convertible = stdfloat_type<Real> &&
		(std::is_same_v<stdfloat_carrier_t<Real>, double>
			? requires(const X& x) { static_cast<double>(x); }
			: (sizeof(Real) == sizeof(float)
				? requires(const X& x) { static_cast<float>(x); }
				: (exact_in_double<X, dyadic> && requires(const X& x) { static_cast<double>(x); })));

	template<typename Real, typename X>
	constexpr Real to_stdfloat(const X& x) {
		if constexpr (std::is_same_v<stdfloat_carrier_t<Real>, double>) {
			return static_cast<Real>(static_cast<double>(x));   // float64_t: one rounding, into double
		}
		else if constexpr (sizeof(Real) == sizeof(float)) {
			return static_cast<Real>(static_cast<float>(x));    // float32_t: one rounding, into float
		}
		else {
			return static_cast<Real>(static_cast<double>(x));   // 16-bit: x -> double is exact
		}
	}

}} // namespace sw::universal
