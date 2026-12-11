#pragma once
// attributes.hpp: definition of attribute functions for native real and integer types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <sstream>
#include <string>
#include <iomanip>
#include <limits>
#include <type_traits>
#include <universal/native/integer_type_tag.hpp>   // type_tag(IntegralType)

namespace sw { namespace universal {

	/*
	 * we are doing this through std::numeric_limits<Scalar> in arithmetic_traits.hpp
	 * 
	 * If you include these functions here then you'll trigger the ambiguous call compilation error

	template<typename IntegralType, 
		std::enable_if_t< std::is_integral<IntegralType>::value, bool> = true
	>
	std::string dynamic_range(IntegralType = {}) {
		return type_string;
	}

	template<typename RealType,
		std::enable_if_t< std::is_floating_point<RealType>::value, bool> = true
	>
	std::string dynamic_range(RealType = {}) {
		std::stringstream s;
		s << "[ " << std::numeric_limits<RealType>::min() << " ... " << std::numeric_limits<RealType>::max() << " ]";
		return s.str();
	}
	*/

	// the range of an integer type, in the form ieee754_range uses: [ lowest ... -1 0 1 ... max ],
	// where -1 and 1 are the integer analogues of -minpos and minpos. It used to print -min(),
	// which negates INT_MIN (UB, and the output showed lowest twice), and through ieee754.hpp it
	// did not compile, for want of type_tag(IntegralType) (#2203). The values print as integers,
	// char types included.
	template<typename IntegralType,
		std::enable_if_t< std::is_integral<IntegralType>::value, bool> = true
	>
	std::string integer_range() {
		using Wide = std::conditional_t<std::is_signed<IntegralType>::value, long long, unsigned long long>;
		std::stringstream s;
		s << std::setw(80) << type_tag(IntegralType()) << " : [ ";
		if constexpr (std::is_signed<IntegralType>::value) {
			s << static_cast<Wide>(std::numeric_limits<IntegralType>::lowest()) << " ... -1 0 1 ... ";
		}
		else {
			s << "0 1 ... ";
		}
		s << static_cast<Wide>(std::numeric_limits<IntegralType>::max()) << " ]";
		return s.str();
	}

	template<typename RealType,
		unsigned tagWidth = 80,
		std::enable_if_t< std::is_floating_point<RealType>::value, bool> = true
	>
	std::string ieee754_range() {
		std::stringstream s;
		s << std::setw(tagWidth) << type_tag(RealType()) << " : [ "
			<< std::numeric_limits<RealType>::lowest() << " ... "
			<< -std::numeric_limits<RealType>::denorm_min() << " "
			<< "0 "
			<< std::numeric_limits<RealType>::denorm_min() << " ... "
			<< std::numeric_limits<RealType>::max() << " ]";
		return s.str();
	}

	inline std::string float_range() {
		return ieee754_range<float, 15>();
	}
	inline std::string double_range() {
		return ieee754_range<double, 15>();
	}
	inline std::string longdouble_range() {
		return ieee754_range<long double, 15>();
	}

#if BIT_CAST_IS_CONSTEXPR
// sw::bit_cast is provided by <universal/utility/bit_cast.hpp>
	// a zero exponent field with a nonzero fraction: +0 and -0 are not subnormal (#2203)
	inline bool is_subnormal(float value) {
		uint32_t bc = sw::bit_cast<uint32_t>(value);
		uint32_t exponent = (ieee754_parameter<float>::emask & bc) >> ieee754_parameter<float>::fbits;
		uint32_t fraction = static_cast<uint32_t>(ieee754_parameter<float>::fmask) & bc;
		return (exponent == 0) && (fraction != 0);
	}
	inline bool is_subnormal(double value) {
		uint64_t bc = sw::bit_cast<uint64_t>(value);
		uint64_t exponent = (ieee754_parameter<double>::emask & bc) >> ieee754_parameter<double>::fbits;
		uint64_t fraction = ieee754_parameter<double>::fmask & bc;
		return (exponent == 0) && (fraction != 0);
	}
#endif

}} // namespace sw::universal
