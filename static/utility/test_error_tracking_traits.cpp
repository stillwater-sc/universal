// test_error_tracking_traits.cpp: verify error_tracking_traits compile correctly
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT

#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <type_traits>
#include <universal/utility/error_tracking_traits.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/areal/areal.hpp>
#include <universal/number/interval/interval.hpp>
// valid.hpp together with the traits: a second, two-parameter declaration of valid in
// error_tracking_traits.hpp made this translation unit fail to compile (#2203)
#include <universal/number/valid/valid.hpp>
#include <universal/number/dd/dd.hpp>
#include <universal/number/qd/qd.hpp>
#include <universal/number/ereal/ereal.hpp>
#include <universal/utility/tracked_shadow.hpp>

using namespace sw::universal;

// the shadow carries more significand bits than T
template<typename T>
constexpr bool shadow_is_wider() {
	return std::numeric_limits<shadow_type_t<T>>::digits > std::numeric_limits<T>::digits;
}

template<typename T>
void test_traits(const char* name) {
	using traits = error_tracking_traits<T>;
	std::cout << name << ":\n";
	std::cout << "  has_exact_errors:     " << (traits::has_exact_errors ? "yes" : "no") << '\n';
	std::cout << "  exact_multiplication: " << (traits::exact_multiplication ? "yes" : "no") << '\n';
	std::cout << "  tracks_uncertainty:   " << (traits::tracks_uncertainty ? "yes" : "no") << '\n';
	std::cout << "  is_interval_type:     " << (traits::is_interval_type ? "yes" : "no") << '\n';
	std::cout << "  default_strategy:     " << strategy_name(traits::default_strategy) << '\n';
	std::cout << "  nbits:                " << traits::nbits << '\n';
	std::cout << '\n';
}

int main() {
	std::cout << "Error Tracking Traits Test\n";
	std::cout << "==========================\n\n";

	// Native types
	test_traits<float>("float");
	test_traits<double>("double");

	// Universal types
	test_traits<cfloat<32, 8>>("cfloat<32,8>");
	test_traits<posit<32, 2>>("posit<32,2>");
	test_traits<lns<32, 8>>("lns<32,8>");
	test_traits<areal<32, 8>>("areal<32,8>");
	test_traits<interval<double>>("interval<double>");
	test_traits<valid<16, 1>>("valid<16,1>");

	// Compile-time assertions
	static_assert(has_exact_errors_v<float>, "float should have exact errors");
	static_assert(has_exact_errors_v<double>, "double should have exact errors");
	static_assert(!has_exact_errors_v<cfloat<32,8>>, "cfloat uses Shadow (no volatile/isfinite)");
	static_assert(!has_exact_errors_v<posit<32,2>>, "posit should NOT have exact errors");

	static_assert(exact_multiplication_v<lns<32,8>>, "lns should have exact multiplication");
	static_assert(!exact_multiplication_v<float>, "float should NOT have exact multiplication");

	// areal's ubit is a flag, not an enclosure (user, #1970): not an interval, no native tracking
	static_assert(!tracks_uncertainty_v<areal<32,8>>, "areal's ubit bounds nothing");
	static_assert(tracks_uncertainty_v<interval<double>>, "interval should track uncertainty");
	static_assert(!tracks_uncertainty_v<float>, "float should NOT track uncertainty");

	static_assert(!is_interval_type_v<areal<32,8>>, "areal is NOT an interval type (#1970)");
	static_assert(is_interval_type_v<interval<double>>, "interval is an interval type");
	static_assert(!is_interval_type_v<float>, "float is NOT an interval type");

	static_assert(default_strategy_v<float> == ErrorStrategy::Exact, "float default is Exact");
	static_assert(default_strategy_v<posit<32,2>> == ErrorStrategy::Shadow, "posit default is Shadow");
	static_assert(default_strategy_v<areal<32,8>> == ErrorStrategy::Shadow, "areal default is Shadow");
	static_assert(is_interval_type_v<valid<16,1>>, "valid is an interval type");
	static_assert(default_strategy_v<valid<16,1>> == ErrorStrategy::Inherent, "valid default is Inherent");

	// every shadow is more precise than the type it shadows (#2203): cfloat and posit past 32
	// bits had long double, 64 bits on x86 and 53 on MSVC and Apple arm64, and dd and qd fell
	// to the primary template's long double
	static_assert(shadow_is_wider<float>(), "float");
	static_assert(shadow_is_wider<double>(), "double");
	static_assert(shadow_is_wider<long double>(), "long double");
	static_assert(shadow_is_wider<cfloat<16, 5>>(), "cfloat<16,5>");
	static_assert(shadow_is_wider<cfloat<32, 8>>(), "cfloat<32,8>");
	static_assert(shadow_is_wider<cfloat<64, 11>>(), "cfloat<64,11>");
	static_assert(shadow_is_wider<cfloat<80, 15>>(), "cfloat<80,15>");
	static_assert(shadow_is_wider<cfloat<128, 15>>(), "cfloat<128,15>");
	static_assert(shadow_is_wider<cfloat<256, 19>>(), "cfloat<256,19>");
	static_assert(shadow_is_wider<posit<32, 2>>(), "posit<32,2>");
	static_assert(shadow_is_wider<posit<64, 3>>(), "posit<64,3>");
	static_assert(shadow_is_wider<posit<128, 4>>(), "posit<128,4>");
	static_assert(shadow_is_wider<lns<32, 8>>(), "lns<32,8>");
	static_assert(shadow_is_wider<lns<64, 60>>(), "lns<64,60>");
	static_assert(shadow_is_wider<areal<32, 8>>(), "areal<32,8>");
	static_assert(shadow_is_wider<areal<64, 11>>(), "areal<64,11>");
	static_assert(shadow_is_wider<dd>(), "dd");
	static_assert(shadow_is_wider<qd>(), "qd");
	static_assert(std::is_same_v<shadow_type_t<double>, dd>, "double shadows in dd, not long double");
	static_assert(std::is_same_v<shadow_type_t<dd>, qd>, "dd shadows in qd");

	// the case the sweep reported: (1 + 2^-80) - 1 in cfloat<128,15> is exact, and the shadow
	// is now wide enough to say so. With a long double shadow, 1 + 2^-80 rounded to 1 there.
	{
		using C = cfloat<128, 15, std::uint32_t, true, false, false>;
		TrackedShadow<C> one(1.0), tiny(std::ldexp(1.0, -80));
		TrackedShadow<C> r = (one + tiny) - one;
		if (static_cast<double>(r.shadow()) != std::ldexp(1.0, -80) || r.error() != 0.0) {
			std::cout << "FAIL: TrackedShadow<cfloat<128,15>> (1 + 2^-80) - 1: shadow " << static_cast<double>(r.shadow())
			          << " error " << r.error() << '\n';
			return 1;
		}
	}

	std::cout << "All compile-time assertions passed!\n";
	std::cout << "error_tracking_traits: PASS\n";

	return 0;
}
