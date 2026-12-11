// error_tracking_traits.cpp: how to read error_tracking_traits, and how the trackers use them
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// error_tracking_traits<T> describes what a number type can tell you about its own rounding
// error, and Tracked<T> reads it to pick an error tracker. This walks through the questions
// the traits answer, for five number systems that answer them differently:
//
//   cfloat, posit  -- approximations with no exact error terms: shadow-tracked
//   lns            -- multiplication is exact, addition is not: shadow-tracked
//   areal          -- its ubit flags that a value was rounded, but it is a flag, not an
//                     enclosure (#1970): it is NOT an interval type, and is shadow-tracked
//   valid          -- a posit-based interval: an interval type, tracked by its own bounds
//
// and float/double, whose rounding error two_sum/two_prod recover exactly.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <limits>
#include <string>
#include <type_traits>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/areal/areal.hpp>
#include <universal/number/valid/valid.hpp>   // with the trackers in one translation unit (#2203)
#include <universal/utility/error_tracking_traits.hpp>
#include <universal/utility/tracked.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// 1. The traits of one type, as a table row
	template<typename T>
	void ReportTraits(const std::string& name) {
		using traits = error_tracking_traits<T>;
		std::cout << std::left << std::setw(16) << name
		          << std::setw(10) << strategy_name(traits::default_strategy)
		          << std::setw(10) << (traits::is_interval_type ? "yes" : "no")
		          << std::setw(12) << (traits::tracks_uncertainty ? "yes" : "no")
		          << std::setw(8) << (traits::exact_multiplication ? "yes" : "no");
		if constexpr (std::numeric_limits<shadow_type_t<T>>::is_specialized && !traits::is_interval_type) {
			std::cout << std::numeric_limits<T>::digits << " -> " << std::numeric_limits<shadow_type_t<T>>::digits << " bits";
		}
		else {
			std::cout << "itself";
		}
		std::cout << std::right << '\n';
	}

	// 2. A shadow must carry more significand bits than the type it shadows, or its own
	//    rounding hides the error it is there to measure
	template<typename T>
	int VerifyShadowIsWider(const std::string& name, bool reportTestCases) {
		constexpr int typeDigits   = std::numeric_limits<T>::digits;
		constexpr int shadowDigits = std::numeric_limits<shadow_type_t<T>>::digits;
		if (shadowDigits > typeDigits) return 0;
		if (reportTestCases) std::cerr << "FAIL: " << name << " shadow has " << shadowDigits << " bits for " << typeDigits << '\n';
		return 1;
	}

	// 3. Tracked<T> picks its tracker from default_strategy: TrackedExact for Exact,
	//    TrackedShadow for Shadow, the type's own bounds for an interval. The strategy can be
	//    named to override the default.
	int VerifyTrackerSelection(bool reportTestCases) {
		int nrOfFailedTests = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) { ++nrOfFailedTests; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; }
		};
		using C = cfloat<32, 8, std::uint32_t, true, false, false>;
		using P = posit<32, 2>;
		using L = lns<16, 8>;
		using A = areal<32, 8>;
		check(std::is_base_of_v<TrackedExact<double>, Tracked<double>>, "double: TrackedExact");
		check(std::is_base_of_v<TrackedShadow<C>, Tracked<C>>, "cfloat: TrackedShadow");
		check(std::is_base_of_v<TrackedShadow<P>, Tracked<P>>, "posit: TrackedShadow");
		check(std::is_base_of_v<TrackedShadow<L>, Tracked<L>>, "lns: TrackedShadow");
		check(std::is_base_of_v<TrackedShadow<A>, Tracked<A>>, "areal: TrackedShadow, its ubit bounds nothing");
		check(std::is_base_of_v<TrackedAreal<A>, Tracked<A, ErrorStrategy::Inherent>>, "areal, Inherent on request: TrackedAreal");
		check(std::is_base_of_v<TrackedShadow<double>, Tracked<double, ErrorStrategy::Shadow>>, "double, Shadow on request");
		return nrOfFailedTests;
	}

	// 4. The trackers at work: the same sum in a shadow-tracked posit and areal. Each reports
	//    the error against its shadow; areal's ubit only says that rounding happened.
	int VerifyTrackersMeasure(bool reportTestCases) {
		int nrOfFailedTests = 0;
		{
			Tracked<posit<16, 1>> sum = 0.0;
			for (int i = 0; i < 1000; ++i) sum += Tracked<posit<16, 1>>(0.1);
			if (reportTestCases) std::cout << "posit<16,1>  sum of 1000 x 0.1 : " << double(sum.value()) << " error " << sum.error() << '\n';
			if (!(sum.error() > 0.0)) { ++nrOfFailedTests; if (reportTestCases) std::cerr << "FAIL: posit sum error not measured\n"; }
		}
		{
			Tracked<areal<16, 5>> sum = 0.0;
			for (int i = 0; i < 1000; ++i) sum += Tracked<areal<16, 5>>(0.1);
			if (reportTestCases) std::cout << "areal<16,5>  sum of 1000 x 0.1 : " << double(sum.value()) << " error " << sum.error()
			                               << " ubit " << sum.value().ubit() << '\n';
			// the shadow sees the accumulated error, which is far more than one ulp of the sum:
			// the ubit could not have bounded it
			areal<16, 5> next = sum.value();
			++next;
			const double oneUlp = double(next) - double(sum.value());
			if (!(sum.error() > oneUlp)) { ++nrOfFailedTests; if (reportTestCases) std::cerr << "FAIL: areal accumulated error <= one ulp\n"; }
		}
		return nrOfFailedTests;
	}

}} // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
// It is the responsibility of the regression test to organize the tests in a quartile progression.
//#undef REGRESSION_LEVEL_OVERRIDE
#ifndef REGRESSION_LEVEL_OVERRIDE
#undef REGRESSION_LEVEL_1
#undef REGRESSION_LEVEL_2
#undef REGRESSION_LEVEL_3
#undef REGRESSION_LEVEL_4
#define REGRESSION_LEVEL_1 1
#define REGRESSION_LEVEL_2 0
#define REGRESSION_LEVEL_3 0
#define REGRESSION_LEVEL_4 0
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "error_tracking_traits api";
	std::string test_tag    = "traits";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	// the traits table: strategy, interval?, native uncertainty?, exact multiply?, shadow width
	std::cout << std::left << std::setw(16) << "type" << std::setw(10) << "strategy" << std::setw(10) << "interval"
	          << std::setw(12) << "uncertainty" << std::setw(8) << "exact*" << "shadow" << std::right << '\n';
	ReportTraits<float>("float");
	ReportTraits<double>("double");
	ReportTraits<cfloat<32, 8, std::uint32_t, true, false, false>>("cfloat<32,8>");
	ReportTraits<cfloat<128, 15, std::uint32_t, true, false, false>>("cfloat<128,15>");
	ReportTraits<posit<32, 2>>("posit<32,2>");
	ReportTraits<posit<64, 3>>("posit<64,3>");
	ReportTraits<lns<32, 8>>("lns<32,8>");
	ReportTraits<areal<32, 8>>("areal<32,8>");
	ReportTraits<valid<16, 1>>("valid<16,1>");
	std::cout << '\n';

#if MANUAL_TESTING

	report_error_tracking_traits<areal<32, 8>>(std::cout);
	nrOfFailedTestCases += VerifyTrackersMeasure(true);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	// the answers the table shows, as checks
	static_assert(default_strategy_v<double> == ErrorStrategy::Exact, "double: Exact");
	static_assert(default_strategy_v<posit<32, 2>> == ErrorStrategy::Shadow, "posit: Shadow");
	static_assert(exact_multiplication_v<lns<32, 8>>, "lns: multiplication is exact");
	static_assert(!is_interval_type_v<areal<32, 8>>, "areal: the ubit is a flag, not an enclosure (#1970)");
	static_assert(!tracks_uncertainty_v<areal<32, 8>>, "areal: the ubit bounds nothing");
	static_assert(default_strategy_v<areal<32, 8>> == ErrorStrategy::Shadow, "areal: Shadow");
	static_assert(is_interval_type_v<valid<16, 1>>, "valid: an interval type");
	static_assert(std::is_same_v<shadow_type_t<valid<16, 1>>, valid<16, 1>>, "valid: shadows itself");

	nrOfFailedTestCases += ReportTestResult(VerifyShadowIsWider<cfloat<32, 8, std::uint32_t, true, false, false>>("cfloat<32,8>", reportTestCases), test_tag, "cfloat<32,8> shadow");
	nrOfFailedTestCases += ReportTestResult(VerifyShadowIsWider<cfloat<128, 15, std::uint32_t, true, false, false>>("cfloat<128,15>", reportTestCases), test_tag, "cfloat<128,15> shadow");
	nrOfFailedTestCases += ReportTestResult(VerifyShadowIsWider<posit<64, 3>>("posit<64,3>", reportTestCases), test_tag, "posit<64,3> shadow");
	nrOfFailedTestCases += ReportTestResult(VerifyShadowIsWider<lns<32, 8>>("lns<32,8>", reportTestCases), test_tag, "lns<32,8> shadow");
	nrOfFailedTestCases += ReportTestResult(VerifyShadowIsWider<areal<64, 11>>("areal<64,11>", reportTestCases), test_tag, "areal<64,11> shadow");
	nrOfFailedTestCases += ReportTestResult(VerifyShadowIsWider<double>("double", reportTestCases), test_tag, "double shadow");
	nrOfFailedTestCases += ReportTestResult(VerifyTrackerSelection(reportTestCases), test_tag, "tracker selection");
	nrOfFailedTestCases += ReportTestResult(VerifyTrackersMeasure(reportTestCases), test_tag, "trackers measure");
#endif

#if REGRESSION_LEVEL_2
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
