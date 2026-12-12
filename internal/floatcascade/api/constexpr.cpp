// constexpr.cpp : compile-time tests for constexpr of floatcascade type
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>

#include <universal/internal/floatcascade/floatcascade.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// floatcascade construction, inspection, conversion and the error-free building blocks evaluate at
	// compile time: each static_assert fails the build if one stops being constexpr (#2205; this test
	// was an empty skeleton)
	namespace constexpr_checks {
		constexpr floatcascade<2> a(1.5);
		static_assert(a[0] == 1.5 && a[1] == 0.0, "floatcascade<2>(1.5) components");
		static_assert(!a.iszero() && !a.isone() && a.sign() == 1, "floatcascade<2>(1.5) predicates");
		static_assert(floatcascade<3>(1.0).isone(), "floatcascade<3>(1) is one");
		static_assert(floatcascade<4>{}.iszero(), "a default floatcascade<4> is zero");
		static_assert(floatcascade<4>(-2.0).sign() == -1, "floatcascade<4>(-2) is negative");

		constexpr floatcascade<3> c(std::array<double, 3>{ 1.0, 0x1p-60, 0x1p-120 });
		static_assert(c.to_double() == 1.0, "a nonoverlapping tail rounds into the leading component");
		static_assert(floatcascade<3>(std::array<double, 3>{ 1.0, 0x1p-53, 0x1p-200 }).to_double() == 1.0 + 0x1p-52,
		              "to_double rounds once at compile time: the tail breaks the tie");
		static_assert(std::bit_cast<std::uint64_t>(floatcascade<2>(-0.0).to_double()) == 0x8000'0000'0000'0000ull,
		              "-0 converts to -0");

		// a partial sum that would overflow takes the scaled path before it adds: an overflow is not a
		// constant expression
		static_assert(floatcascade<3>(std::array<double, 3>{ 0x1p1023, 0x1p1023, -0x1p1023 }).to_double() == 0x1p1023,
		              "{2^1023, 2^1023, -2^1023} converts at compile time");
		static_assert(floatcascade<4>(std::array<double, 4>{ 0x1p1023, 0x1p1023, -0x1p1023, -0x1p1023 }).to_double() == 0.0,
		              "{2^1023, 2^1023, -2^1023, -2^1023} is 0 at compile time");
		static_assert(floatcascade<2>(std::array<double, 2>{ 0x1p1023, 0x1p1023 }).to_double() == std::numeric_limits<double>::infinity(),
		              "{2^1023, 2^1023} is inf at compile time");

		constexpr bool twoSumExact = [] {
			double x{}, y{};
			expansion_ops::two_sum(1.0, 0x1p-60, x, y);
			return x == 1.0 && y == 0x1p-60;
		}();
		static_assert(twoSumExact, "two_sum(1, 2^-60) = (1, 2^-60)");

		constexpr bool addExact = [] {
			const floatcascade<4> r = expansion_ops::add_cascades(floatcascade<2>(std::array<double, 2>{ 1.0, 0x1p-60 }),
			                                                      floatcascade<2>(std::array<double, 2>{ 1.0, 0x1p-61 }));
			// the leading component and the exact tail: to_double alone would accept (2, 0, 0, 0)
			return r.to_double() == 2.0 && (r[1] + r[2] + r[3]) == 0x1.8p-60;
		}();
		static_assert(addExact, "add_cascades of two pairs at compile time");

		constexpr bool mulExact = [] {
			const floatcascade<2> r = expansion_ops::multiply_cascades(floatcascade<2>(1.5), floatcascade<2>(2.0));
			return r[0] == 3.0 && r[1] == 0.0;
		}();
		static_assert(mulExact, "multiply_cascades(1.5, 2) = 3 at compile time");
	}

}}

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
#define REGRESSION_LEVEL_2 1
#define REGRESSION_LEVEL_3 1
#define REGRESSION_LEVEL_4 1
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "floatcascade constexpr compile-time validation";
	std::string test_tag    = "constexpr";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	//nrOfFailedTestCases += ValidateAny(reportTestCases);

	// basic algorithm
	//     ...


	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	// the checks are static_asserts in constexpr_checks: reaching here means they held
	nrOfFailedTestCases += ReportTestResult(0, "floatcascade", "compile-time construction, conversion and error-free ops");
#endif

#if REGRESSION_LEVEL_2
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // !MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << '\n';
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Uncaught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << '\n';
	return EXIT_FAILURE;
}
