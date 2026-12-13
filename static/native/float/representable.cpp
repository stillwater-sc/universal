//  representable.cpp : check if a ratio is representable without error as a floating-point value
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <math/functions/isrepresentable.hpp>
#include <universal/verification/test_suite.hpp>
#include <cmath>

// enumerate a couple ratios to test representability
void ReproducibilityTestSuite() {
	for (int i = 0; i < 30; i += 3) {
		for (int j = 0; j < 70; j += 7) {
			sw::universal::reportRepresentability(i, j);
		}
	}
}

// isRepresentable(a, b) against an independent oracle: for |a|, |b| < 2^20 the quotient a/b is a
// finite binary fraction exactly when the double quotient is exact, i.e. when fma(q, b, -a) == 0
int VerifyRepresentability(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	for (int a = -40; a <= 200; ++a) {
		for (int b = -40; b <= 200; ++b) {
			if (b == 0) continue;
			double q = double(a) / double(b);
			bool exact = (std::fma(q, double(b), -double(a)) == 0.0);
			if (sw::universal::isRepresentable(a, b) != exact) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: isRepresentable(" << a << ", " << b << ") = " << !exact << " expected " << exact << '\n';
			}
		}
	}
	// the denominators of 10: 1/5 and 3/10 are finite decimals but not finite binary fractions
	if (sw::universal::isRepresentable(1, 5) || sw::universal::isRepresentable(3, 10) || !sw::universal::isRepresentable(3, 8) || sw::universal::isRepresentable(1, 0)) {
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: isRepresentable(1,5), (3,10), (3,8) or (1,0)\n";
	}
	return nrOfFailedTestCases;
}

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

	std::string test_suite  = "float representability test";
	std::string test_tag    = "representable";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	ReproducibilityTestSuite();

#if LONG_DOUBLE_SUPPORT
	constexpr long double denorm_min = std::numeric_limits<long double>::denorm_min();
	std::cout << "smallest long double: " << to_binary(denorm_min) << " : " << denorm_min << '\n';
#endif
#endif

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyRepresentability(reportTestCases), test_tag, "isRepresentable");
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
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
