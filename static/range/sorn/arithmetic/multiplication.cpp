// multiplication.cpp: test suite runner for multiplication arithmetic on SORNs
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <universal/number/sorn/sorn.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/sorn_test_suite.hpp>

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

	std::string test_suite  = "sorn multiplication validation";
	std::string test_tag    = "multiplication";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	using SmallSorn  = sorn<0, 2, 2>;                   // linear, 7 intervals
	using LinSorn    = sorn<0, 4, 8>;                   // linear, 19 intervals
	using LogSorn    = sorn<-2, 2, 1, 0, 1, 1, 1, 1>;   // logarithmic
	using NoZeroSorn = sorn<0, 2, 2, 1, 1, 1, 1, 0>;    // linear, no exact zero

#if MANUAL_TESTING
	SmallSorn a(0.75), b(1.25);
	std::cout << a << " * " << b << " = " << (a * b) << '\n';

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	// every pair of contiguous finite spans; enclosure.cpp checks that the result contains x * y
	nrOfFailedTestCases += ReportTestResult(VerifyTightness<SmallSorn>('*', reportTestCases), "sorn<0,2,2> spans", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyTightness<LogSorn>('*', reportTestCases), "sorn<-2,2,1,log> spans", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyTightness<NoZeroSorn>('*', reportTestCases), "sorn<0,2,2,nozero> spans", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyTightness<LinSorn>('*', reportTestCases), "sorn<0,4,8> spans", test_tag);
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
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Uncaught unexpected universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Uncaught unexpected universal internal exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Uncaught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
