// addition.cpp: addition tests for microfloat types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Every encoding pair, against the exact result rounded by an independent reference
// (verification/microfloat_reference.hpp). The expected value was microfloat(fa + fb), which is
// what the operator itself computes, so the test could not see a rounding bug (#2358). NaN and inf
// operands are included, and so are the saturating formats and generic configurations.
#include <universal/utility/directives.hpp>

#define MICROFLOAT_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/microfloat/microfloat.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/microfloat_reference.hpp>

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
	using namespace sw::universal::microfloat_reference;

	std::string test_suite  = "microfloat addition tests";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<e4m3fn>('+', reportTestCases), "e4m3fn", "addition");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors

#else

#if REGRESSION_LEVEL_1
	// exhaustive: every pair of encodings, 4, 6 and 8 bits
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<e2m1>('+', reportTestCases), "e2m1", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<e2m3>('+', reportTestCases), "e2m3", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<e3m2>('+', reportTestCases), "e3m2", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<e4m3fn>('+', reportTestCases), "e4m3fn", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<e4m3_saturating>('+', reportTestCases), "e4m3_saturating", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<e5m2>('+', reportTestCases), "e5m2", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<e5m2_saturating>('+', reportTestCases), "e5m2_saturating", "addition");
	// generic configurations: NaN without inf, inf without NaN, IEEE-like at 6 bits
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<microfloat<6, 3, false, true, false>>('+', reportTestCases), "microfloat<6,3,nan>", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<microfloat<8, 5, true, false, false>>('+', reportTestCases), "microfloat<8,5,inf>", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyBinaryOperator<microfloat<6, 2, true, true, false>>('+', reportTestCases), "microfloat<6,2,inf,nan>", "addition");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralArithmetic<e4m3fn>(reportTestCases), "e4m3fn", "mixed microfloat/float operands");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralArithmetic<e2m1>(reportTestCases), "e2m1", "mixed microfloat/float operands");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralArithmetic<e5m2>(reportTestCases), "e5m2", "mixed microfloat/float operands");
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
