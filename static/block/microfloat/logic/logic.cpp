// logic.cpp: comparison operator tests for microfloat types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>

#define MICROFLOAT_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/microfloat/microfloat.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/microfloat_reference.hpp>

template<typename MicrofloatType>
int VerifyLogicOperators() {
	int nrOfFailedTestCases = 0;

	MicrofloatType a(1.0f), b(2.0f), c(1.0f);

	// equality
	if (!(a == c)) { ++nrOfFailedTestCases; std::cerr << "FAIL: 1.0 == 1.0\n"; }
	if (a == b) { ++nrOfFailedTestCases; std::cerr << "FAIL: 1.0 != 2.0\n"; }

	// inequality
	if (!(a != b)) { ++nrOfFailedTestCases; std::cerr << "FAIL: 1.0 != 2.0\n"; }
	if (a != c) { ++nrOfFailedTestCases; std::cerr << "FAIL: 1.0 == 1.0 (!=)\n"; }

	// less than
	if (!(a < b)) { ++nrOfFailedTestCases; std::cerr << "FAIL: 1.0 < 2.0\n"; }
	if (b < a) { ++nrOfFailedTestCases; std::cerr << "FAIL: !(2.0 < 1.0)\n"; }

	// greater than
	if (!(b > a)) { ++nrOfFailedTestCases; std::cerr << "FAIL: 2.0 > 1.0\n"; }
	if (a > b) { ++nrOfFailedTestCases; std::cerr << "FAIL: !(1.0 > 2.0)\n"; }

	// less than or equal
	if (!(a <= c)) { ++nrOfFailedTestCases; std::cerr << "FAIL: 1.0 <= 1.0\n"; }
	if (!(a <= b)) { ++nrOfFailedTestCases; std::cerr << "FAIL: 1.0 <= 2.0\n"; }

	// greater than or equal
	if (!(a >= c)) { ++nrOfFailedTestCases; std::cerr << "FAIL: 1.0 >= 1.0\n"; }
	if (!(b >= a)) { ++nrOfFailedTestCases; std::cerr << "FAIL: 2.0 >= 1.0\n"; }

	// NaN comparisons
	if constexpr (MicrofloatType::hasNaN) {
		MicrofloatType nan_val;
		nan_val.setnan();
		if (nan_val == nan_val) { ++nrOfFailedTestCases; std::cerr << "FAIL: NaN == NaN should be false\n"; }
		if (!(nan_val != nan_val)) { ++nrOfFailedTestCases; std::cerr << "FAIL: NaN != NaN should be true\n"; }
		if (nan_val < a) { ++nrOfFailedTestCases; std::cerr << "FAIL: NaN < 1.0 should be false\n"; }
		if (nan_val > a) { ++nrOfFailedTestCases; std::cerr << "FAIL: NaN > 1.0 should be false\n"; }
	}

	// zero comparisons
	MicrofloatType pos_zero, neg_zero;
	pos_zero.setzero();
	neg_zero.setbits(MicrofloatType::sign_mask); // -0
	if (!(pos_zero == neg_zero)) { ++nrOfFailedTestCases; std::cerr << "FAIL: +0 == -0\n"; }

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

// The literal side of a comparison is exact (#2358, the posit rule of #2323): the float was rounded
// into the format first, so values that differ compared equal and values past maxpos saturated.
int VerifyLiteralSpotChecks(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTests = 0;
	auto check = [&](bool got, bool expected, const char* what) {
		if (got != expected) {
			++nrOfFailedTests;
			if (reportTestCases) std::cerr << "  FAIL " << what << " is " << got << "\n";
		}
	};
	check(e2m1(6) == 100.0f, false, "e2m1(6) == 100.0f");
	check(e2m1(6) <  100.0f, true,  "e2m1(6) < 100.0f");
	check(100.0f > e2m1(6),  true,  "100.0f > e2m1(6)");
	check(e4m3(448) <  1000.0f, true, "e4m3(448) < 1000.0f");
	check(e4m3(448) <= 1000.0f, true, "e4m3(448) <= 1000.0f");
	check(1000.0f > e4m3(448),  true, "1000.0f > e4m3(448)");
	check(e4m3(448) != 1000.0f, true, "e4m3(448) != 1000.0f");
	check(e4m3(1) == 1.01f, false, "e4m3(1) == 1.01f");
	check(e4m3(1) <  1.01f, true,  "e4m3(1) < 1.01f");
	check(e4m3_saturating(448) < 1e30f, true, "e4m3_saturating(448) < 1e30f");
	check(e5m2(57344) < std::numeric_limits<float>::infinity(), true, "e5m2(57344) < inf");
	return nrOfFailedTests;
}

int main()
try {
	using namespace sw::universal;
	using namespace sw::universal::microfloat_reference;

	std::string test_suite  = "microfloat logic operator tests";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyLiteralSpotChecks(reportTestCases), "microfloat", "literal spot checks");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += VerifyLogicOperators<e2m1>();
	nrOfFailedTestCases += VerifyLogicOperators<e2m3>();
	nrOfFailedTestCases += VerifyLogicOperators<e3m2>();
	nrOfFailedTestCases += VerifyLogicOperators<e4m3>();
	nrOfFailedTestCases += VerifyLogicOperators<e5m2>();

	nrOfFailedTestCases += ReportTestResult(VerifyLiteralSpotChecks(reportTestCases), "microfloat", "literal spot checks");

	// every encoding pair, and every encoding against float probes on both sides of each value,
	// its ties, maxpos, inf and NaN
	nrOfFailedTestCases += ReportTestResult(VerifyComparisons<e2m1>(reportTestCases), "e2m1", "comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyComparisons<e4m3fn>(reportTestCases), "e4m3fn", "comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyComparisons<e4m3_saturating>(reportTestCases), "e4m3_saturating", "comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyComparisons<e5m2>(reportTestCases), "e5m2", "comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyComparisons<microfloat<8, 5, true, false, false>>(reportTestCases), "microfloat<8,5,inf>", "comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralComparisons<e2m1>(reportTestCases), "e2m1", "literal comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralComparisons<e2m3>(reportTestCases), "e2m3", "literal comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralComparisons<e3m2>(reportTestCases), "e3m2", "literal comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralComparisons<e4m3fn>(reportTestCases), "e4m3fn", "literal comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralComparisons<e4m3_saturating>(reportTestCases), "e4m3_saturating", "literal comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralComparisons<e5m2>(reportTestCases), "e5m2", "literal comparisons");
	nrOfFailedTestCases += ReportTestResult(VerifyLiteralComparisons<e5m2_saturating>(reportTestCases), "e5m2_saturating", "literal comparisons");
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
