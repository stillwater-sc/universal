// native_rounding.cpp: areal to float, double and long double rounds once (#2273, #2276)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// to_native<TargetFloat> summed the fraction bit by bit in TargetFloat and then added the hidden
// bit, rounding at every step. A wide areal near a midpoint of a narrower target rounded twice:
// areal<80,15> 1 + 2^-24 + 2^-56 gave float 1 instead of 1 + 2^-23, and areal<64,11>
// 1 + 2^-24 + 2^-51 did the same, though double holds that value. The values here are built
// beside every kind of midpoint (verification/native_rounding_midpoints.hpp); the existing
// native_conversion.cpp covers the values a target holds exactly.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <universal/number/areal/areal.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/native_rounding_midpoints.hpp>

namespace {

using namespace sw::universal;

// the cases a test means to cover must all be built: a type that cannot hold them tests nothing
int expect_checked(unsigned checked, unsigned atLeast, const std::string& name, bool reportTestCases) {
	if (checked >= atLeast) return 0;
	if (reportTestCases) std::cout << "FAIL: " << name << " built only " << checked << " of at least " << atLeast << " cases\n";
	return 1;
}

// the issue's values
int VerifyIssueValues(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	const float expected = 0x1.000002p+0f;
	auto check = [&](float actual, float want, const char* what) {
		if (actual == want) return;
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: " << what << " = " << std::hexfloat << actual << std::defaultfloat << '\n';
	};
	const areal<80, 15> a = areal<80, 15>(1.0 + 0x1p-24) + areal<80, 15>(0x1p-56);
	check(float(a), expected, "float(areal<80,15> 1 + 2^-24 + 2^-56)");
	check(float(-a), -expected, "float(-areal<80,15> 1 + 2^-24 + 2^-56)");
	const areal<64, 11> b(1.0 + 0x1p-24 + 0x1p-51);
	check(float(b), expected, "float(areal<64,11> 1 + 2^-24 + 2^-51)");
	return nrOfFailedTestCases;
}

// the number of cases VerifyNativeRoundingMidpoints builds for nAnchors anchors (zero among them
// or not) and nk deltas, when the type holds them all
unsigned cases(unsigned nAnchors, bool zero, unsigned nk) { return nAnchors * 2u * (2u + 2u * nk) - (zero ? 2u : 0u); }

// into long double (#2276): areal<160,15> has long double's exponent range, one binade more, and
// 144 significand bits, past both the x87 extended (64) and the binary128 (113) precisions, so
// it holds the midpoints of either beside the subnormals, at 2^+/-16000 and at max. A template,
// so that the sections a platform cannot run are not instantiated there.
template<typename LongDouble = long double>
int VerifyLongDoubleMidpoints(bool reportTestCases) {
	if constexpr (long_double_midpoints_supported()) {
		using A = areal<160, 15>;
		unsigned checked = 0;
		const std::vector<LongDouble> anchors = long_double_midpoint_anchors(true, true, 16000);   // 17, zero among them
		int f = VerifyNativeRoundingMidpoints<A, LongDouble>(anchors, { 1, 2, 5, 10, 20, 30 }, "areal<160,15> -> long double", reportTestCases, checked);
		f += expect_checked(checked, cases(17, true, 6), "areal<160,15> -> long double", reportTestCases);
		return f;
	}
	else {
		return ReportLongDoubleMidpointsSkipped("areal<160,15>", reportTestCases);
	}
}

}  // namespace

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
	std::string test_suite  = "areal conversion to native floating-point rounds once";
	std::string test_tag    = "native rounding";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyIssueValues(true), "areal", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
#if REGRESSION_LEVEL_1
	unsigned checked = 0;
	nrOfFailedTestCases += ReportTestResult(VerifyIssueValues(reportTestCases), "areal", "issue values");

	const std::vector<float> floatAnchors = float_midpoint_anchors(true, true);   // 13, zero among them
	{
		// 64 significand bits: deltas to 2^-39 of a float ulp, 2^-10 of a double ulp
		using A = areal<80, 15>;
		int f = VerifyNativeRoundingMidpoints<A, float>(floatAnchors, { 1, 2, 5, 10, 20, 30, 38 }, "areal<80,15> -> float", reportTestCases, checked);
		f += expect_checked(checked, cases(13, true, 7), "areal<80,15> -> float", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "areal<80,15>", "float midpoints");
		f = VerifyNativeRoundingMidpoints<A, double>(double_midpoint_anchors(), { 1, 2, 5, 10 }, "areal<80,15> -> double", reportTestCases, checked);
		f += expect_checked(checked, cases(5, false, 4), "areal<80,15> -> double", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "areal<80,15>", "double midpoints");
	}
	{
		// 52 significand bits, double's exponent range and one binade more
		using A = areal<64, 11>;
		int f = VerifyNativeRoundingMidpoints<A, float>(floatAnchors, { 1, 2, 5, 10, 20, 27 }, "areal<64,11> -> float", reportTestCases, checked);
		f += expect_checked(checked, cases(13, true, 6), "areal<64,11> -> float", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "areal<64,11>", "float midpoints");
	}
	nrOfFailedTestCases += ReportTestResult(VerifyLongDoubleMidpoints(reportTestCases), "areal<160,15>", "long double midpoints");
#endif
#if REGRESSION_LEVEL_2
	{
		// 112 significand bits
		using A = areal<128, 15>;
		int f = VerifyNativeRoundingMidpoints<A, double>(double_midpoint_anchors(), { 1, 2, 5, 10, 20, 40, 58 }, "areal<128,15> -> double", reportTestCases, checked);
		f += expect_checked(checked, cases(5, false, 7), "areal<128,15> -> double", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "areal<128,15>", "double midpoints");
	}
#endif
#if REGRESSION_LEVEL_3
#endif
#if REGRESSION_LEVEL_4
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime error: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
