// native_rounding.cpp: ereal to float, double and long double rounds once (#2273, #2276)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// convert_to_ieee754<Real> added the limbs in Real, each addition rounding. A value just above a
// midpoint of Real was first rounded onto the midpoint, and the tie then went to even: the limbs
// 1 + 2^-24 and 2^-56 gave float 1 instead of 1 + 2^-23. The values here are built beside every
// kind of midpoint (verification/native_rounding_midpoints.hpp), as limbs of double (and of
// float, both narrower and as wide as the target), with deltas far below the target's precision.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#include <universal/number/ereal/ereal.hpp>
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

// the number of cases VerifyNativeRoundingMidpoints builds for nAnchors anchors (zero among them
// or not) and nk deltas, when the type holds them all
unsigned cases(unsigned nAnchors, bool zero, unsigned nk) { return nAnchors * 2u * (2u + 2u * nk) - (zero ? 2u : 0u); }

// the issue's value, and the special cases the exact path must leave alone
int VerifySpecialCases(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	auto check = [&](bool ok, const char* what) {
		if (ok) return;
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: " << what << '\n';
	};
	const ereal<> e = ereal<>(1.0 + 0x1p-24) + ereal<>(0x1p-56);
	check(float(e) == 0x1.000002p+0f, "float(ereal 1 + 2^-24 + 2^-56) is 1 + 2^-23");
	check(float(-e) == -0x1.000002p+0f, "float(-(1 + 2^-24 + 2^-56)) is -(1 + 2^-23)");
	const ereal<> below = ereal<>(1.0 + 0x1p-24) - ereal<>(0x1p-56);
	check(float(below) == 1.0f, "float(ereal 1 + 2^-24 - 2^-56) is 1");
	// 1 + 2^-53 + 2^-200: above double's midpoint by a limb far below it
	const ereal<> d = ereal<>(1.0) + ereal<>(0x1p-53) + ereal<>(0x1p-200);
	check(double(d) == 0x1.0000000000001p+0, "double(ereal 1 + 2^-53 + 2^-200) is 1 + 2^-52");
	check(double(ereal<>(1.0) + ereal<>(0x1p-53)) == 1.0, "double(ereal 1 + 2^-53) ties to 1");
	// zeros keep their sign; cancelling limbs give +0
	check(std::signbit(double(ereal<>(-0.0))), "double(ereal -0) is -0");
	check(double(ereal<>(1.0) - ereal<>(1.0)) == 0.0 && !std::signbit(double(ereal<>(1.0) - ereal<>(1.0))), "1 - 1 is +0");
	// non-finite values
	check(std::isinf(float(ereal<>(std::numeric_limits<double>::infinity()))), "float(ereal inf) is inf");
	check(std::isnan(float(ereal<>(std::numeric_limits<double>::quiet_NaN()))), "float(ereal NaN) is NaN");
	// out of float's range: overflow to inf, underflow to a signed zero
	check(float(ereal<>(1e300)) == std::numeric_limits<float>::infinity(), "float(ereal 1e300) is inf");
	check(float(ereal<>(-1e300)) == -std::numeric_limits<float>::infinity(), "float(ereal -1e300) is -inf");
	check(float(ereal<>(1e300) + ereal<>(1.0)) == std::numeric_limits<float>::infinity(), "float(ereal 1e300 + 1) is inf");
	const float tiny = float(ereal<>(-1e-60) + ereal<>(-1e-80));
	check(tiny == 0.0f && std::signbit(tiny), "float(ereal -1e-60 - 1e-80) is -0");
	return nrOfFailedTestCases;
}

// the conversions allocate an expansion for a multi-limb value, so they must let std::bad_alloc
// through: noexcept would turn it into std::terminate
static_assert(!noexcept(static_cast<float>(std::declval<const ereal<>&>())), "ereal -> float must not be noexcept");
static_assert(!noexcept(static_cast<double>(std::declval<const ereal<>&>())), "ereal -> double must not be noexcept");
static_assert(!noexcept(static_cast<double>(std::declval<const ereal<5, float>&>())), "ereal<5,float> -> double must not be noexcept");

// float limbs whose sum passes float's max, converted to double: the exact sum of the limbs
// overflowed a float partial sum (max + 2^103 is float's overflow midpoint, which rounds to inf),
// and a candidate at that midpoint could not be split back into float limbs
int VerifyBeyondLimbMax(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	auto check = [&](bool ok, const char* what) {
		if (ok) return;
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: " << what << '\n';
	};
	using E = ereal<5, float>;
	const double x = 0x1p128 - 0x1p103 - 0x1p75;            // limbs float max, 2^103, -2^75
	const E e(x);
	check(double(e) == x, "double(ereal<5,float> 2^128 - 2^103 - 2^75) is exact");
	check(double(-e) == -x, "double(-(2^128 - 2^103 - 2^75)) is exact");
	check(float(e) == std::numeric_limits<float>::max(), "float(ereal<5,float> 2^128 - 2^103 - 2^75) is float max");
#if LONG_DOUBLE_SUPPORT
	// float's overflow midpoint (ereal<5,float>(m) itself is inf, as the constructor narrows)
	const double m = 0x1p128 - 0x1p103;
	if constexpr (std::numeric_limits<long double>::digits >= 58) {
		// 2^128 - 2^103 - 2^70: 58 bits; the double nearest is the midpoint 2^128 - 2^103
		const long double y = 0x1p128L - 0x1p103L - 0x1p70L;
		check(double(E(y)) == m, "double(ereal<5,float> 2^128 - 2^103 - 2^70) is 2^128 - 2^103");
		check(float(E(y)) == std::numeric_limits<float>::max(), "float(ereal<5,float> 2^128 - 2^103 - 2^70) is float max");
		check(static_cast<long double>(E(y)) == y, "long double(ereal<5,float> 2^128 - 2^103 - 2^70) is exact");
	}
#endif
	return nrOfFailedTestCases;
}

// into long double (#2276): double limbs hold the midpoints of an x87 extended or binary128
// long double, and deltas far below them, within double's exponent range. A template, so that
// the sections a platform cannot run are not instantiated there.
template<typename LongDouble = long double>
int VerifyLongDoubleMidpoints(bool reportTestCases) {
	if constexpr (long_double_midpoints_supported()) {
		using E = ereal<>;
		unsigned checked = 0;
		const std::vector<LongDouble> anchors = long_double_midpoint_anchors(false, false, 500);   // 7
		int f = VerifyNativeRoundingMidpoints<E, LongDouble>(anchors, { 1, 2, 5, 10, 30, 60, 200, 400 }, "ereal<> -> long double", reportTestCases, checked);
		f += expect_checked(checked, cases(7, false, 8), "ereal<> -> long double", reportTestCases);
		return f;
	}
	else {
		return ReportLongDoubleMidpointsSkipped("ereal<>", reportTestCases);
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
	std::string test_suite  = "ereal conversion to native floating-point rounds once";
	std::string test_tag    = "native rounding";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases(true), "ereal", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
#if REGRESSION_LEVEL_1
	unsigned checked = 0;
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases(reportTestCases), "ereal", "special cases");
	nrOfFailedTestCases += ReportTestResult(VerifyBeyondLimbMax(reportTestCases), "ereal<5,float>", "beyond the limb's max");

	const std::vector<float> floatAnchors = float_midpoint_anchors(true, true);   // 13, zero among them
	const std::vector<int> ks = { 1, 2, 5, 10, 30, 60, 200, 800 };
	{
		// double limbs into float: the target is narrower than the limb
		using E = ereal<>;
		int f = VerifyNativeRoundingMidpoints<E, float>(floatAnchors, ks, "ereal<> -> float", reportTestCases, checked);
		f += expect_checked(checked, cases(13, true, 8), "ereal<> -> float", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "ereal<>", "float midpoints");
		// double limbs into double: the target is the limb. 2^-k of half an ulp of 1 underflows past k = 1021
		f = VerifyNativeRoundingMidpoints<E, double>(double_midpoint_anchors(), ks, "ereal<> -> double", reportTestCases, checked);
		f += expect_checked(checked, cases(5, false, 8), "ereal<> -> double", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "ereal<>", "double midpoints");
	}
	{
		// float limbs: into float, the target is the limb; into double, it is wider. A float limb
		// ends at 2^-149, so the deltas stay above it, and the float overflow anchor is left out:
		// ereal<5,float> cannot hold max + ulp/2. Nor the deltas of an anchor near 2^-100.
		using E = ereal<5, float>;
		std::vector<float> anchors = float_midpoint_anchors(false, false, 0);     // 5, near 1
		anchors.push_back(0x1.abcdeep+100f);
		const std::vector<int> kf = { 1, 2, 5, 10, 30, 60 };
		int f = VerifyNativeRoundingMidpoints<E, float>(anchors, kf, "ereal<5,float> -> float", reportTestCases, checked);
		f += expect_checked(checked, cases(6, false, 6), "ereal<5,float> -> float", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "ereal<5,float>", "float midpoints");
		f = VerifyNativeRoundingMidpoints<E, double>(double_midpoint_anchors(), kf, "ereal<5,float> -> double", reportTestCases, checked);
		f += expect_checked(checked, cases(5, false, 6), "ereal<5,float> -> double", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "ereal<5,float>", "double midpoints");
	}
	nrOfFailedTestCases += ReportTestResult(VerifyLongDoubleMidpoints(reportTestCases), "ereal<>", "long double midpoints");
#endif
#if REGRESSION_LEVEL_2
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
