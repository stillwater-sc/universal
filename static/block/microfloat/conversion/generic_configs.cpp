// generic_configs.cpp: the special encodings of microfloat configurations beyond the named aliases
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Each configuration's encodings are decoded against an independent reference
// (verification/microfloat_reference.hpp), and its maxpos must be finite (#2358). A configuration
// with NaN but no inf, other than the 8-bit e4m3 layout, took maxpos from the e4m3 rule and isnan
// from the IEEE rule, so microfloat<6,3,false,true,false> decoded 20 and 24 to NaN and
// numeric_limits::max() was a NaN; with inf but no NaN, maxpos sat above the inf encoding.
#include <universal/utility/directives.hpp>

#define MICROFLOAT_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/microfloat/microfloat.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/microfloat_reference.hpp>

#include <cmath>
#include <iostream>
#include <limits>
#include <string>

namespace {

	// numeric_limits answers at compile time (#2358: epsilon() and round_error() were not constexpr)
	static_assert(float(std::numeric_limits<sw::universal::e4m3>::epsilon()) == 0.125f, "e4m3 epsilon is 2^-3");
	static_assert(float(std::numeric_limits<sw::universal::e5m2>::epsilon()) == 0.25f, "e5m2 epsilon is 2^-2");
	static_assert(float(std::numeric_limits<sw::universal::e2m1>::round_error()) == 0.5f, "round_error is 1/2");

	// maxpos is finite, the largest finite value, and every finite value converts to itself; ++
	// from below maxpos reaches it and stops there, and the next value up overflows by the policy
	template<typename Microfloat>
	int VerifyMaxposAndRoundTrip(bool reportTestCases, const std::string& tag) {
		using namespace sw::universal::microfloat_reference;
		int nrOfFailedTests = 0;
		auto fail = [&](const std::string& what) {
			++nrOfFailedTests;
			if (reportTestCases) std::cerr << "  FAIL " << tag << ": " << what << '\n';
		};
		const Microfloat maxpos = std::numeric_limits<Microfloat>::max();
		if (maxpos.isnan() || maxpos.isinf()) fail("maxpos is not finite");
		const float maxValue = float(maxpos);
		for (unsigned code = 0; code < (1u << Microfloat::nbits); ++code) {
			Microfloat a{};
			a.setbits(code);
			if (a.isnan() || a.isinf()) continue;
			const float v = float(a);
			if (std::fabs(v) > maxValue) fail("finite value " + std::to_string(v) + " is above maxpos");
			Microfloat b(v);
			if (b.bits() != a.bits() && !(a.iszero() && b.iszero() && a.isneg() == b.isneg())) {
				fail("value " + std::to_string(v) + " does not convert to itself");
			}
		}
		Microfloat below = maxpos;
		--below;
		++below;
		if (below.bits() != maxpos.bits()) fail("++ from below maxpos does not reach maxpos");
		++below;
		if (below.bits() != maxpos.bits()) fail("++maxpos moves");
		return nrOfFailedTests;
	}

}  // anonymous namespace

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

	std::string test_suite  = "microfloat generic configurations";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	using NaNOnly6     = microfloat<6, 3, false, true, false>;
	using NaNOnly4     = microfloat<4, 3, false, true, false>;   // no fraction bits
	using InfOnly8     = microfloat<8, 5, true, false, false>;
	using InfOnly4     = microfloat<4, 3, true, false, false>;    // no fraction bits
	using Neither8     = microfloat<8, 4, false, false, false>;
	using Neither4     = microfloat<4, 3, false, false, true>;    // no fraction bits
	using IEEE6        = microfloat<6, 2, true, true, false>;

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyDecode<NaNOnly6>(reportTestCases), "microfloat<6,3,nan>", "decode");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors

#else

#if REGRESSION_LEVEL_1
	// the named aliases
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<e2m1>(reportTestCases), "e2m1", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<e2m3>(reportTestCases), "e2m3", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<e3m2>(reportTestCases), "e3m2", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<e4m3fn>(reportTestCases), "e4m3fn", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<e4m3_saturating>(reportTestCases), "e4m3_saturating", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<e5m2>(reportTestCases), "e5m2", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<e5m2_saturating>(reportTestCases), "e5m2_saturating", "decode");

	// configurations without an alias
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<NaNOnly6>(reportTestCases), "microfloat<6,3,nan>", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<NaNOnly4>(reportTestCases), "microfloat<4,3,nan>", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<InfOnly8>(reportTestCases), "microfloat<8,5,inf>", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<InfOnly4>(reportTestCases), "microfloat<4,3,inf>", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<Neither8>(reportTestCases), "microfloat<8,4>", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<Neither4>(reportTestCases), "microfloat<4,3,sat>", "decode");
	nrOfFailedTestCases += ReportTestResult(VerifyDecode<IEEE6>(reportTestCases), "microfloat<6,2,inf,nan>", "decode");

	nrOfFailedTestCases += ReportTestResult(VerifyMaxposAndRoundTrip<e4m3fn>(reportTestCases, "e4m3fn"), "e4m3fn", "maxpos and round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyMaxposAndRoundTrip<e5m2>(reportTestCases, "e5m2"), "e5m2", "maxpos and round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyMaxposAndRoundTrip<NaNOnly6>(reportTestCases, "microfloat<6,3,nan>"), "microfloat<6,3,nan>", "maxpos and round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyMaxposAndRoundTrip<NaNOnly4>(reportTestCases, "microfloat<4,3,nan>"), "microfloat<4,3,nan>", "maxpos and round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyMaxposAndRoundTrip<InfOnly8>(reportTestCases, "microfloat<8,5,inf>"), "microfloat<8,5,inf>", "maxpos and round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyMaxposAndRoundTrip<InfOnly4>(reportTestCases, "microfloat<4,3,inf>"), "microfloat<4,3,inf>", "maxpos and round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyMaxposAndRoundTrip<Neither4>(reportTestCases, "microfloat<4,3,sat>"), "microfloat<4,3,sat>", "maxpos and round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyMaxposAndRoundTrip<IEEE6>(reportTestCases, "microfloat<6,2,inf,nan>"), "microfloat<6,2,inf,nan>", "maxpos and round trip");

	// max_exponent: one more than maxpos's scale
	{
		int nrOfFailedTests = 0;
		auto check = [&](int got, int expected, const char* tag) {
			if (got != expected) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "  FAIL " << tag << " max_exponent " << got << ", expected " << expected << '\n';
			}
		};
		check(std::numeric_limits<NaNOnly6>::max_exponent, std::ilogb(float(std::numeric_limits<NaNOnly6>::max())) + 1, "microfloat<6,3,nan>");
		check(std::numeric_limits<NaNOnly4>::max_exponent, std::ilogb(float(std::numeric_limits<NaNOnly4>::max())) + 1, "microfloat<4,3,nan>");
		check(std::numeric_limits<InfOnly8>::max_exponent, std::ilogb(float(std::numeric_limits<InfOnly8>::max())) + 1, "microfloat<8,5,inf>");
		check(std::numeric_limits<e4m3>::max_exponent, 9, "e4m3");
		check(std::numeric_limits<e5m2>::max_exponent, 16, "e5m2");
		nrOfFailedTestCases += ReportTestResult(nrOfFailedTests, "microfloat", "max_exponent");
	}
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
