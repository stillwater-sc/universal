// conversion.cpp : test suite runner for floatcascade construction and conversion 
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>

#include <universal/internal/floatcascade/floatcascade.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// a double converts into every floatcascade and back unchanged, signed zero, subnormals, infinities
	// and NaN included; widening copies the components and zero-fills; a decimal string parses to the
	// double nearest it (#2205; this test was an empty skeleton)
	template<size_t N>
	int VerifyDoubleRoundTrip(bool reportTestCases) {
		int nrOfFailedTests = 0;
		const double values[] = { 0.0, -0.0, 1.0, -1.0, 0.1, 1.0e300, -1.0e-300,
		                          std::numeric_limits<double>::denorm_min(), (std::numeric_limits<double>::max)(),
		                          std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity() };
		for (double d : values) {
			const double back = floatcascade<N>(d).to_double();
			if (std::bit_cast<std::uint64_t>(back) != std::bit_cast<std::uint64_t>(d)) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: floatcascade<" << N << ">(" << d << ").to_double() is " << back << '\n';
			}
		}
		if (!std::isnan(floatcascade<N>(std::numeric_limits<double>::quiet_NaN()).to_double())) {
			++nrOfFailedTests;
			if (reportTestCases) std::cerr << "FAIL: floatcascade<" << N << ">(NaN) does not convert to NaN\n";
		}
		return nrOfFailedTests;
	}

	int VerifyWidening(bool reportTestCases) {
		int nrOfFailedTests = 0;
		const floatcascade<2> pair(std::array<double, 2>{ 3.0, 0x1p-60 });
		const floatcascade<4> wide(pair);
		floatcascade<4> assigned(7.0);
		assigned = pair;
		const floatcascade<4>* widened[] = { &wide, &assigned };
		for (const floatcascade<4>* w : widened) {
			if ((*w)[0] != 3.0 || (*w)[1] != 0x1p-60 || (*w)[2] != 0.0 || (*w)[3] != 0.0) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: widening floatcascade<2>(3, 2^-60) to floatcascade<4> gave " << (*w)[0] << ", " << (*w)[1] << ", " << (*w)[2] << ", " << (*w)[3] << '\n';
			}
		}
		return nrOfFailedTests;
	}

	template<size_t N>
	int VerifyParse(bool reportTestCases) {
		int nrOfFailedTests = 0;
		const char* texts[] = { "0.1", "-2.5", "1e300", "3.14159265358979323846264338327950288", "12.5e-2" };
		const double nearest[] = { 0.1, -2.5, 1e300, 3.14159265358979323846264338327950288, 0.125 };
		for (size_t i = 0; i < sizeof(nearest) / sizeof(nearest[0]); ++i) {
			floatcascade<N> v;
			if (!v.parse(texts[i]) || v.to_double() != nearest[i]) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: floatcascade<" << N << ">.parse(\"" << texts[i] << "\") converts to " << v.to_double() << '\n';
			}
		}
		return nrOfFailedTests;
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

	std::string test_suite  = "floatcascade conversion validation";
	std::string test_tag    = "conversion";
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
	nrOfFailedTestCases += ReportTestResult(VerifyDoubleRoundTrip<1>(reportTestCases), "floatcascade<1>", "double round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyDoubleRoundTrip<2>(reportTestCases), "floatcascade<2>", "double round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyDoubleRoundTrip<3>(reportTestCases), "floatcascade<3>", "double round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyDoubleRoundTrip<4>(reportTestCases), "floatcascade<4>", "double round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyWidening(reportTestCases), "floatcascade<2> -> <4>", "widening");
	nrOfFailedTestCases += ReportTestResult(VerifyParse<2>(reportTestCases), "floatcascade<2>", "parse");
	nrOfFailedTestCases += ReportTestResult(VerifyParse<4>(reportTestCases), "floatcascade<4>", "parse");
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
