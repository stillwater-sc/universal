// constants.cpp: test suite runner for creating and verifying Google Brain float constants
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <limits>
#include <cmath>
#include <universal/number/bfloat16/bfloat16.hpp>
#include <universal/number/bfloat16/math/constants/constants.hpp>
#include <universal/verification/test_suite.hpp>

// each stored constant is the bfloat16 nearest the true value: no closer to it than either
// neighbouring encoding (the true values are given to double precision)
int VerifyConstant(const sw::universal::bfloat16& c, double value, const char* name, bool reportTestCases) {
	using namespace sw::universal;
	bfloat16 below, above;
	below.setbits(c.bits() - 1u);
	above.setbits(c.bits() + 1u);
	double distance = std::abs(double(c) - value);
	if (distance <= std::abs(double(below) - value) && distance <= std::abs(double(above) - value)) return 0;
	if (reportTestCases) std::cout << "FAIL: " << name << " = " << c << " is not the bfloat16 nearest " << value << '\n';
	return 1;
}

int VerifyConstants(bool reportTestCases) {
	using namespace sw::universal;
	constexpr double pi = 3.14159265358979323846;
	int nrOfFailedTestCases = 0;
	nrOfFailedTestCases += VerifyConstant(bf_pi_4,     pi / 4.0,                 "bf_pi_4",     reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_pi_3,     pi / 3.0,                 "bf_pi_3",     reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_pi_2,     pi / 2.0,                 "bf_pi_2",     reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_pi,       pi,                       "bf_pi",       reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_3pi_4,    3.0 * pi / 4.0,           "bf_3pi_4",    reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_3pi_2,    3.0 * pi / 2.0,           "bf_3pi_2",    reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_2pi,      2.0 * pi,                 "bf_2pi",      reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_1_pi,     1.0 / pi,                 "bf_1_pi",     reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_2_pi,     2.0 / pi,                 "bf_2_pi",     reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_2_sqrtpi, 1.12837916709551257390,   "bf_2_sqrtpi", reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_sqrt2,    1.41421356237309504880,   "bf_sqrt2",    reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_1_sqrt2,  0.70710678118654752440,   "bf_1_sqrt2",  reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_e,        2.71828182845904523536,   "bf_e",        reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_log2e,    1.44269504088896340736,   "bf_log2e",    reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_log10e,   0.43429448190325182765,   "bf_log10e",   reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_ln2,      0.69314718055994530942,   "bf_ln2",      reportTestCases);
	nrOfFailedTestCases += VerifyConstant(bf_ln10,     2.30258509299404568402,   "bf_ln10",     reportTestCases);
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

	std::string test_suite  = "bfloat16 constants";
	std::string test_tag    = "bfloat16 constants";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

    {
		bfloat16 a;
		a = bf_1_pi; // assign 1/pi

		ReportValue(a);
    }

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else  // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyConstants(reportTestCases), "bfloat16", "constants");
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
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception : " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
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
