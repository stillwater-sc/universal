// pow.cpp: test suite runner for pow function for quad-double (qd) floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <limits>
#include <string>
#include <universal/number/qd/qd.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/multidouble_pow_specials.hpp>

// generate specific test case
template<typename Ty>
void GenerateTestCase(Ty fa, Ty fb) {
	unsigned precision = 25;
	unsigned width = 30;
	Ty fref;
	sw::universal::qd a, b, ref, v;
	a = fa;
	b = fb;
	fref = std::pow(fa, fb);
	ref = fref;
	v = sw::universal::pow(a, b);
	auto oldPrec = std::cout.precision();
	std::cout << std::setprecision(precision);
	std::cout << " -> pow(" << fa << "," << fb << ") = " << std::setw(width) << fref << std::endl;
	std::cout << " -> pow( " << a << "," << b << ")  = " << v << '\n' << to_binary(v) << '\n';
	std::cout << to_binary(ref) << "\n -> reference\n";
	std::cout << (ref == v ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(oldPrec);
}

// pow(qd, int) is exact for powers of two and small integers; pow(qd, qd) goes through exp and log and
// stays within two qd epsilons (#2205: the manual branch held these checks, and noted exp as wrong, which
// #2177 fixed)
int VerifyQdPow(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTests = 0;
	auto fail = [&](const std::string& what) {
		++nrOfFailedTests;
		if (reportTestCases) std::cerr << "FAIL: " << what << '\n';
	};
	const qd eps = std::numeric_limits<qd>::epsilon();
	auto close = [&](const qd& v, const qd& ref) { return abs(v - ref) <= 2.0 * eps * abs(ref); };
	for (int i = -40; i <= 40; ++i) {
		const qd ref(std::ldexp(1.0, i));
		if (!(pow(qd(2.0), i) == ref)) fail("pow(2, " + std::to_string(i) + ") is not 2^" + std::to_string(i));
		if (!close(pow(qd(2.0), qd(i)), ref)) fail("pow(2, qd(" + std::to_string(i) + ")) is not within 2 eps of 2^" + std::to_string(i));
		if (!(pow(qd(1.0), i) == qd(1.0))) fail("pow(1, " + std::to_string(i) + ") is not 1");
	}
	if (!(pow(qd(3.0), 20) == qd(3486784401.0))) fail("pow(3, 20) is not 3486784401");
	if (!(pow(qd(10.0), -3) == qd(1.0) / qd(1000.0))) fail("pow(10, -3) is not 1/1000");
	if (!(pow(qd(7.5), 0) == qd(1.0)) || !(pow(qd(7.5), qd(0.0)) == qd(1.0))) fail("pow(7.5, 0) is not 1");
	if (!close(pow(qd(2.0), qd(0.5)), sqrt(qd(2.0)))) fail("pow(2, 0.5) is not within 2 eps of sqrt(2)");
	if (!close(pow(qd(9.0), qd(0.5)), qd(3.0))) fail("pow(9, 0.5) is not within 2 eps of 3");
	if (!close(pow(qd(1.5), qd(3.0)), qd(3.375))) fail("pow(1.5, 3.0) is not within 2 eps of 3.375");
	if (!close(pow(qd_e, qd(1.0)), qd_e)) fail("pow(e, 1) is not within 2 eps of e");
	return nrOfFailedTests;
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

	std::string test_suite  = "quad-double mathlib power function validation";
	std::string test_tag    = "pow";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	// generate individual testcases to hand trace/debug
	GenerateTestCase(4.0, 2.0);

	// integer pown is working
	qd a{ 1.0 };
	for (int i = 0; i < 30; ++i) {
		std::string tag = "pow(1.0, " + std::to_string(i) + ")";
		std::cout << std::setw(25) << tag << " : " << pow(a, i) << '\n';
	}
	a = 2.0;

	for (int i = 0; i < 30; ++i) {
		std::string tag = "pow(2.0, " + std::to_string(i) + ")";
		std::cout << std::setw(25) << tag << " : " << pow(a, i) << '\n';
	}

	for (int i = 0; i < 30; ++i) {
		std::string tag = "pow(2.0, " + std::to_string(i) + ")";
		std::cout << std::setw(25) << tag << " : " << pow(a, qd(i)) << '\n';
	}

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors
#else

	nrOfFailedTestCases += ReportTestResult(multidouble_verification::VerifyPowSpecialCases<qd>("qd", reportTestCases), "qd", "pow special cases");

	nrOfFailedTestCases += ReportTestResult(VerifyQdPow(reportTestCases), "qd", test_tag);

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
