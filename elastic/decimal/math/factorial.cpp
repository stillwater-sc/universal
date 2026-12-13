// factorial.cpp: test suite runner for factorials on adaptive precision decimal integers
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <limits>
#include <sstream>

// minimum set of include files to reflect source code dependencies
#include <universal/number/edecimal/edecimal.hpp>
#include <universal/verification/test_suite.hpp>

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
#define REGRESSION_LEVEL_2 0
#define REGRESSION_LEVEL_3 0
#define REGRESSION_LEVEL_4 0
#endif

namespace sw { namespace universal {

	inline edecimal Factorial(unsigned n) {
		edecimal f(1);
		for (unsigned k = 2; k <= n; ++k) f *= edecimal(static_cast<long long>(k));
		return f;
	}

	inline std::string DecimalString(const edecimal& v) {
		std::stringstream s;
		s << v;
		return s.str();
	}

	// n! by repeated multiplication, against native unsigned long long up to 20!, and against exact
	// values past 64 bits (from Python's math.factorial)
	inline int VerifyFactorials(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		unsigned long long native = 1;
		for (unsigned n = 0; n <= 20; ++n) {
			if (n > 1) native *= n;
			if (DecimalString(Factorial(n)) != std::to_string(native)) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL: " << n << "! = " << Factorial(n) << ", expected " << native << '\n';
			}
		}
		struct { unsigned n; const char* value; } exact[] = {
			{ 25, "15511210043330985984000000" },
			{ 50, "30414093201713378043612608166064768844377641568960512000000000000" },
			{ 100, "93326215443944152681699238856266700490715968264381621468592963895217599993229915608941463976156518286253697920827223758251185210916864000000000000000000000000" },
		};
		for (const auto& e : exact) {
			const std::string got = DecimalString(Factorial(e.n));
			if (got != e.value) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL: " << e.n << "! = " << got << ", expected " << e.value << '\n';
			}
		}
		// division undoes the multiplication: n! / (n-1)! == n, with no remainder
		edecimal previous = Factorial(59);
		for (unsigned n = 60; n <= 80; ++n) {
			const edecimal current = previous * edecimal(static_cast<long long>(n));
			if (current / previous != edecimal(static_cast<long long>(n)) || !(current % previous).iszero()) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL: " << n << "! / " << (n - 1) << "! != " << n << '\n';
			}
			previous = current;
		}
		return nrOfFailedTestCases;
	}

	// 1000! has 2568 digits, a digit sum of 10539, and 249 trailing zeros
	inline int VerifyLargeFactorial(bool reportTestCases) {
		const std::string s = DecimalString(Factorial(1000));
		unsigned digitSum = 0;
		for (char c : s) digitSum += static_cast<unsigned>(c - '0');
		const std::size_t trailingZeros = s.size() - 1 - s.find_last_not_of('0');
		if (s.size() == 2568 && digitSum == 10539 && trailingZeros == 249) return 0;
		if (reportTestCases) std::cerr << "FAIL: 1000! has " << s.size() << " digits, digit sum " << digitSum << ", " << trailingZeros << " trailing zeros\n";
		return 1;
	}

}}  // namespace sw::universal

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "adaptive precision decimal integer factorial validation";
	std::string test_tag    = "edecimal factorial";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	std::cout << "25! = " << Factorial(25) << '\n';
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyFactorials(reportTestCases), "edecimal", "n! to 100!");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyLargeFactorial(reportTestCases), "edecimal", "1000!");
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
#endif  // MANUAL_TESTING

	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
}
catch (char const* msg) {
	std::cerr << msg << std::endl;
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
