// performance.cpp: test suite runner for measuring performance off adaptive precision decimal integers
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

// minimum set of include files to reflect source code dependencies
#include <universal/number/edecimal/edecimal.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/benchmark/performance_runner.hpp>

namespace sw::universal::internal {

	// a workload whose result is wrong counts here; it used to print a "-" and carry on (#2207)
	inline int workloadFailures = 0;

	// Generic set of adds and subtracts for a given number system type
	template<typename Scalar>
	void AdditionSubtractionWorkload(size_t NR_OPS) {
	Scalar a{0}, b{0}, c{0}, d{0};
	    a = "1234567890123456789012345";
	    b = a;
		// we are doing two adds per loop, so half the NR_OPS
		NR_OPS >>= 1;
		for (size_t i = 0; i < NR_OPS; ++i) {
			c = a + b;
			d = c - a;
		}
		//		std::cout << a << ' ' << b << ' ' << c << ' ' << d << '\n';
		if (!(d == a)) ++workloadFailures;
	}

	// Generic set of multiplies for a given number system type
	template<typename Scalar>
	void MultiplicationWorkload(size_t NR_OPS) {
		Scalar a{0}, b{0}, c{0}, d{0};
	    a = "1234567890123456789012345";
	    b = 10;
	    d = a * b;
		for (size_t i = 0; i < NR_OPS; ++i) {
			c = a * b;
		}
		//		std::cout << a << ' ' << b << ' ' << c << ' ' << d << '\n';
		if (!(c == d)) ++workloadFailures;
	}

	// Generic set of divides for a given number system type
	template<typename Scalar>
	void DivisionWorkload(size_t NR_OPS) {
		Scalar a{0}, b{0}, c{0}, d{0};
	    a = "1234567890123456789012345";
	    b = 5;
	    d = a / b;
		for (size_t i = 0; i < NR_OPS; ++i) {
			c = a / b;
		}
		//		std::cout << a << ' ' << b << ' ' << c << ' ' << d << '\n';
		if (!(c == d)) ++workloadFailures;
	}

	// Generic set of remainders for a given number system type
	template<typename Scalar>
	void RemainderWorkload(size_t NR_OPS) {
		Scalar a{0}, b{0}, c{0}, d{0};
	    a = "1234567890123456789012345";
	    b = 5;
		for (size_t i = 0; i < NR_OPS; ++i) {
			c = a % b;
		}
		//		std::cout << a << ' ' << b << ' ' << c << ' ' << d << '\n';
		if (!(c == 0l)) ++workloadFailures;
	}

	// the workloads compare an operator against itself; these pin the values they compute
	inline int VerifyWorkloadValues(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		edecimal a;
		a = "1234567890123456789012345";
		auto expect = [&](const edecimal& got, const char* expected, const char* what) {
			edecimal e;
			e = expected;
			if (!(got == e)) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL: " << what << " = " << got << ", expected " << expected << '\n';
			}
		};
		expect(a + a, "2469135780246913578024690", "a + a");
		expect((a + a) - a, "1234567890123456789012345", "(a + a) - a");
		expect(a * edecimal(10), "12345678901234567890123450", "a * 10");
		expect(a / edecimal(5), "246913578024691357802469", "a / 5");
		expect(a % edecimal(5), "0", "a % 5");
		expect(a % edecimal(7), "2", "a % 7");
		return nrOfFailedTestCases;
	}

	// a few operations of each workload, to check their results; cheap at -O0
	inline int VerifyWorkloads() {
		workloadFailures = 0;
		AdditionSubtractionWorkload<edecimal>(64);
		MultiplicationWorkload<edecimal>(32);
		DivisionWorkload<edecimal>(16);
		RemainderWorkload<edecimal>(16);
		return workloadFailures;
	}

	void TestArithmeticOperatorPerformance() {
	    using namespace sw::universal;
	    std::cout << "\nArithmetic operator performance\n";

	    size_t NR_OPS = 128ull * 1024ull * 4ull;
	    PerformanceRunner("edecimal 25 digits   add/subtract  ", AdditionSubtractionWorkload<sw::universal::edecimal>, NR_OPS);

	    NR_OPS = 64ull * 1024ull;
	    PerformanceRunner("edecimal 25 digits   multiplication", MultiplicationWorkload<sw::universal::edecimal>, NR_OPS);

	    NR_OPS = 16ull * 1024ull;
	    PerformanceRunner("edecimal 25 digits   division      ", DivisionWorkload<sw::universal::edecimal>, NR_OPS);

	    NR_OPS = 16ull * 1024ull;
	    PerformanceRunner("edecimal 25 digits   remainder     ", RemainderWorkload<sw::universal::edecimal>, NR_OPS);
    }

}  // namespace sw::universal::internal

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

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "edecimal performance testing";
	std::string test_tag    = "edecimal performance";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	internal::TestArithmeticOperatorPerformance();
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(internal::VerifyWorkloadValues(reportTestCases), "edecimal", "workload values");
	nrOfFailedTestCases += ReportTestResult(internal::VerifyWorkloads(), "edecimal", "workloads");
#endif

#if REGRESSION_LEVEL_2
	// the timed runs: they check their results too
	internal::workloadFailures = 0;
	internal::TestArithmeticOperatorPerformance();
	nrOfFailedTestCases += ReportTestResult(internal::workloadFailures, "edecimal", "timed workloads");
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
