// native_long_double_off.cpp: fixpnt with a long double operand when LONG_DOUBLE_SUPPORT is 0
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// MSVC, riscv without binary128, and gcc where long double is double build with LONG_DOUBLE_SUPPORT 0,
// where fixpnt has no long double constructor. a + 2.25L did not compile there: the long double
// operators were not gated, and fixpnt(long double) was ambiguous (#2369). The operand now computes
// as the double it converts to. This file compiling is the test; the values check the result.
#define LONG_DOUBLE_SUPPORT 0
#include <universal/utility/directives.hpp>
#include <iostream>

#define FIXPNT_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_suite.hpp>

static_assert(!LONG_DOUBLE_SUPPORT, "this test must build with LONG_DOUBLE_SUPPORT 0");

namespace sw { namespace universal {

	template<typename T>
	int VerifyLongDoubleOperands(bool reportTestCases) {
		int fails = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << type_tag(T()) << ' ' << what << '\n';
			}
		};
		const T a(1);
		check(a + 2.25L == T(3.25), "1 + 2.25L == 3.25");
		check(2.25L - a == T(1.25), "2.25L - 1 == 1.25");
		check(a * 1.5L == T(1.5), "1 * 1.5L == 1.5");
		check(3.0L / T(2) == T(1.5), "3.0L / 2 == 1.5");
		check(T(5) % 2.0L == T(1), "5 % 2.0L == 1");
		T b(1);
		b += 1.5L;
		b /= 2.0L;
		check(b == T(1.25), "(1 += 1.5L) /= 2.0L == 1.25");
		// an operand out of range: the exact result, as for double (Saturate: 6, not 3.9375)
		check(T(-4) + 10.0L == T(-4) + 10.0, "-4 + 10.0L == -4 + 10.0");
		return fails;
	}

}} // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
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

	std::string test_suite  = "fixpnt long double operands without LONG_DOUBLE_SUPPORT";
	std::string test_tag    = "long double operand";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += VerifyLongDoubleOperands<fixpnt<8, 4, Saturate, uint8_t>>(true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyLongDoubleOperands<fixpnt<8, 4, Saturate, uint8_t>>(reportTestCases), "fixpnt<8,4,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyLongDoubleOperands<fixpnt<8, 4, Modulo, uint8_t>>(reportTestCases), "fixpnt<8,4,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyLongDoubleOperands<fixpnt<64, 32, Saturate, uint32_t>>(reportTestCases), "fixpnt<64,32,Saturate>", test_tag);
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
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::fixpnt_arithmetic_exception& err) {
	std::cerr << "Uncaught fixpnt arithmetic exception: " << err.what() << std::endl;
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
