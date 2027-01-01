// division.cpp: test suite runner for dfixpnt division tests
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>

#define DFIXPNT_THROW_ARITHMETIC_EXCEPTION 1
#include <limits>
#include <universal/number/dfixpnt/dfixpnt.hpp>

#include <universal/verification/test_suite.hpp>

#define MANUAL_TESTING 0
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

	std::string test_suite  = "dfixpnt division tests";
	std::string test_tag    = "dfixpnt division";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	{
		using Dfp = dfixpnt<8, 3>;

		// exact division
		{
			Dfp a(42), b(6);
			Dfp c = a / b;
			if (c.to_string() != "7.000") {
				++nrOfFailedTestCases;
				if (reportTestCases) ReportTestResult(1, "42 / 6 = 7", test_tag);
			}
		}

		// division with fractional result
		{
			Dfp a(10), b(4);
			Dfp c = a / b;
			if (c.to_string() != "2.500") {
				++nrOfFailedTestCases;
				if (reportTestCases) ReportTestResult(1, "10 / 4 = 2.500", test_tag);
			}
		}

		// division by one
		{
			Dfp a(99), b(1);
			Dfp c = a / b;
			if (c.to_string() != "99.000") {
				++nrOfFailedTestCases;
				if (reportTestCases) ReportTestResult(1, "99 / 1 = 99", test_tag);
			}
		}

		// sign handling
		{
			Dfp a(12), b(-3);
			Dfp c = a / b;
			if (c.to_string() != "-4.000") {
				++nrOfFailedTestCases;
				if (reportTestCases) ReportTestResult(1, "12 / (-3) = -4", test_tag);
			}
		}
		{
			Dfp a(-12), b(-3);
			Dfp c = a / b;
			if (c.to_string() != "4.000") {
				++nrOfFailedTestCases;
				if (reportTestCases) ReportTestResult(1, "(-12) / (-3) = 4", test_tag);
			}
		}

		// zero dividend
		{
			Dfp a(0), b(5);
			Dfp c = a / b;
			if (!c.iszero()) {
				++nrOfFailedTestCases;
				if (reportTestCases) ReportTestResult(1, "0 / 5 = 0", test_tag);
			}
		}
	}
	// with the throw on, x / 0 throws dfixpnt_divide_by_zero, in both modes (#2152)
	{
		bool thrownSat = false, thrownMod = false;
		try { dfixpnt<4, 2, DecimalEncoding::BCD, false> a(1.5), z(0); a /= z; } catch (const dfixpnt_divide_by_zero&) { thrownSat = true; }
		try { dfixpnt<4, 2, DecimalEncoding::BCD, true>  a(1.5), z(0); a /= z; } catch (const dfixpnt_divide_by_zero&) { thrownMod = true; }
		if (!thrownSat || !thrownMod) nrOfFailedTestCases += ReportTestResult(1, "x / 0 throws dfixpnt_divide_by_zero", test_tag);
	}
	// and so does a zero native divisor, and a zero dfixpnt divisor of a native dividend, an infinite
	// one included (#2370; inf / 0 returned maxpos in Saturate)
	{
		using S = dfixpnt<4, 2, DecimalEncoding::BCD, false>;
		using M = dfixpnt<4, 2, DecimalEncoding::BCD, true>;
		const double inf = std::numeric_limits<double>::infinity();
		int missed = 0;
		auto expect_throw = [&missed](auto f) { try { f(); ++missed; } catch (const dfixpnt_divide_by_zero&) {} };
		expect_throw([] { S a(1.5); (void)(a / 0); });
		expect_throw([] { M a(1.5); (void)(a / 0.0); });
		expect_throw([] { S a(1.5); a /= 0; });
		expect_throw([] { S z(0); (void)(5 / z); });
		expect_throw([] { M z(0); (void)(2.5 / z); });
		expect_throw([inf] { S z(0); (void)(inf / z); });
		expect_throw([inf] { M z(0); (void)(-inf / z); });
		if (missed != 0) nrOfFailedTestCases += ReportTestResult(missed, "native / 0 and native / dfixpnt(0) throw dfixpnt_divide_by_zero", test_tag);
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
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Uncaught universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Uncaught universal internal exception: " << err.what() << std::endl;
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
