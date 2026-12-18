//  exceptions.cpp : test suite for arithmetic exceptions of areal numbers
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// configure the number system
#define AREAL_THROW_ARITHMETIC_EXCEPTION 1
#include <universal/number/areal/areal.hpp>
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

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "areal arithmetic exceptions ";
	std::string test_tag    = "exceptions";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	using Number = sw::universal::areal<16, 5>;
	nrOfFailedTestCases += TestDivisionByZero<Number>(reportTestCases);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	{
		// x / 0 and a signalling NaN throw under AREAL_THROW_ARITHMETIC_EXCEPTION; a quiet NaN gives
		// NaN (#2207). areal has no sqrt, so there is no negative-argument case to check.
		using Number = sw::universal::areal<16, 5>;
		nrOfFailedTestCases += ReportTestResult(TestDivisionByZero<Number>(reportTestCases), "areal<16,5>", "1 / 0 throws");
		nrOfFailedTestCases += ReportTestResult(TestDivisionByZero<sw::universal::areal<32, 8, std::uint32_t>>(reportTestCases), "areal<32,8>", "1 / 0 throws");
		int nrOfFailures = 0;
		auto throwsAs = [](auto f, auto tag) {
			using Expected = decltype(tag);
			try { f(); }
			catch (const Expected&) { return true; }
			catch (...) { return false; }
			return false;
		};
		if (!throwsAs([] { Number a(1), b(SpecificValue::snan); Number c = a / b; (void)c; }, areal_divide_by_nan{})) ++nrOfFailures;
		if (!throwsAs([] { Number a(SpecificValue::snan), b(1); Number c = a / b; (void)c; }, areal_operand_is_nan{})) ++nrOfFailures;
		if (!throwsAs([] { Number a(0), b(0); Number c = a / b; (void)c; }, areal_divide_by_zero{})) ++nrOfFailures;
		try {
			Number a(1), b(SpecificValue::qnan);
			Number c = a / b;
			if (!c.isnan()) ++nrOfFailures;
			Number x(SpecificValue::qnan);   // a quiet NaN stays quiet through repeated division
			x /= Number(1);
			x /= Number(1);
			if (!x.isnan(NAN_TYPE_QUIET)) ++nrOfFailures;
		}
		catch (...) { ++nrOfFailures; }
		nrOfFailedTestCases += ReportTestResult(nrOfFailures, "areal<16,5>", "NaN operands");

		// a signalling NaN operand of +, -, * throws as in / (#2260); a quiet one gives a quiet NaN
		nrOfFailures = 0;
		if (!throwsAs([] { Number a(SpecificValue::snan), b(1); Number c = a + b; (void)c; }, areal_operand_is_nan{})) ++nrOfFailures;
		if (!throwsAs([] { Number a(1), b(SpecificValue::snan); Number c = a + b; (void)c; }, areal_operand_is_nan{})) ++nrOfFailures;
		if (!throwsAs([] { Number a(SpecificValue::snan), b(1); Number c = a - b; (void)c; }, areal_operand_is_nan{})) ++nrOfFailures;
		if (!throwsAs([] { Number a(1), b(SpecificValue::snan); Number c = a - b; (void)c; }, areal_operand_is_nan{})) ++nrOfFailures;
		if (!throwsAs([] { Number a(SpecificValue::snan), b(1); Number c = a * b; (void)c; }, areal_operand_is_nan{})) ++nrOfFailures;
		if (!throwsAs([] { Number a(1), b(SpecificValue::snan); Number c = a * b; (void)c; }, areal_operand_is_nan{})) ++nrOfFailures;
		try {
			Number q(SpecificValue::qnan), one(1);
			if (!(q + one).isnan(NAN_TYPE_QUIET) || !(one - q).isnan(NAN_TYPE_QUIET) || !(q * one).isnan(NAN_TYPE_QUIET)) ++nrOfFailures;
		}
		catch (...) { ++nrOfFailures; }
		nrOfFailedTestCases += ReportTestResult(nrOfFailures, "areal<16,5>", "signalling NaN in +, -, *");

		// an invalid operation delivers the quiet NaN, so dividing by it does not throw (#2234)
		nrOfFailures = 0;
		try {
			Number inf(SpecificValue::infpos), zero(0), one(1);
			Number c = one / (inf - inf);
			if (!c.isnan(NAN_TYPE_QUIET)) ++nrOfFailures;
			c = (zero * inf) / one;
			if (!c.isnan(NAN_TYPE_QUIET)) ++nrOfFailures;
			c = one / (inf / inf);
			if (!c.isnan(NAN_TYPE_QUIET)) ++nrOfFailures;
		}
		catch (...) { ++nrOfFailures; }
		nrOfFailedTestCases += ReportTestResult(nrOfFailures, "areal<16,5>", "invalid operation -> quiet NaN");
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
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << '\n';
	return EXIT_FAILURE;
}
