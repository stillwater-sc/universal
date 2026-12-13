// exceptions.cpp : test suite for arithmetic exceptions of integer<> numbers
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// configure the number system
#define INTEGER_THROW_ARITHMETIC_EXCEPTION 1
#include <universal/number/integer/integer.hpp>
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

	std::string test_suite  = "integer arithmetic exceptions";
	std::string test_tag    = "exceptions";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	using Number = sw::universal::integer<16, uint16_t>;

	nrOfFailedTestCases += TestDivisionByZero<Number>(reportTestCases);

	// is an integer sqrt function useful?
	//nrOfFailedTestCases += TestNegativeSqrtArgument<Number>(reportTestCases);

#ifdef IMPLEMENTED

	// special value-add cases
	constexpr Number maxpos(SpecificValue::maxpos);
	constexpr Number minpos(SpecificValue::minpos);
	constexpr Number maxneg(SpecificValue::maxneg);
	nrOfFailedTestCases += TestOverflowOnAddition(reportTestCases, maxpos, maxpos);
	nrOfFailedTestCases += TestOverflowOnSubtraction(reportTestCases, maxneg, maxpos);
	nrOfFailedTestCases += TestOverflowOnMultiplication(reportTestCases, maxneg, maxpos);
	nrOfFailedTestCases += TestOverflowOnDivision(reportTestCases, maxneg, minpos);
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	{
		// x / 0 and x % 0 throw under INTEGER_THROW_ARITHMETIC_EXCEPTION, in every size and limb (#2207)
		nrOfFailedTestCases += ReportTestResult(TestDivisionByZero<integer<16, uint16_t>>(reportTestCases), "integer<16, uint16_t>", "x / 0 throws");
		nrOfFailedTestCases += ReportTestResult(TestDivisionByZero<integer<64, uint32_t>>(reportTestCases), "integer<64, uint32_t>", "x / 0 throws");
		nrOfFailedTestCases += ReportTestResult(TestDivisionByZero<integer<128, uint64_t>>(reportTestCases), "integer<128, uint64_t>", "x / 0 throws");
		int nrOfFailures = 0;
		auto throws = [](auto f) {
			try { f(); }
			catch (const universal_arithmetic_exception&) { return true; }
			catch (...) { return false; }
			return false;
		};
		using Number = integer<64, uint32_t>;
		if (!throws([] { Number a{ 7 }, z{ 0 }; Number r = a % z; (void)r; })) ++nrOfFailures;
		if (!throws([] { Number a{ 7 }, z{ 0 }; a /= z; })) ++nrOfFailures;
		if (!throws([] { Number a{ 7 }, z{ 0 }; a %= z; })) ++nrOfFailures;
		if (!throws([] { integer<12, uint8_t, IntegerNumberType::WholeNumber> a{ 3 }, z{ 0 }; auto r = a / z; (void)r; })) ++nrOfFailures;
		nrOfFailedTestCases += ReportTestResult(nrOfFailures, "integer", "x % 0, /=, %= and Whole throw");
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
catch (const sw::universal::integer_arithmetic_exception& err) {
	std::cerr << "Uncaught arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::integer_internal_exception& err) {
	std::cerr << "Uncaught internal exception: " << err.what() << std::endl;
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
