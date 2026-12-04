// subtraction.cpp: test suite runner for subtraction arithmetic on fixed-sized, arbitrary precision double-base logarithmic number system
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/dbns/dbns.hpp>
#include <universal/verification/dbns_exact_reference.hpp>
//#include <universal/verification/test_suite.hpp>    // there is a generic VerifySubtraction there: we need a trait to break template match
// in the mean time: explicity bring in the dependencies to get the test running
#include <universal/verification/test_status.hpp>
#include <universal/verification/test_case.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

	//template<typename DbnsType,
	//	std::enable_if_t<is_dbns<DbnsType>, DbnsType> = 0
	//>
	template<typename DbnsType>
	int VerifySubtraction(bool reportTestCases) {
		// against the exact result in efloat (dbns_exact_reference.hpp, #2151): the reference was
		// double(a) op double(b), the implementation's own path
		return VerifyExactBinary<DbnsType>('-', reportTestCases);
	}

} }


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

	std::string test_suite  = "dbns subtraction validation";
	std::string test_tag    = "subtraction";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	using DBNS4_1_sat = dbns<4, 1,std::uint8_t>;
	using DBNS4_2_sat = dbns<4, 2,std::uint8_t>;
	using DBNS5_2_sat = dbns<5, 2,std::uint8_t>;
	using DBNS8_3_sat = dbns<8, 3,std::uint8_t>;
	using DBNS9_4_sat = dbns<9, 4,std::uint8_t>;
	using DBNS16_5_sat = dbns<16, 5,std::uint16_t>;

	// generate individual testcases to hand trace/debug
	TestCase< DBNS16_5_sat, double>(TestCaseOperator::SUB, INFINITY, INFINITY);
	TestCase< DBNS8_3_sat, float>(TestCaseOperator::SUB, 0.5f, -0.5f);

	// manual exhaustive test
	nrOfFailedTestCases += ReportTestResult(VerifySubtraction<DBNS8_3_sat>(reportTestCases), "dbns<8,2,uint8_t>", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	using DBNS4_1_sat = dbns<4, 1,std::uint8_t>;
	using DBNS4_2_sat = dbns<4, 2,std::uint8_t>;
	using DBNS5_2_sat = dbns<5, 2,std::uint8_t>;
	using DBNS8_3_sat = dbns<8, 3,std::uint8_t>;

	nrOfFailedTestCases += ReportTestResult(VerifySubtraction<DBNS4_1_sat>(reportTestCases), "dbns<4,1, uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySubtraction<DBNS4_2_sat>(reportTestCases), "dbns<4,2, uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySubtraction<DBNS5_2_sat>(reportTestCases), "dbns<5,2, uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySubtraction<DBNS8_3_sat>(reportTestCases), "dbns<8,3, uint8_t>", test_tag);

#endif

#if REGRESSION_LEVEL_2
	using DBNS9_4_sat = dbns<9, 4,std::uint8_t>;
	using DBNS10_4_sat = dbns<10, 4,std::uint8_t>;

	nrOfFailedTestCases += ReportTestResult(VerifySubtraction<DBNS9_4_sat>(reportTestCases), "dbns<9,4, uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySubtraction<DBNS10_4_sat>(reportTestCases), "dbns<10,4, uint8_t>", test_tag);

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
	std::cerr << "Caught unexpected universal arithmetic exception : " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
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
