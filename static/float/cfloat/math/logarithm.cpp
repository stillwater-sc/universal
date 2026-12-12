// logarithm.cpp: test suite runner for the logarithm functions (log2, log10, ln)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// use default library configuration
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/verification/cfloat_test_suite_mathlib.hpp>

// generate specific test case that you can trace with the trace conditions in cfloat.hpp
// for most bugs they are traceable with _trace_conversion and _trace_add
template<size_t nbits, size_t es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating, typename Ty>
void GenerateTestCase(Ty a) {
	Ty ref;
	sw::universal::cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> pa, pref, plog;
	pa = a;
	ref = std::log(a);
	pref = ref;
	plog = sw::universal::log(pa);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> log(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(pa) << " -> log( " << pa << ") = " << sw::universal::to_binary(plog) << " (reference: " << sw::universal::to_binary(pref) << ")   " ;
	std::cout << (pref == plog ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
#define GENERATE_LOG_TABLES 0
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

	std::string test_suite  = "cfloat<> mathlib logarithm validation";
	std::string test_tag    = "logarithm";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	// generate individual testcases to hand trace/debug
	GenerateTestCase<16, 1, uint8_t, true, true, false, float>(4.0f);

#if GENERATE_LOG_TABLES
	GenerateLogarithmTable<3, 0>();
	GenerateLogarithmTable<4, 0>();
	GenerateLogarithmTable<4, 1>();
	GenerateLogarithmTable<5, 0>();
	GenerateLogarithmTable<5, 1>();
	GenerateLogarithmTable<5, 2>();
	GenerateLogarithmTable<6, 0>();
	GenerateLogarithmTable<6, 1>();
	GenerateLogarithmTable<6, 2>();
	GenerateLogarithmTable<6, 3>();
	GenerateLogarithmTable<7, 0>();
#endif

	// manual exhaustive test
	nrOfFailedTestCases += ReportTestResult(VerifyLog< cfloat<8, 4, uint8_t> >(reportTestCases), "cfloat<8,4>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2< cfloat<8, 4, uint8_t> >(reportTestCases), "cfloat<8,4>", "log2");
	nrOfFailedTestCases += ReportTestResult(VerifyLog10< cfloat <8, 4, uint8_t > >(reportTestCases), "cfloat<8,4>", "log10");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

	// exhaustive over all encodings, against the correctly rounded log in double
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyLog  < cfloat< 8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2 < cfloat< 8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "log2");
	nrOfFailedTestCases += ReportTestResult(VerifyLog10< cfloat< 8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "log10");
	nrOfFailedTestCases += ReportTestResult(VerifyLog  < cfloat< 8, 4, uint8_t> >(reportTestCases), "cfloat<8,4>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2 < cfloat< 8, 4, uint8_t> >(reportTestCases), "cfloat<8,4>", "log2");
	nrOfFailedTestCases += ReportTestResult(VerifyLog10< cfloat< 8, 4, uint8_t> >(reportTestCases), "cfloat<8,4>", "log10");
	nrOfFailedTestCases += ReportTestResult(VerifyLog  < cfloat<10, 1, uint8_t, true, true, false> >(reportTestCases), "cfloat<10,1>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2 < cfloat<10, 1, uint8_t, true, true, false> >(reportTestCases), "cfloat<10,1>", "log2");
	nrOfFailedTestCases += ReportTestResult(VerifyLog10< cfloat<10, 1, uint8_t, true, true, false> >(reportTestCases), "cfloat<10,1>", "log10");
	nrOfFailedTestCases += ReportTestResult(VerifyLog  < cfloat<12, 4, uint8_t> >(reportTestCases), "cfloat<12,4>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2 < cfloat<12, 4, uint8_t> >(reportTestCases), "cfloat<12,4>", "log2");
	nrOfFailedTestCases += ReportTestResult(VerifyLog10< cfloat<12, 4, uint8_t> >(reportTestCases), "cfloat<12,4>", "log10");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyLog  < cfloat<16, 5, uint16_t, true, true, false> >(reportTestCases), "cfloat<16,5,sub,max>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2 < cfloat<16, 5, uint16_t, true, true, false> >(reportTestCases), "cfloat<16,5,sub,max>", "log2");
	nrOfFailedTestCases += ReportTestResult(VerifyLog10< cfloat<16, 5, uint16_t, true, true, false> >(reportTestCases), "cfloat<16,5,sub,max>", "log10");
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyLog  < cfloat<16, 1, uint8_t, true, true, false> >(reportTestCases), "cfloat<16,1>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog  < cfloat<16, 8, uint16_t> >(reportTestCases), "cfloat<16,8>", "log");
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
