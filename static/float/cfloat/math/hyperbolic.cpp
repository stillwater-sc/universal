// hyperbolic.cpp: test suite runner for hyperbolic functions (sinh/cosh/tanh/atanh/acosh/asinh)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// use default library configuration
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/verification/cfloat_test_suite_mathlib.hpp>

// generate specific test case that you can trace with the trace conditions in cfloat.h
// for most bugs they are traceable with _trace_conversion and _trace_add
template<size_t nbits, size_t es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating, typename Ty>
void GenerateTestCaseSinh(Ty v) {
	Ty ref;
	sw::universal::cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> a, aref, asinh;
	a = v;
	ref = std::sinh(v);
	aref = ref;
	asinh = sw::universal::sinh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> sinh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> sinh( " << a << ") = " << sw::universal::to_binary(asinh) << " (reference: " << sw::universal::to_binary(aref) << ")   " ;
	std::cout << (aref == asinh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating, typename Ty>
void GenerateTestCaseCosh(Ty v) {
	Ty ref;
	sw::universal::cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> a, aref, acosh;
	a = v;
	ref = std::cosh(v);
	aref = ref;
	acosh = sw::universal::cosh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> cosh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> cosh( " << a << ") = " << sw::universal::to_binary(acosh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";
	std::cout << (aref == acosh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating, typename Ty>
void GenerateTestCaseTanh(Ty v) {
	Ty ref;
	sw::universal::cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> a, aref, atanh;
	a = v;
	ref = std::tanh(v);
	aref = ref;
	atanh = sw::universal::tanh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> tanh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> tanh( " << a << ") = " << sw::universal::to_binary(atanh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";	std::cout << (aref == atanh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating, typename Ty>
void GenerateTestCaseAsinh(Ty v) {
	Ty ref;
	sw::universal::cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> a, aref, aasinh;
	a = v;
	ref = std::asinh(v);
	aref = ref;
	aasinh = sw::universal::asinh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> asinh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> asinh( " << a << ") = " << sw::universal::to_binary(aasinh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";	std::cout << (aref == aasinh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << (aref == aasinh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating, typename Ty>
void GenerateTestCaseAcosh(Ty v) {
	Ty ref;
	sw::universal::cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> a, aref, aacosh;
	a = v;
	ref = std::acosh(v);
	aref = ref;
	aacosh = sw::universal::acosh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> acosh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> acosh( " << a << ") = " << sw::universal::to_binary(aacosh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";	std::cout << (aref == aacosh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << (aref == aacosh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

template<size_t nbits, size_t es, typename bt, bool hasSubnormals, bool hasMaxExpValues, bool isSaturating, typename Ty>
void GenerateTestCaseAtanh(Ty v) {
	Ty ref;
	sw::universal::cfloat<nbits, es, bt, hasSubnormals, hasMaxExpValues, isSaturating> a, aref, aatanh;
	a = v;
	ref = std::atanh(v);
	aref = ref;
	aatanh = sw::universal::atanh(a);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> atanh(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(a) << " -> atanh( " << a << ") = " << sw::universal::to_binary(aatanh) << " (reference: " << sw::universal::to_binary(aref) << ")   ";	std::cout << (aref == aatanh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << (aref == aatanh ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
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

	std::string test_suite  = "cfloat<> mathlib hyperbolic function validation";
	std::string test_tag    = "hyperbolic";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	constexpr double pi = 3.14159265358979323846;
	// generate individual testcases to hand trace/debug
	GenerateTestCaseSinh<16, 1, uint16_t, true, true, false, double>(pi / 4.0);
	GenerateTestCaseCosh<16, 1, uint16_t, true, true, false, double>(pi / 4.0);
	GenerateTestCaseTanh<16, 1, uint16_t, true, true, false, double>(pi / 4.0);
	GenerateTestCaseAsinh<16, 1, uint16_t, true, true, false, double>(pi / 2.0);
	GenerateTestCaseAcosh<16, 1, uint16_t, true, true, false, double>(pi / 2.0);
	GenerateTestCaseAtanh<16, 1, uint16_t, true, true, false, double>(pi / 4.0);

	std::cout << '\n';

	// manual exhaustive test
	nrOfFailedTestCases += ReportTestResult(VerifySinh< cfloat<8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "sinh");
	nrOfFailedTestCases += ReportTestResult(VerifyCosh< cfloat<8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "cosh");
	nrOfFailedTestCases += ReportTestResult(VerifyTanh< cfloat<8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "tanh");
	nrOfFailedTestCases += ReportTestResult(VerifyAtanh< cfloat<8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "atanh");
	nrOfFailedTestCases += ReportTestResult(VerifyAcosh< cfloat<8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "acosh");
	nrOfFailedTestCases += ReportTestResult(VerifyAsinh< cfloat<8, 2, uint8_t> >(reportTestCases), "cfloat<8,2>", "asinh");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else
	// exhaustive over all encodings, against the correctly rounded function in double
#if REGRESSION_LEVEL_1
	{
		using C8_2  = cfloat< 8, 2, uint8_t>;
		using C10_3 = cfloat<10, 3, uint8_t, true, true, false>;
		using C12_4 = cfloat<12, 4, uint8_t>;
		nrOfFailedTestCases += ReportTestResult(VerifySinh< C8_2 >(reportTestCases), "cfloat<8,2>", "sinh");
		nrOfFailedTestCases += ReportTestResult(VerifyCosh< C8_2 >(reportTestCases), "cfloat<8,2>", "cosh");
		nrOfFailedTestCases += ReportTestResult(VerifyTanh< C8_2 >(reportTestCases), "cfloat<8,2>", "tanh");
		nrOfFailedTestCases += ReportTestResult(VerifyAsinh< C8_2 >(reportTestCases), "cfloat<8,2>", "asinh");
		nrOfFailedTestCases += ReportTestResult(VerifyAcosh< C8_2 >(reportTestCases), "cfloat<8,2>", "acosh");
		nrOfFailedTestCases += ReportTestResult(VerifyAtanh< C8_2 >(reportTestCases), "cfloat<8,2>", "atanh");
		nrOfFailedTestCases += ReportTestResult(VerifySinh< C10_3 >(reportTestCases), "cfloat<10,3,sub,max>", "sinh");
		nrOfFailedTestCases += ReportTestResult(VerifyCosh< C10_3 >(reportTestCases), "cfloat<10,3,sub,max>", "cosh");
		nrOfFailedTestCases += ReportTestResult(VerifyTanh< C10_3 >(reportTestCases), "cfloat<10,3,sub,max>", "tanh");
		nrOfFailedTestCases += ReportTestResult(VerifyAsinh< C10_3 >(reportTestCases), "cfloat<10,3,sub,max>", "asinh");
		nrOfFailedTestCases += ReportTestResult(VerifyAcosh< C10_3 >(reportTestCases), "cfloat<10,3,sub,max>", "acosh");
		nrOfFailedTestCases += ReportTestResult(VerifyAtanh< C10_3 >(reportTestCases), "cfloat<10,3,sub,max>", "atanh");
		nrOfFailedTestCases += ReportTestResult(VerifySinh< C12_4 >(reportTestCases), "cfloat<12,4>", "sinh");
		nrOfFailedTestCases += ReportTestResult(VerifyCosh< C12_4 >(reportTestCases), "cfloat<12,4>", "cosh");
		nrOfFailedTestCases += ReportTestResult(VerifyTanh< C12_4 >(reportTestCases), "cfloat<12,4>", "tanh");
		nrOfFailedTestCases += ReportTestResult(VerifyAsinh< C12_4 >(reportTestCases), "cfloat<12,4>", "asinh");
		nrOfFailedTestCases += ReportTestResult(VerifyAcosh< C12_4 >(reportTestCases), "cfloat<12,4>", "acosh");
		nrOfFailedTestCases += ReportTestResult(VerifyAtanh< C12_4 >(reportTestCases), "cfloat<12,4>", "atanh");
	}
#endif

#if REGRESSION_LEVEL_2
	{
		using C16_5 = cfloat<16, 5, uint16_t, true, true, false>;
		nrOfFailedTestCases += ReportTestResult(VerifySinh< C16_5 >(reportTestCases), "cfloat<16,5,sub,max>", "sinh");
		nrOfFailedTestCases += ReportTestResult(VerifyCosh< C16_5 >(reportTestCases), "cfloat<16,5,sub,max>", "cosh");
		nrOfFailedTestCases += ReportTestResult(VerifyTanh< C16_5 >(reportTestCases), "cfloat<16,5,sub,max>", "tanh");
		nrOfFailedTestCases += ReportTestResult(VerifyAsinh< C16_5 >(reportTestCases), "cfloat<16,5,sub,max>", "asinh");
		nrOfFailedTestCases += ReportTestResult(VerifyAcosh< C16_5 >(reportTestCases), "cfloat<16,5,sub,max>", "acosh");
		nrOfFailedTestCases += ReportTestResult(VerifyAtanh< C16_5 >(reportTestCases), "cfloat<16,5,sub,max>", "atanh");
	}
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
