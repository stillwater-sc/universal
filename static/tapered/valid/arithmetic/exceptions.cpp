// exceptions.cpp: valid division by exact zero throws when VALID_THROW_ARITHMETIC_EXCEPTION is set
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// By default a division by exact zero is NaR. With the switch set it throws valid_divide_by_zero,
// a valid_arithmetic_exception and a std::runtime_error. A divisor that only reaches zero, or holds
// it inside, is not a division by zero: its quotient is unbounded, and nothing is thrown.
#define VALID_THROW_ARITHMETIC_EXCEPTION 1
#include <universal/utility/directives.hpp>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <universal/number/valid/valid.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

int expect(bool ok, const char* what, bool report) {
	if (ok) return 0;
	if (report) std::cerr << "FAIL: " << what << '\n';
	return 1;
}

template<typename Valid>
int VerifyDivideByZero(bool report) {
	using Posit = typename Valid::posit_type;
	int f = 0;
	auto throws = [](const Valid& a, const Valid& b) {
		try { (void)(a / b); }
		catch (const sw::universal::valid_divide_by_zero&) { return 1; }
		catch (...) { return 2; }
		return 0;
	};
	f += expect(throws(Valid(1), Valid(0)) == 1, "1 / 0 throws valid_divide_by_zero", report);
	f += expect(throws(Valid(Posit(1), Posit(2)), Valid(0)) == 1, "[1, 2] / 0 throws", report);
	f += expect(throws(Valid(1), Valid(Posit(0), Posit(1))) == 0, "1 / [0, 1] does not throw", report);
	f += expect(throws(Valid(1), Valid(Posit(-1), Posit(1))) == 0, "1 / [-1, 1] does not throw", report);
	f += expect(throws(Valid(1), Valid(2)) == 0, "1 / 2 does not throw", report);
	try {
		Valid v(1);
		v /= Valid(0);
		f += expect(false, "/= by 0 throws", report);
	}
	catch (const sw::universal::valid_arithmetic_exception& e) {
		f += expect(std::string(e.what()).find("zero") != std::string::npos, "the message names zero", report);
	}
	try { (void)(Valid(3) / Valid(0)); f += expect(false, "a std::runtime_error is thrown", report); }
	catch (const std::runtime_error&) {}
	return f;
}

}  // anonymous namespace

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
	std::string test_suite  = "valid arithmetic exceptions";
	std::string test_tag    = "exceptions";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyDivideByZero<valid<8, 1>>(true), "valid<8,1>", "divide by zero");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyDivideByZero<valid<8, 1>>(reportTestCases), "valid<8,1>", "divide by zero");
	nrOfFailedTestCases += ReportTestResult(VerifyDivideByZero<valid<80, 2, std::uint32_t>>(reportTestCases), "valid<80,2>", "divide by zero");
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime error: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
