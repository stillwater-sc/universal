// divide_by_zero_throw.cpp: rational x / 0 with RATIONAL_THROW_ARITHMETIC_EXCEPTION (#2152)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#define RATIONAL_THROW_ARITHMETIC_EXCEPTION 1
#include <universal/number/rational/rational.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// x / 0 throws rational_divide_by_zero in the throwing build, through the exact path, in every base;
	// no test built with the switch on
	template<typename R>
	int VerifyThrows(bool reportTestCases) {
		int fails = 0;
		bool thrown = false;
		try {
			R a(3), z(0);
			a /= z;
		}
		catch (const rational_divide_by_zero&) {
			thrown = true;
		}
		if (!thrown) { ++fails; if (reportTestCases) std::cerr << "FAIL " << type_tag(R()) << " x / 0 did not throw\n"; }
		// and a nonzero divisor does not
		try {
			R a(3), b(2);
			a /= b;
		}
		catch (...) {
			++fails;
		}
		return fails;
	}

} }  // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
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

	std::string test_suite  = "rational division by zero with exceptions";
	std::string test_tag    = "divide by zero throws";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyThrows<rational<8, base2, std::uint8_t>>(true), "rational<8,base2>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyThrows<rational<8, base2, std::uint8_t>>(reportTestCases), "rational<8,base2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyThrows<rational<32, base2, std::uint16_t>>(reportTestCases), "rational<32,base2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyThrows<rational<3, base10, std::uint8_t>>(reportTestCases), "rational<3,base10>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyThrows<rational<3, base16, std::uint8_t>>(reportTestCases), "rational<3,base16>", test_tag);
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
catch (const std::runtime_error& err) {
	std::cerr << "Caught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
