// fractional.cpp: test suite runner for the fixpnt remainder functions fmod, remainder and operator%
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>

#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

// Both operands of a fixpnt remainder share one scale, so the remainder of the values is the
// remainder of the encodings read as integers. std::fmod and std::remainder of small integers
// held in a double are exact, which makes them an independent reference for every pair of
// encodings: fmod truncates the quotient, remainder rounds it to nearest, ties to even (#2258:
// both went through double, and lost the operands past 53 bits).
template<typename Fixpnt>
int VerifyRemainderFunctions(bool reportTestCases) {
	constexpr unsigned nbits = Fixpnt::nbits;
	static_assert(nbits <= 12, "an exhaustive enumeration");
	constexpr long long NR = 1ll << nbits;
	auto raw = [](long long i) { return (i >= NR / 2) ? i - NR : i; };   // the encoding as a signed integer
	auto make = [](long long r) { Fixpnt f; f.setbits(static_cast<std::uint64_t>(r) & (NR - 1)); return f; };
	int nrOfFailedTests = 0;
	for (long long i = 0; i < NR; ++i) {
		const Fixpnt x = make(i);
		const long long X = raw(i);
		for (long long j = 0; j < NR; ++j) {
			const long long Y = raw(j);
			if (Y == 0) continue;
			const Fixpnt y = make(j);
			const long long F = static_cast<long long>(std::fmod(static_cast<double>(X), static_cast<double>(Y)));
			const long long R = static_cast<long long>(std::remainder(static_cast<double>(X), static_cast<double>(Y)));
			const Fixpnt f = fmod(x, y), m = x % y, r = remainder(x, y);
			if (f != make(F) || m != make(F) || r != make(R)) {
				++nrOfFailedTests;
				if (reportTestCases && nrOfFailedTests < 10) {
					std::cerr << "FAIL: " << to_binary(x) << " rem " << to_binary(y) << ": fmod " << to_binary(f) << " % " << to_binary(m)
					          << " remainder " << to_binary(r) << ", expected fmod " << to_binary(make(F)) << " remainder " << to_binary(make(R)) << '\n';
				}
			}
		}
	}
	return nrOfFailedTests;
}

// operands past double's 53 bits
int VerifyWideRemainders(bool reportTestCases) {
	int nrOfFailedTests = 0;
	auto check = [&](bool ok, const std::string& label) {
		if (!ok) {
			++nrOfFailedTests;
			if (reportTestCases) std::cerr << "FAIL: " << label << '\n';
		}
	};
	using F = fixpnt<96, 32, Modulo, std::uint32_t>;
	F x(1);
	x <<= 60;
	x += F(1);                                             // 2^60 + 1 = 2 (mod 3)
	check(fmod(x, F(3)) == F(2), "fmod(2^60 + 1, 3) == 2");
	check((x % F(3)) == F(2), "(2^60 + 1) % 3 == 2");
	check(remainder(x, F(3)) == F(-1), "remainder(2^60 + 1, 3) == -1");
	check(fmod(-x, F(3)) == F(-2), "fmod(-(2^60 + 1), 3) == -2");
	check(remainder(-x, F(-3)) == F(1), "remainder(-(2^60 + 1), -3) == 1");
	// a tie: (2^60 + 2^-32) / 2^-31 = 2^91 + 1/2 rounds to the even 2^91, so the remainder is 2^-32
	F tiny;
	tiny.setbits(1);                                       // 2^-32
	F y(1);
	y <<= 60;
	y += tiny;
	F two_ulp;
	two_ulp.setbits(2);                                    // 2^-31
	check(remainder(y, two_ulp) == tiny, "remainder(2^60 + 2^-32, 2^-31) == 2^-32");
	check(fmod(y, two_ulp) == tiny, "fmod(2^60 + 2^-32, 2^-31) == 2^-32");
	// three ulps: 2^60 + 3 2^-32 over 2^-31 is 2^91 + 3/2, a tie to the even 2^91 + 2, remainder -2^-32
	F z(1);
	z <<= 60;
	F three;
	three.setbits(3);
	z += three;
	check(remainder(z, two_ulp) == -tiny, "remainder(2^60 + 3 2^-32, 2^-31) == -2^-32");
	// maxneg over -1 does not overflow the remainder
	using S = fixpnt<64, 0, Saturate, std::uint32_t>;
	check(remainder(S(SpecificValue::maxneg), S(-1)) == S(0), "remainder(fixpnt<64,0> maxneg, -1) == 0");
	check(fmod(S(SpecificValue::maxneg), S(3)) == S(-2), "fmod(-2^63, 3) == -2");
	return nrOfFailedTests;
}

}} // namespace sw::universal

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

	std::string test_suite  = "fixed-point mathlib fmod, remainder and operator%";
	std::string test_tag    = "fractional";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	using F = fixpnt<8, 4, Modulo, std::uint8_t>;
	std::cout << "remainder(5.5, 2) = " << remainder(F(5.5), F(2)) << '\n';
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyRemainderFunctions< fixpnt<6, 2, Modulo, std::uint8_t> >(reportTestCases), "fixpnt<6,2,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyRemainderFunctions< fixpnt<6, 6, Saturate, std::uint8_t> >(reportTestCases), "fixpnt<6,6,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyWideRemainders(reportTestCases), "fixpnt<96,32> and fixpnt<64,0>", test_tag);
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyRemainderFunctions< fixpnt<8, 4, Modulo, std::uint8_t> >(reportTestCases), "fixpnt<8,4,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyRemainderFunctions< fixpnt<8, 0, Saturate, std::uint8_t> >(reportTestCases), "fixpnt<8,0,Saturate>", test_tag);
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyRemainderFunctions< fixpnt<10, 5, Modulo, std::uint16_t> >(reportTestCases), "fixpnt<10,5,Modulo>", test_tag);
#endif

#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyRemainderFunctions< fixpnt<12, 6, Saturate, std::uint16_t> >(reportTestCases), "fixpnt<12,6,Saturate>", test_tag);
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
catch (const sw::universal::fixpnt_internal_exception& err) {
	std::cerr << "Uncaught fixpnt internal exception: " << err.what() << std::endl;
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
