// attributes.cpp: takum classification, nextafter, digits10 and the attribute helpers (#2335)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Each of these was wrong at some configuration the regression suite never instantiated:
//
//   fpclassify(takum<32,5> maxpos)      FP_INFINITE (it classified (long double)t)
//   fpclassify(takum<32,5> minpos)      FP_ZERO
//   nextafter(takum(1), NaR)            a number; takum_log, and NaN in std::nextafter, give NaR
//   numeric_limits<takum<64,3>>::digits10   18 (digits * log10 2), not floor((digits - 1) log10 2) = 17
//   takum_range(takum<16,3>{})          did not compile: it called maxneg() on a const&
//   maxpos_scale(takum<16,5>)           -4194305: the int64_t scale truncated to int
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>

#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/mathlib.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using namespace sw::universal;

int check(bool ok, bool report, const std::string& what) {
	if (!ok && report) std::cout << "FAIL " << what << '\n';
	return ok ? 0 : 1;
}

template<typename T>
int VerifyClassification(const std::string& tag, bool report) {
	int fails = 0;
	const T maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos), maxneg(SpecificValue::maxneg), minneg(SpecificValue::minneg), one(1.0);
	T zero; zero.setzero();
	T nar; nar.setnar();
	for (const T& v : { maxpos, minpos, maxneg, minneg, one }) {
		fails += check(fpclassify(v) == FP_NORMAL, report, tag + " fpclassify of a finite nonzero value is FP_NORMAL: " + to_binary(v));
		fails += check(isnormal(v), report, tag + " isnormal");
	}
	fails += check(fpclassify(zero) == FP_ZERO, report, tag + " fpclassify(0) == FP_ZERO");
	fails += check(fpclassify(nar) == FP_NAN, report, tag + " fpclassify(NaR) == FP_NAN");
	return fails;
}

template<typename T>
int VerifyNextafter(const std::string& tag, bool report) {
	int fails = 0;
	T nar; nar.setnar();
	const T one(1.0), two(2.0);
	fails += check(nextafter(one, nar).isnar(), report, tag + " nextafter(1, NaR) is NaR");
	fails += check(nextafter(-one, nar).isnar(), report, tag + " nextafter(-1, NaR) is NaR");
	fails += check(nextafter(nar, one).isnar(), report, tag + " nextafter(NaR, 1) is NaR");
	T up(one); ++up;
	fails += check(nextafter(one, two) == up, report, tag + " nextafter(1, 2) is the next encoding");
	fails += check(nextafter(one, one) == one, report, tag + " nextafter(1, 1) == 1");
	return fails;
}

// digits10 = floor((digits - 1) log10 2), as for the native types
template<typename T>
int VerifyDigits10(const std::string& tag, bool report) {
	using L = std::numeric_limits<T>;
	const int want = static_cast<int>(std::floor((L::digits - 1) * 0.30102999566398119521));
	const int want_max = static_cast<int>(std::ceil(L::digits * 0.30102999566398119521)) + 1;
	int fails = 0;
	fails += check(L::digits10 == want, report, tag + " digits10 == " + std::to_string(want) + ", got " + std::to_string(L::digits10));
	fails += check(L::max_digits10 == want_max, report, tag + " max_digits10 == " + std::to_string(want_max) + ", got " + std::to_string(L::max_digits10));
	return fails;
}

int VerifyAttributes(bool report) {
	int fails = 0;
	using T16 = takum<16, 3, std::uint16_t>;
	const std::string range = takum_range(T16{});
	fails += check(range.find("...") != std::string::npos, report, "takum_range builds the range string");
	using T165 = takum<16, 5, std::uint16_t>;
	const T165 maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos), maxneg(SpecificValue::maxneg);
	fails += check(maxpos_scale(T165{}) == maxpos.scale(), report, "maxpos_scale(takum<16,5>) == maxpos.scale() = " + std::to_string(maxpos.scale()));
	fails += check(minpos_scale(T165{}) == minpos.scale(), report, "minpos_scale(takum<16,5>) == minpos.scale()");
	fails += check(max_negative_scale(T165{}) == maxneg.scale(), report, "max_negative_scale(takum<16,5>) == maxneg.scale()");
	fails += check(maxpos.scale() > 0, report, "takum<16,5> maxpos has a positive scale");
	return fails;
}

} // anonymous namespace

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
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
	std::string test_suite = "takum classification, nextafter, digits10 and attributes (#2335)";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyAttributes(true), "takum", "attributes");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyClassification<takum<16, 3, std::uint16_t>>("takum<16,3>", reportTestCases), "takum<16,3>", "fpclassify");
	nrOfFailedTestCases += ReportTestResult(VerifyClassification<takum<32, 4, std::uint32_t>>("takum<32,4>", reportTestCases), "takum<32,4>", "fpclassify");
	nrOfFailedTestCases += ReportTestResult(VerifyClassification<takum<32, 5, std::uint32_t>>("takum<32,5>", reportTestCases), "takum<32,5>", "fpclassify");
	nrOfFailedTestCases += ReportTestResult(VerifyClassification<takum_log<32, 5, std::uint32_t>>("takum_log<32,5>", reportTestCases), "takum_log<32,5>", "fpclassify");
	nrOfFailedTestCases += ReportTestResult(VerifyNextafter<takum<16, 3, std::uint16_t>>("takum<16,3>", reportTestCases), "takum<16,3>", "nextafter");
	nrOfFailedTestCases += ReportTestResult(VerifyNextafter<takum_log<16, 3, std::uint16_t>>("takum_log<16,3>", reportTestCases), "takum_log<16,3>", "nextafter");
	nrOfFailedTestCases += ReportTestResult(VerifyDigits10<takum<14, 3, std::uint16_t>>("takum<14,3>", reportTestCases), "takum<14,3>", "digits10");
	nrOfFailedTestCases += ReportTestResult(VerifyDigits10<takum<32, 3, std::uint32_t>>("takum<32,3>", reportTestCases), "takum<32,3>", "digits10");
	nrOfFailedTestCases += ReportTestResult(VerifyDigits10<takum<64, 3, std::uint64_t>>("takum<64,3>", reportTestCases), "takum<64,3>", "digits10");
	nrOfFailedTestCases += ReportTestResult(VerifyDigits10<takum_log<64, 3, std::uint64_t>>("takum_log<64,3>", reportTestCases), "takum_log<64,3>", "digits10");
	nrOfFailedTestCases += ReportTestResult(VerifyAttributes(reportTestCases), "takum", "attributes");
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << std::endl;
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
