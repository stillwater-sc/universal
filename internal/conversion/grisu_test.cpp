// grisu_test.cpp: test suite for Grisu3 decimal conversion
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <cstdlib>
#include <charconv>
#include <random>

// Configure the value<> template environment
#define VALUE_THROW_ARITHMETIC_EXCEPTION 0

// Include Grisu3 implementation
#include <universal/number/support/grisu.hpp>
#include <universal/internal/value/value.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

// Test Grisu3 with native IEEE-754 doubles
void test_grisu3_native_doubles() {
	using namespace sw::universal::grisu;

	std::cout << "Testing Grisu3 with native IEEE-754 doubles...\n";

	struct TestCase {
		double value;
		const char* description;
	};

	TestCase tests[] = {
		{ 1.0, "1.0" },
		{ 0.125, "0.125 (1/8)" },
		{ 3.14159, "3.14159 (approx pi)" },
		{ -3.14159, "-3.14159" },
		{ 1.0e20, "1.0e20 (large)" },
		{ 1.0e-20, "1.0e-20 (small)" },
		{ 123.456, "123.456" },
		{ 2.0, "2.0" },
		{ 0.1, "0.1" },
		{ 0.5, "0.5" },
		{ 1.0/3.0, "1/3" },
		{ 2.718281828459045, "e" }
	};

	for (const auto& test : tests) {
		// Use MathGeoLib's Grisu3 directly
		char buffer[32];
		int length = 0;
		int d_exp = 0;

		double v = test.value;
		bool negative = v < 0;
		if (negative) v = -v;

		bool success = grisu3_mathgeolib(v, buffer, &length, &d_exp);
		std::string result;
		if (success) {
			result = format_grisu3_output(negative, buffer, length, d_exp);
		} else {
			result = "FAILED";
		}

		std::cout << "  " << std::setw(25) << std::left << test.description
		          << " => " << result << "\n";
	}

	std::cout << "\n";
}

// Test value<> conversion (when implemented)
void test_value_to_grisu() {
	// TODO: Implement value<> to IEEE-754 conversion
	std::cout << "Testing value<> to Grisu3 conversion...\n";
	std::cout << "  (Not yet implemented - requires value<> to IEEE-754 conversion)\n";
	std::cout << "\n";
}

// Grisu3 on native doubles: every result it produces is the shortest digit string that reads back
// as the same double (std::to_chars, scientific, gives the shortest), and it declines only the
// rare cases it cannot decide, which the caller sends to the Dragon fallback
int VerifyGrisu3Shortest(bool reportTestCases, int nrOfRandoms, std::uint64_t seed) {
	using namespace sw::universal::grisu;
	std::mt19937_64 rng(seed);
	int nrOfFailedTestCases = 0, declined = 0, total = 0;
	for (int i = 0; i < nrOfRandoms; ++i) {
		double d = (i & 1) ? std::ldexp(double(rng() % 1000000), static_cast<int>(rng() % 80) - 40) : sw::universal::BitCast<double>(rng());
		if (!std::isfinite(d) || d == 0.0) continue;
		d = std::abs(d);
		++total;
		char buffer[32];
		int length = 0, d_exp = 0;
		if (!grisu3_mathgeolib(d, buffer, &length, &d_exp)) { ++declined; continue; }
		std::string s = format_grisu3_output(false, buffer, length, d_exp);
		// the shortest digits, from to_chars in scientific form: d.ddde+x
		char ref[64];
		auto r = std::to_chars(ref, ref + sizeof(ref), d, std::chars_format::scientific);
		std::string shortest(ref, r.ptr);
		int shortestLength = 0;
		for (char c : shortest.substr(0, shortest.find('e'))) if (c >= '0' && c <= '9') ++shortestLength;
		char* end = nullptr;
		double parsed = std::strtod(s.c_str(), &end);
		if (end == s.c_str() || *end != '\0' || parsed != d || length != shortestLength) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: " << std::setprecision(17) << d << " -> " << s << " shortest " << shortest << '\n';
		}
	}
	// Grisu3 declines about 0.5% of random doubles; a much higher rate means its error bound is off
	if (declined * 20 > total) {
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: Grisu3 declined " << declined << " of " << total << '\n';
	}
	return nrOfFailedTestCases;
}

// values with known shortest forms, and the special values Grisu3 must decline or format
int VerifyGrisu3Cases(bool reportTestCases) {
	using namespace sw::universal::grisu;
	struct Case { double value; const char* digits; int exponent; };  // value == digits * 10^exponent
	const Case cases[] = {
		{ 1.0, "1", 0 }, { 0.125, "125", -3 }, { 0.1, "1", -1 }, { 123.456, "123456", -3 },
		{ 1.0e20, "1", 20 }, { 1.0e-20, "1", -20 }, { 2.718281828459045, "2718281828459045", -15 },
		{ 5.0e-324, "5", -324 }, { 1.7976931348623157e308, "17976931348623157", 292 },
	};
	int nrOfFailedTestCases = 0;
	for (const auto& c : cases) {
		char buffer[32];
		int length = 0, d_exp = 0;
		bool ok = grisu3_mathgeolib(c.value, buffer, &length, &d_exp);
		std::string digits(buffer, ok ? static_cast<size_t>(length) : 0u);
		if (!ok || digits != c.digits || d_exp != c.exponent) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: " << std::setprecision(17) << c.value << " -> " << digits << "e" << d_exp << " expected " << c.digits << "e" << c.exponent << '\n';
		}
	}
	return nrOfFailedTestCases;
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
#define REGRESSION_LEVEL_2 0
#define REGRESSION_LEVEL_3 0
#define REGRESSION_LEVEL_4 0
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite = "Grisu3 Converter Test Suite";
	std::string test_tag = "grisu3";
	bool reportTestCases = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	test_grisu3_native_doubles();
	test_value_to_grisu();

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures in manual testing

#else  // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyGrisu3Cases(reportTestCases), test_tag, "known values");
	nrOfFailedTestCases += ReportTestResult(VerifyGrisu3Shortest(reportTestCases, 20000, 3), test_tag, "shortest round trip");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyGrisu3Shortest(reportTestCases, 1000000, 4), test_tag, "shortest round trip");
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
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
