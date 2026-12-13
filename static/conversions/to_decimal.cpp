// to_decimal.cpp : test suite for conversions to decimal
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <iostream>
#include <string>
// configure the integer arithmetic class
#define INTEGER_THROW_ARITHMETIC_EXCEPTION 1
// configure the posit arithmetic
#include <universal/number/posit/posit.hpp>
// configure the integer arithmetic class
#include <universal/number/integer/integer.hpp>
#include <universal/number/edecimal/edecimal.hpp>
#include <universal/verification/test_suite.hpp>
#include <random>
#include <sstream>
#include <limits>
#include <vector>

namespace sw { namespace universal {

	template<typename T>
	std::string decimal(const T& v) {
		std::ostringstream ss;
		ss << v;
		return ss.str();
	}

	// the exact product of two decimal strings (an optional leading '-'), by schoolbook multiplication
	std::string multiply_decimal(const std::string& lhs, const std::string& rhs) {
		bool negative = false;
		std::string a = lhs, b = rhs;
		if (!a.empty() && a[0] == '-') { negative = !negative; a.erase(0, 1); }
		if (!b.empty() && b[0] == '-') { negative = !negative; b.erase(0, 1); }
		std::vector<int> digits(a.size() + b.size(), 0);
		for (size_t i = a.size(); i-- > 0;) {
			for (size_t j = b.size(); j-- > 0;) {
				digits[i + j + 1] += (a[i] - '0') * (b[j] - '0');
			}
		}
		for (size_t k = digits.size(); k-- > 1;) {
			digits[k - 1] += digits[k] / 10;
			digits[k] %= 10;
		}
		std::string product;
		for (int d : digits) if (!(product.empty() && d == 0)) product += static_cast<char>('0' + d);
		if (product.empty()) return "0";
		return negative ? "-" + product : product;
	}

	// integer<> prints its value in decimal: integer<64> as std::to_string of the same int64, and the
	// 128-bit product of two int64 as the exact product of their decimal strings
	int VerifyIntegerToDecimal(bool reportTestCases, int nrOfRandoms) {
		std::mt19937_64 rng(2206);
		int nrOfFailedTestCases = 0;
		auto check = [&](const std::string& got, const std::string& expected) {
			if (got == expected) return;
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: " << got << " expected " << expected << '\n';
		};
		for (int i = 0; i < nrOfRandoms; ++i) {
			long long a = static_cast<long long>(rng() >> (rng() % 64));
			long long b = static_cast<long long>(rng() >> (rng() % 64));
			if (rng() & 1) a = -a;
			integer<64> ia(a);
			check(decimal(ia), std::to_string(a));
			check(to_string(ia), std::to_string(a));
			integer<128> pa(a), pb(b);
			check(decimal(pa * pb), multiply_decimal(std::to_string(a), std::to_string(b)));
		}
		check(decimal(integer<64>(std::numeric_limits<long long>::min())), "-9223372036854775808");
		check(decimal(integer<64>(0)), "0");
		integer<256> big(1);
		for (int i = 0; i < 200; ++i) big *= 2;
		check(decimal(big), "1606938044258990275541962092341162602522202993782792835301376");   // 2^200
		check(decimal(-big), "-1606938044258990275541962092341162602522202993782792835301376");
		return nrOfFailedTestCases;
	}

}}  // namespace sw::universal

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
	using namespace std;
	using namespace sw::universal;

	std::string test_suite  = "convertion to decimal integer";
	std::string test_tag    = "decimal conversion";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING


	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerToDecimal(reportTestCases, 1000), test_tag, "integer to decimal");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerToDecimal(reportTestCases, 100000), test_tag, "integer to decimal");
#endif

#if REGRESSION_LEVEL_3

#endif

#if REGRESSION_LEVEL_4

#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << '\n';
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
