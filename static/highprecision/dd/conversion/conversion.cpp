// conversion.cpp: test suite runner for conversion operators for double-double (dd) floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/dd/dd.hpp>
#include <universal/number/qd/qd.hpp>
#include <universal/number/dd_cascade/dd_cascade.hpp>
#include <universal/number/td_cascade/td_cascade.hpp>
#include <universal/number/qd_cascade/qd_cascade.hpp>
#include <cstdint>
#include <random>
#include <string>
#include <universal/verification/test_suite.hpp>
#include <limits>

// Every 64-bit integer is exactly a sum of two doubles, and the multi-double types hold it:
// dd(2^53 + 1) was 2^53, and the round trip through dd lost the low bits of 223515 of 400000
// random integers (#2205, the manual branch printed these cases without checking them)
template<typename Real>
int VerifyInteger64RoundTrip(bool reportTestCases, const std::string& tag) {
	int nrOfFailedTests = 0;
	auto check_unsigned = [&](std::uint64_t v) {
		const Real a(v);
		if (static_cast<std::uint64_t>(a) != v) {
			++nrOfFailedTests;
			if (reportTestCases) std::cerr << "FAIL: " << tag << "(" << v << ") converts back to " << static_cast<std::uint64_t>(a) << '\n';
		}
	};
	auto check_signed = [&](std::int64_t v) {
		const Real a(v);
		if (static_cast<std::int64_t>(a) != v) {
			++nrOfFailedTests;
			if (reportTestCases) std::cerr << "FAIL: " << tag << "(" << v << ") converts back to " << static_cast<std::int64_t>(a) << '\n';
		}
	};
	// the extremes, and the first integers a double does not hold
	check_unsigned(0); check_unsigned(1); check_unsigned(0xFFFF'FFFF'FFFF'FFFFull); check_unsigned(0x8000'0000'0000'0000ull);
	check_unsigned((1ull << 53) + 1); check_unsigned(0xFFFF'FFFF'FFFF'FC01ull);
	check_signed(0); check_signed(-1); check_signed(std::numeric_limits<std::int64_t>::max()); check_signed(std::numeric_limits<std::int64_t>::min());
	check_signed((1ll << 53) + 1); check_signed(-((1ll << 53) + 1));
	// the value itself, not only the round trip: 2^64 - 1 and -(2^63 - 1)
	if (!(Real(0xFFFF'FFFF'FFFF'FFFFull) == Real(std::ldexp(1.0, 64)) - Real(1.0))) {
		++nrOfFailedTests;
		if (reportTestCases) std::cerr << "FAIL: " << tag << "(2^64 - 1) is not 2^64 - 1\n";
	}
	if (!(Real(std::numeric_limits<std::int64_t>::max()) == Real(std::ldexp(1.0, 63)) - Real(1.0))) {
		++nrOfFailedTests;
		if (reportTestCases) std::cerr << "FAIL: " << tag << "(2^63 - 1) is not 2^63 - 1\n";
	}
	std::mt19937_64 rng(2205);
	for (int i = 0; i < 2000; ++i) {
		const std::uint64_t v = rng();
		check_unsigned(v);
		check_unsigned(v >> (v & 63));
		check_signed(static_cast<std::int64_t>(v));
		check_signed(static_cast<std::int64_t>(v) >> (v & 63));
	}
	return nrOfFailedTests;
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

	std::string test_suite         = "double-double conversion validation";
	std::string test_tag           = "double-double conversion";
	bool reportTestCases           = false;
	int nrOfFailedTestCases        = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	auto defaultPrecision = std::cout.precision();

	uint64_t u64;
	int64_t i64;

	// check if we get all the bits of a 64-bit int
	u64 = 0xFFFF'FFFF'FFFF'FFFFull;
	i64 = 0x7FFF'FFFF'FFFF'FFFFll;

	{
		std::cout << to_binary(u64, false, 64) << " : " << u64 << '\n';
		uint64_t v{ u64 };
		double hi = static_cast<double>(v);
		uint64_t h = (hi >= static_cast<double>(std::numeric_limits<uint64_t>::max()))
			? std::numeric_limits<uint64_t>::max()
			: static_cast<uint64_t>(hi);
		std::cout << std::fixed << hi << '\n';
		std::cout << to_binary(h) << '\n';
		double lo = static_cast<double>(v - h);  // difference is always positive
		uint64_t l = static_cast<uint64_t>(lo);
		std::cout << std::fixed << lo << '\n';
		std::cout << to_binary(l) << '\n';

		dd a(u64);
		ReportValue(a, "0xFFFF'FFFF'FFFF'FFFF", 35, 32);
		std::cout << color_print(a) << '\n';
		std::cout << to_pair(a) << '\n';
		uint64_t i = uint64_t(a);
		ReportValue(i, "0xFFFF'FFFF'FFFF'FFFF", 35, 32);
	}

	{
		dd a(i64);
		ReportValue(a, "0x7FFF'FFFF'FFFF'FFFF", 35, 32);
	}

	std::cout << std::setprecision(defaultPrecision);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else  // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyInteger64RoundTrip<dd>(reportTestCases, "dd"), "dd", "64-bit integers");
	nrOfFailedTestCases += ReportTestResult(VerifyInteger64RoundTrip<qd>(reportTestCases, "qd"), "qd", "64-bit integers");
	nrOfFailedTestCases += ReportTestResult(VerifyInteger64RoundTrip<dd_cascade>(reportTestCases, "dd_cascade"), "dd_cascade", "64-bit integers");
	nrOfFailedTestCases += ReportTestResult(VerifyInteger64RoundTrip<td_cascade>(reportTestCases, "td_cascade"), "td_cascade", "64-bit integers");
	nrOfFailedTestCases += ReportTestResult(VerifyInteger64RoundTrip<qd_cascade>(reportTestCases, "qd_cascade"), "qd_cascade", "64-bit integers");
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
