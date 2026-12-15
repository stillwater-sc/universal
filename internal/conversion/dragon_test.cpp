// decimal.cpp: test suite for decimal conversion of value<> types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <string>
#include <sstream>
#include <random>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <limits>

// Configure the value<> template environment
// enable/disable value arithmetic exceptions
#define VALUE_THROW_ARITHMETIC_EXCEPTION 0

// Select Dragon4 algorithm for testing
#define DECIMAL_CONVERTER_USE_DRAGON

// minimum set of include files to reflect source code dependencies
#include <universal/number/support/decimal.hpp>
#include <universal/number/support/dragon.hpp>
#include <universal/number/support/decimal_converter.hpp>
#include <universal/internal/value/value.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw {
namespace universal {

// Test Dragon algorithm basic functionality
void test_dragon_basic() {
	using namespace sw::universal::dragon;

	std::cout << "Testing Dragon algorithm basic functions...\n";

	// Test power of 2 multiplication
	{
		support::decimal d;
		d.setdigit(1);
		multiply_by_power_of_2(d, 3);  // 1 * 2^3 = 8
		std::cout << "1 * 2^3 = " << d << " (expected 8)\n";
	}

	// Test power of 5 multiplication
	{
		support::decimal d;
		d.setdigit(2);
		multiply_by_power_of_5(d, 2);  // 2 * 5^2 = 50
		std::cout << "2 * 5^2 = " << d << " (expected 50)\n";
	}

	// Test decimal string formatting
	{
		dragon_context ctx(std::ios_base::scientific, 3);
		std::string    result = format_decimal_string(false, "1234", 2, ctx);
		std::cout << "format_decimal_string(1234, exp=2, scientific, prec=3) = " << result << "\n";
	}

	{
		dragon_context ctx(std::ios_base::fixed, 2);
		std::string    result = format_decimal_string(false, "1234", 2, ctx);
		std::cout << "format_decimal_string(1234, exp=2, fixed, prec=2) = " << result << "\n";
	}

	std::cout << "\n";
}

// Test value<> to decimal conversion
void test_value_conversion() {
	using namespace sw::universal::internal;

	std::cout << "Testing value<> to decimal conversion...\n";

	// Test simple value
	{
		value<52> v(1.0);
		std::cout << "value<52>(1.0):\n";
		std::cout << "  Default:    " << to_decimal_string(v) << "\n";
		std::cout << "  Scientific: " << to_decimal_string(v, std::ios_base::scientific, 10) << "\n";
		std::cout << "  Fixed:      " << to_decimal_string(v, std::ios_base::fixed, 4) << "\n";
	}

	// Test fractional value
	{
		value<52> v(0.125);  // 1/8
		std::cout << "\nvalue<52>(0.125):\n";
		std::cout << "  Default:    " << to_decimal_string(v) << "\n";
		std::cout << "  Scientific: " << to_decimal_string(v, std::ios_base::scientific, 10) << "\n";
		std::cout << "  Fixed:      " << to_decimal_string(v, std::ios_base::fixed, 6) << "\n";
	}

	// Test negative value
	{
		value<52> v(-3.14159);
		std::cout << "\nvalue<52>(-3.14159):\n";
		std::cout << "  Default:    " << to_decimal_string(v) << "\n";
		std::cout << "  Scientific: " << to_decimal_string(v, std::ios_base::scientific, 10) << "\n";
		std::cout << "  Fixed:      " << to_decimal_string(v, std::ios_base::fixed, 8) << "\n";
	}

	// Test large value
	{
		value<52> v(1.0e20);
		std::cout << "\nvalue<52>(1.0e20):\n";
		std::cout << "  Default:    " << to_decimal_string(v) << "\n";
		std::cout << "  Scientific: " << to_decimal_string(v, std::ios_base::scientific, 10) << "\n";
	}

	// Test small value
	{
		value<52> v(1.0e-20);
		std::cout << "\nvalue<52>(1.0e-20):\n";
		std::cout << "  Default:    " << to_decimal_string(v) << "\n";
		std::cout << "  Scientific: " << to_decimal_string(v, std::ios_base::scientific, 10) << "\n";
	}

	// Test special cases
	{
		value<52> zero(0.0);
		value<52> inf;
		inf.setinf();
		value<52> nan;
		nan.setnan();

		std::cout << "\nSpecial values:\n";
		std::cout << "  Zero: " << to_decimal_string(zero) << "\n";
		std::cout << "  +Inf: " << to_decimal_string(inf) << "\n";
		std::cout << "  NaN:  " << to_decimal_string(nan) << "\n";
	}

	std::cout << "\n";
}


// Test ioflags variations
void test_ioflags() {
	using namespace sw::universal::internal;

	std::cout << "Testing ioflags variations...\n";

	value<52> v(123.456);

	std::cout << "value<52>(123.456) with different flags:\n";
	std::cout << "  default:           " << to_decimal_string(v) << "\n";
	std::cout << "  showpos:           " << to_decimal_string(v, std::ios_base::showpos) << "\n";
	std::cout << "  scientific:        " << to_decimal_string(v, std::ios_base::scientific) << "\n";
	std::cout << "  fixed:             " << to_decimal_string(v, std::ios_base::fixed) << "\n";
	std::cout << "  scientific+showpos:" << to_decimal_string(v, std::ios_base::scientific | std::ios_base::showpos)
	          << "\n";
	std::cout << "  scientific, prec=12:" << to_decimal_string(v, std::ios_base::scientific, 12) << "\n";
	std::cout << "  fixed, prec=2:     " << to_decimal_string(v, std::ios_base::fixed, 2) << "\n";
	std::cout << "  fixed, prec=10:    " << to_decimal_string(v, std::ios_base::fixed, 10) << "\n";

	std::cout << "\n";
}

// Test stream insertion operators
void test_stream_insertion() {
	using namespace sw::universal::internal;

	std::cout << "Testing stream insertion operators...\n";

	value<52> v1(42.0);
	value<52> v2(-0.001);

	std::cout << "Default stream insertion:\n";
	std::cout << "  v1 = " << v1 << "\n";
	std::cout << "  v2 = " << v2 << "\n";

	std::cout << "\nWith manipulators:\n";
	std::cout << "  scientific: " << std::scientific << v1 << "\n";
	std::cout << "  fixed:      " << std::fixed << v2 << "\n";
	std::cout << "  precision:  " << std::setprecision(12) << std::scientific << v1 << "\n";
	std::cout << std::defaultfloat << std::setprecision(6);  // Reset

	std::cout << "\n";
}

template<unsigned fbits>
void print_value(double d) {
	using namespace sw::universal::internal;

	value<fbits> v{d};
	auto         oldprecision = std::cout.precision();
	std::streamsize newprecision = fbits / 3 + 2;
	std::cout << std::setprecision(newprecision);
	std::cout << to_binary(d) << " : " << d << '\n';
	std::cout << std::setw(66) << " " << "   : " << to_decimal_string(v, std::ios_base::dec, newprecision) << '\n';
	std::cout << std::setprecision(oldprecision);
}

// the Dragon building blocks, with the results their documentation gives
int VerifyDragonHelpers(bool reportTestCases) {
	using namespace sw::universal::dragon;
	int nrOfFailedTestCases = 0;
	auto check = [&](const std::string& got, const std::string& expected, const char* what) {
		if (got == expected) return;
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: " << what << " = " << got << " expected " << expected << '\n';
	};
	auto str = [](const support::decimal& d) { std::stringstream ss; ss << d; return ss.str(); };
	{
		support::decimal d;
		d.setdigit(1);
		multiply_by_power_of_2(d, 3);
		check(str(d), "8", "1 * 2^3");
		multiply_by_power_of_2(d, 60);
		check(str(d), "9223372036854775808", "8 * 2^60");
	}
	{
		support::decimal d;
		d.setdigit(2);
		multiply_by_power_of_5(d, 2);
		check(str(d), "50", "2 * 5^2");
		multiply_by_power_of_5(d, 20);
		check(str(d), "4768371582031250", "50 * 5^20");
	}
	check(format_decimal_string(false, "1234", 2, dragon_context(std::ios_base::scientific, 3)), "1.234e+02", "format(1234, 10^2, scientific, 3)");
	check(format_decimal_string(true,  "1234", -12, dragon_context(std::ios_base::scientific, 3)), "-1.234e-12", "format(-1234, 10^-12, scientific, 3)");
	check(format_decimal_string(false, "1234", 2, dragon_context(std::ios_base::fixed, 2)), "123.40", "format(1234, 10^2, fixed, 2)");
	check(format_decimal_string(false, "5", -3, dragon_context(std::ios_base::fixed, 4)), "0.0050", "format(5, 10^-3, fixed, 4)");
	check(format_decimal_string(false, "15", 0, dragon_context(std::ios_base::scientific | std::ios_base::showpos, 1)), "+1.5e+00", "format(15, 10^0, scientific | showpos, 1)");
	return nrOfFailedTestCases;
}

// Checks of to_decimal_string(value<52>) against strtod and std::ostream (#2230)

// the cases of #2230, each against std::ostream with the same flags and precision
int VerifyIssueCases(bool reportTestCases) {
	using namespace sw::universal::internal;
	int nrOfFailedTestCases = 0;
	struct Case { double d; std::ios_base::fmtflags flags; std::streamsize precision; };
	const Case cases[] = {
		{ 5.4097607429647384e+124, std::ios_base::scientific, 17 },  // gave 5e+124
		{ 104868337418240.0,       std::ios_base::scientific, 17 },  // gave 1.05000000000000000e+14
		{ 123.456,                 std::ios_base::fixed,       3 },  // gave 123.000
		{ 1.0,                     std::ios_base::scientific,  3 },  // gave 1e+00
		{ 1.0,                     std::ios_base::fmtflags(0), 6 },  // gave 1e+00
		{ 0.0,                     std::ios_base::fmtflags(0), 6 },  // gave 0.000000
		{ 0.0,                     std::ios_base::scientific,  3 },
		{ -0.0,                    std::ios_base::fixed,       2 },
		{ 2.5,                     std::ios_base::fixed,       0 },  // a tie: to even
		{ 0.125,                   std::ios_base::fixed,       2 },  // a tie: to even
		{ 9.9999,                  std::ios_base::scientific,  2 },  // a carry into the exponent
		{ 0.0001,                  std::ios_base::fmtflags(0), 6 },  // %g at exponent -4
		{ 0.00001,                 std::ios_base::fmtflags(0), 6 },  // %g at exponent -5
		{ 123456.0,                std::ios_base::fmtflags(0), 6 },
		{ 1234567.0,               std::ios_base::fmtflags(0), 6 },
		{ 0.5,                     std::ios_base::fmtflags(0), 0 },  // precision 0 is 1 in %g
		{ 1.5,                     std::ios_base::fixed | std::ios_base::showpoint, 0 },
		{ 100.0,                   std::ios_base::showpoint,   6 },
		{ 1.0e-300,                std::ios_base::scientific | std::ios_base::uppercase | std::ios_base::showpos, 4 },
		{ std::numeric_limits<double>::denorm_min(), std::ios_base::scientific, 17 },
		{ std::numeric_limits<double>::max(),        std::ios_base::fixed,       1 },
	};
	for (const auto& c : cases) {
		std::ostringstream ref;
		ref.flags(c.flags);
		ref.precision(c.precision);
		ref << c.d;
		std::string s = sw::universal::to_decimal_string(value<52>(c.d), c.flags, c.precision);
		if (s != ref.str()) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: " << std::setprecision(17) << c.d << " flags " << c.flags << " precision " << c.precision << " : " << s << " expected " << ref.str() << '\n';
		}
	}
	// inf and NaN against literals: showpos is printf's '+' flag, which signs a NaN too, as
	// glibc prints it; Apple's libc++ prints a NaN without the '+'
	struct Special { double d; std::ios_base::fmtflags flags; const char* expected; };
	const Special specials[] = {
		{ std::numeric_limits<double>::infinity(),  std::ios_base::fmtflags(0), "inf" },
		{ -std::numeric_limits<double>::infinity(), std::ios_base::uppercase,   "-INF" },
		{ std::numeric_limits<double>::infinity(),  std::ios_base::showpos,     "+inf" },
		{ std::numeric_limits<double>::quiet_NaN(), std::ios_base::fmtflags(0), "nan" },
		{ std::numeric_limits<double>::quiet_NaN(), std::ios_base::showpos,     "+nan" },
		{ std::numeric_limits<double>::quiet_NaN(), std::ios_base::showpos | std::ios_base::uppercase, "+NAN" },
	};
	for (const auto& c : specials) {
		std::string s = sw::universal::to_decimal_string(value<52>(c.d), c.flags, 6);
		if (s != c.expected) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: " << c.d << " flags " << c.flags << " : " << s << " expected " << c.expected << '\n';
		}
	}
	return nrOfFailedTestCases;
}

int VerifyRoundTrip(bool reportTestCases, int nrOfRandoms) {
	using namespace sw::universal::internal;
	std::mt19937_64 rng(2230);
	int nrOfFailedTestCases = 0;
	for (int i = 0; i < nrOfRandoms; ++i) {
		double d = sw::universal::BitCast<double>(rng());
		if (!std::isfinite(d)) continue;
		std::string s = sw::universal::to_decimal_string(value<52>(d), std::ios_base::scientific, 17);
		if (std::strtod(s.c_str(), nullptr) != d) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: " << std::setprecision(17) << d << " -> " << s << '\n';
		}
	}
	return nrOfFailedTestCases;
}

int VerifyAgainstOstream(bool reportTestCases, int nrOfRandoms) {
	using namespace sw::universal::internal;
	std::mt19937_64 rng(2206);
	int nrOfFailedTestCases = 0;
	for (int i = 0; i < nrOfRandoms; ++i) {
		double d = std::ldexp(double(rng() % 1000000), static_cast<int>(rng() % 80) - 40);
		for (auto flags : { std::ios_base::fmtflags(0), std::ios_base::fmtflags(std::ios_base::scientific), std::ios_base::fmtflags(std::ios_base::fixed) }) {
			for (std::streamsize precision : { 0, 1, 3, 6, 10, 17 }) {
				std::ostringstream ref;
				ref.flags(flags);
				ref.precision(precision);
				ref << d;
				std::string s = sw::universal::to_decimal_string(value<52>(d), flags, precision);
				if (s != ref.str()) {
					++nrOfFailedTestCases;
					if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: " << d << " flags " << flags << " precision " << precision << " : " << s << " expected " << ref.str() << '\n';
				}
			}
		}
	}
	return nrOfFailedTestCases;
}

// random encodings, the whole exponent range and the subnormals, against std::ostream
int VerifyEncodingsAgainstOstream(bool reportTestCases, int nrOfRandoms) {
	using namespace sw::universal::internal;
	std::mt19937_64 rng(22302);
	int nrOfFailedTestCases = 0;
	for (int i = 0; i < nrOfRandoms; ++i) {
		uint64_t bits = rng();
		if (i % 4 == 0) bits &= 0x800FFFFFFFFFFFFFull;  // a subnormal
		double d = sw::universal::BitCast<double>(bits);
		if (!std::isfinite(d)) continue;
		for (auto flags : { std::ios_base::fmtflags(0), std::ios_base::fmtflags(std::ios_base::scientific) }) {
			for (std::streamsize precision : { 0, 6, 16, 17, 25 }) {
				std::ostringstream ref;
				ref.flags(flags);
				ref.precision(precision);
				ref << d;
				std::string s = sw::universal::to_decimal_string(value<52>(d), flags, precision);
				if (s != ref.str()) {
					++nrOfFailedTestCases;
					if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: " << std::setprecision(17) << d << " flags " << flags << " precision " << precision << " : " << s << " expected " << ref.str() << '\n';
				}
			}
		}
	}
	return nrOfFailedTestCases;
}

}  // namespace universal
}  // namespace sw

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

	std::string test_suite = "Decimal Converter Test Suite";
	std::string test_tag = "decimal_converter";
	bool reportTestCases = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	// Report which algorithm is active
#ifdef DECIMAL_CONVERTER_USE_DRAGON
	std::cout << "Using: Dragon Algorithm\n\n";
#else
	std::cout << "Using: Grisu Algorithm (default)\n\n";
#endif

#if MANUAL_TESTING

	test_dragon_basic();
	test_value_conversion();
	test_ioflags();
	test_stream_insertion();

	{
		double values[] = {
			0.0,
			1.0,
			-1.0,
			0.1,
			0.2,
			0.3,
			0.4,
			0.5,
			0.6,
			0.7,
			0.8,
			0.9,
			1.0e-10,
			1.0e-20,
			1.0e-30,
			1.0e-40,
			1.0e+10,
			1.0e+20,
			1.0e+30,
			1.0e+40,
			std::numeric_limits<double>::denorm_min(),
			std::numeric_limits<double>::min(),
			std::numeric_limits<double>::max(),
			std::numeric_limits<double>::infinity(),
			std::numeric_limits<double>::quiet_NaN()};
		for (auto d : values) {
			print_value<52>(d);
			std::cout << '\n';
		}
	}

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures in manual testing

#else  // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyDragonHelpers(reportTestCases), test_tag, "Dragon helpers");
	nrOfFailedTestCases += ReportTestResult(VerifyIssueCases(reportTestCases), test_tag, "issue #2230 cases");
	nrOfFailedTestCases += ReportTestResult(VerifyRoundTrip(reportTestCases, 10000), test_tag, "round trip");
	nrOfFailedTestCases += ReportTestResult(VerifyAgainstOstream(reportTestCases, 1000), test_tag, "against std::ostream");
	nrOfFailedTestCases += ReportTestResult(VerifyEncodingsAgainstOstream(reportTestCases, 1000), test_tag, "encodings against std::ostream");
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
