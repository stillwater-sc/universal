// api.cpp : class API tests for adaptive precision binary rational number system type
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <string>
#include <universal/number/erational/erational.hpp>   // TODO: currently just a decimal rational
#include <universal/verification/test_suite.hpp>

/*
   The goal of the rational number system is to provide a flexible
   and easy to use rational arithmetic type.
*/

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

	std::string test_suite  = "erational class API ";
	std::string test_tag    = "API";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	using Rational = sw::universal::erational;

	Rational a, b, c, d;
	a = -1;
	b = 8;
	c = a / b;
	std::cout << a << " / " << b << " = " << c << '\n';
	a = 3;
	d = a / b;
	std::cout << a << " / " << b << " = " << d << '\n';
	a = c;
	b = d;
	c = a + b;
	std::cout << a << " + " << b << " = " << c << '\n';
	c = a - b;
	std::cout << a << " - " << b << " = " << c << '\n';
	d = a * b;
	std::cout << a << " * " << b << " = " << d << '\n';
	a = -a;
	b = -b;
	c = a + b;
	std::cout << a << " + " << b << " = " << c << '\n';
	c = a - b;
	std::cout << a << " - " << b << " = " << c << '\n';
	d = a * b;
	std::cout << a << " * " << b << " = " << d << '\n';

	{
		edecimal a, b, remainder;
		a = 3; b = 9;
		while (a % b > 0) {
			remainder = a % b;
			a = b;
			b = remainder;
		}
		std::cout << "gcd of (3, 9) = " << remainder << '\n';
	}

	a = 1;
	b = 10;
	c = a / b;
	std::cout << "c = " << c << " : " << double(c) << " : " << to_binary(double(c)) << '\n';
	b = 7;
	c = a / b;
	std::cout << "c = " << c << " : " << double(c) << " : " << to_binary(double(c)) << '\n';


	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	{
		// the walk-through of the manual branch, with its results checked (#2207)
		using Rational = sw::universal::erational;
		int nrOfFailures = 0;
		auto expect = [&](const Rational& r, const char* expected, const char* what) {
			if (to_string(r) != expected) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: " << what << " = " << to_string(r) << ", expected " << expected << '\n';
			}
		};
		Rational a, b, c, d;
		a = -1;
		b = 8;
		c = a / b;          expect(c, "-1/8", "-1 / 8");
		a = 3;
		d = a / b;          expect(d, "3/8", "3 / 8");
		a = c;
		b = d;
		expect(a + b, "1/4", "-1/8 + 3/8");
		expect(a - b, "-1/2", "-1/8 - 3/8");
		expect(a * b, "-3/64", "-1/8 * 3/8");
		expect(a / b, "-1/3", "-1/8 / 3/8");
		a = -a;
		b = -b;
		expect(a + b, "-1/4", "1/8 + -3/8");
		expect(a - b, "1/2", "1/8 - -3/8");
		expect(a * b, "-3/64", "1/8 * -3/8");

		// the parse forms
		struct { const char* text; const char* value; } parses[] = {
			{ "42", "42/1" }, { "-1000", "-1000/1" }, { "355/113", "355/113" }, { "8/18", "4/9" },
			{ "3.14", "157/50" }, { "-0.5", "-1/2" }, { "1.5e2", "150/1" }, { "1.5e-1", "3/20" }, { "3.14/2", "157/100" },
		};
		for (const auto& p : parses) {
			Rational r;
			if (!r.parse(p.text)) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: parse(" << p.text << ") rejected\n";
			}
			else expect(r, p.value, p.text);
		}
		for (const char* bad : { "1/0", "", "1/2/3", "abc" }) {
			Rational r;
			if (r.parse(bad)) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: parse(\"" << bad << "\") accepted as " << r << '\n';
			}
		}

		// conversions: to native floating-point rounded once, to integers truncated toward zero,
		// and a double held exactly
		auto check = [&](bool ok, const char* what) {
			if (!ok) {
				++nrOfFailures;
				if (reportTestCases) std::cerr << "FAIL: " << what << '\n';
			}
		};
		check(double(Rational(1, 10)) == 0.1, "double(1/10) == 0.1");
		check(double(Rational(1, 7)) == 1.0 / 7.0, "double(1/7) == 1.0/7.0");
		check(float(Rational(1, 3)) == 1.0f / 3.0f, "float(1/3) == 1.0f/3.0f");
		check(int(Rational(-7, 2)) == -3, "int(-7/2) == -3");
		check(static_cast<long long>(Rational(7, 2)) == 3, "long long(7/2) == 3");
		expect(Rational(0.1), "3602879701896397/36028797018963968", "erational(0.1)");
		check(double(Rational(0.1)) == 0.1, "double(erational(0.1)) == 0.1");

		// comparison is by value, whatever the encoding
		check(Rational(1, 2) < Rational(2, 3), "1/2 < 2/3");
		check(Rational(-1, 2) == Rational(2, -4), "-1/2 == 2/-4");
		check(Rational(0, 5).iszero() && !Rational(0, 5).isneg(), "0/5 is a positive zero");

		nrOfFailedTestCases += ReportTestResult(nrOfFailures, "erational", "API walk-through");
	}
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
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::erational_arithmetic_exception& err) {
	std::cerr << "Uncaught arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::erational_internal_exception& err) {
	std::cerr << "Uncaught internal exception: " << err.what() << std::endl;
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
