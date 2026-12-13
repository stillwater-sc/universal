// api.cpp: functional tests of the value type API
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <universal/utility/directives.hpp>
// configure the value<> environment
#define BITBLOCK_THROW_ARITHMETIC_EXCEPTION 0
#define VALUE_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/edecimal/edecimal.hpp>
#include <universal/internal/value/value.hpp>		// TODO remove: INTERNAL class: not part of the public Universal API
#include <universal/verification/test_suite.hpp>
#include <sstream>
#include <limits>

using namespace sw::universal;
using namespace sw::universal::internal;

template<unsigned fbits>
int Check(const value<fbits>& v, double ref, bool reportTestCases) {
	int fails = 0;
	if (v.to_double() != ref) {
		++fails;
		if (reportTestCases) {
			std::cout << v << " != " << ref << '\n';
		}
	}
	return fails;
}

// check all native type conversions
int CheckConversion(bool reportTestCases) { 
	constexpr double reference = 8;
	signed char        sc = (signed char)reference;
	short              ss = (short)reference;
	int                si = (int)reference;
	long               sl = (long)reference;
	long long          sll = (long long)reference;
	char               uc = (char)reference;
	unsigned short     us = (unsigned short)reference;
	unsigned int       ui = (unsigned int)reference;
	unsigned long      ul = (unsigned long)reference;
	unsigned long long ull = (unsigned long long)reference;
	float              f = (float)reference;
	double             d = (double)reference;
	long double        ld = (long double)reference;

	int nrOfFailedTestCases = 0;
	sw::universal::internal::value<11> v;
	v = sc;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = ss;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = si;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = sl;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = sll;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = uc;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = us;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = ui;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = ul;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = ull;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = f;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = d;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);
	v = ld;
	nrOfFailedTestCases += Check(v, reference, reportTestCases);

	return nrOfFailedTestCases;
}

template<typename Real,
	typename = typename std::enable_if<std::is_floating_point<Real>::value, Real>::type>
void ShowComponentsOfNativeReal(Real fp) {
	constexpr unsigned fbits = sw::universal::ieee754_parameter<Real>::fbits;
	bool s{ false };
	uint64_t rawExponentBits{ 0 }, lowerBits{ 0 }, upperBits{ 0 };
	sw::universal::extractFields(fp, s, rawExponentBits, lowerBits, upperBits);
	auto oldPrecision = std::cout.precision();
	auto max_digits = std::numeric_limits<long double>::digits10 + 1;
	std::cout << std::setprecision(std::numeric_limits<Real>::digits10);
	std::cout << "components of a " 
		<< std::setw(25) << typeid(Real).name() << " : " 
		<< std::setw(max_digits) << fp 
		<< " : (" << s << ", " << rawExponentBits << ", " << to_binary(lowerBits, fbits, true) << ")\n";
	std::cout << std::setprecision(oldPrecision);
}

void SetBits() {
	/*
	(+, -10, 0b000'0000'0010'0000'0000'0000) : 0.000977516174316406
	(+, -10, 0b000'0000'0010'0000'0000'0000) : 0.000977516174316406
	(+,   0, 0b000'0000'0010'0000'0000'0000) : 1.0009765625
	(+,   0, 0b000'0000'0010'0000'0000'0000) : 1.0009765625
	(+,  10, 0b000'0000'0010'0000'0000'0000) : 1025
	(+,  10, 0b000'0000'0010'0000'0000'0000) : 1025
	*/
    
	auto oldPrecision = std::cout.precision();
	std::cout << std::setprecision(15);
	value<23>    a;
	bitblock<23> bb;
	float        f;

	bb.set(13, true);
	std::cout << bb << '\n';

	a.set(false, -10, bb, false, false, false);
	std::cout << to_triple(a) << " : " << (float) a << '\n';
	f = (1.0 + 1.0 / 1024) / 1024;
	std::cout << to_triple(f, true) << " : " << f << '\n';

	a.set(false, 0, bb, false, false, false);
	std::cout << to_triple(a) << " : " << (float) a << '\n';
	f = 1.0 + 1.0 / 1024;
	std::cout << to_triple(f, true) << " : " << f << '\n';

	a.set(false, 10, bb, false, false, false);
	std::cout << to_triple(a) << " : " << (float) a << '\n';
	f = (1.0 + 1.0 / 1024) * 1024;
	std::cout << to_triple(f, true) << " : " << f << '\n';

	// reset the stream
	std::cout << std::setprecision(oldPrecision);
}

void TestStreamFlags() {
	std::cout << "Native floating point types\n";
	double d = 3.14159265358979323846264338327950;
	auto   oldPrecision = std::cout.precision();
	std::cout << std::setprecision(17) << std::scientific << d << '\n';
	std::cout << std::fixed << d << '\n';
	std::cout.unsetf(std::ios_base::scientific);
	std::cout << std::setprecision(oldPrecision);

	float f = 3.1415926535f;
	std::cout << std::fixed << f << '\n';
	std::cout.unsetf(std::ios_base::fixed);
	std::cout << f << '\n';

	std::cout << "value<23> type\n";
	value<23> v;
	v.setnan();
	std::cout << v << '\n';
	v.setinf();
	std::cout << v << '\n';
	v.setsign(false);
	std::cout << v << '\n';
	std::cout << std::showpos << v << '\n';
	std::cout.unsetf(std::ios_base::showpos);
	v = f;
	std::cout << v << '\n';                       // flags: 0b0000'0010'0000'0001
	std::cout << std::scientific << v << '\n';    // flags: 0b0001'0010'0000'0001
	std::cout << std::fixed << v << '\n';         // flags: 0b0010'0010'0000'0001
	std::cout << std::hexfloat << v << '\n';      // flags: 0b0011'0010'0000'0001
	std::cout << std::defaultfloat << v << '\n';  // flags: 0b0000'0010'0000'0001
}

// value::set(sign, scale, fraction, ...) builds (1 + fraction) * 2^scale, as SetBits() prints
int VerifySet(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	bitblock<23> bb;
	bb.set(13, true);   // fraction 2^-10
	const int scales[] = { -10, 0, 10 };
	for (int scale : scales) {
		value<23> a;
		a.set(false, scale, bb, false, false, false);
		float reference = std::ldexp(1.0f + 1.0f / 1024.0f, scale);
		if (float(a) != reference) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: set(+, " << scale << ", 2^-10) = " << float(a) << " reference " << reference << '\n';
		}
	}
	return nrOfFailedTestCases;
}

// a value<23> prints as the float it holds, under the stream's flags and precision
int VerifyStreamFlags(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	auto print = [](auto v, std::ios_base::fmtflags flags, std::streamsize precision) {
		std::ostringstream ss;
		ss.flags(flags);
		ss.precision(precision);
		ss << v;
		return ss.str();
	};
	const std::ios_base::fmtflags flags[] = {
		std::ios_base::fmtflags(0), std::ios_base::scientific, std::ios_base::fixed,
		std::ios_base::showpos, std::ios_base::scientific | std::ios_base::uppercase,
	};
	const float values[] = { 3.1415926535f, -0.001f, 1024.0f, 1.0e-20f, 6.0e30f, 0.0f };
	for (float f : values) {
		value<23> v(f);
		for (auto fl : flags) {
			for (std::streamsize precision : { 0, 3, 6, 9 }) {
				std::string got = print(v, fl, precision), expected = print(f, fl, precision);
				if (got != expected) {
					++nrOfFailedTestCases;
					if (reportTestCases) std::cout << "FAIL: " << f << " flags " << fl << " precision " << precision << " : " << got << " expected " << expected << '\n';
				}
			}
		}
	}
	// the special values: setinf() defaults to the negative infinity (the posit NaR mapping)
	value<23> nan, inf, ninf;
	nan.setnan();
	inf.setinf(false);
	ninf.setinf(true);
	const std::pair<std::string, std::string> specials[] = {
		{ print(nan, std::ios_base::fmtflags(0), 6), "nan" },
		{ print(inf, std::ios_base::fmtflags(0), 6), "inf" },
		{ print(inf, std::ios_base::showpos, 6), "+inf" },
		{ print(ninf, std::ios_base::fmtflags(0), 6), "-inf" },
		{ print(inf, std::ios_base::uppercase, 6), print(std::numeric_limits<float>::infinity(), std::ios_base::uppercase, 6) },
		{ print(ninf, std::ios_base::uppercase | std::ios_base::showpos, 6), print(-std::numeric_limits<float>::infinity(), std::ios_base::uppercase | std::ios_base::showpos, 6) },
		{ print(inf, std::ios_base::uppercase | std::ios_base::showpos, 6), print(std::numeric_limits<float>::infinity(), std::ios_base::uppercase | std::ios_base::showpos, 6) },
	};
	for (const auto& [got, expected] : specials) {
		if (got != expected) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: special value printed " << got << " expected " << expected << '\n';
		}
	}
	return nrOfFailedTestCases;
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
	using namespace sw::universal::internal;

	std::string test_suite  = "value class API";
	std::string test_tag    = "value";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	std::cout << test_suite << '\n';
	std::cout << (reportTestCases ? " " : "not ") << "reporting individual testcases\n";

#if MANUAL_TESTING

	nrOfFailedTestCases += CheckConversion(reportTestCases);

	long double fp = 1.234567890123456789012345l;
	ShowComponentsOfNativeReal<float>(static_cast<float>(fp));
	ShowComponentsOfNativeReal<double>(static_cast<double>(fp));
	ShowComponentsOfNativeReal<long double>(fp);

	SetBits();
	TestStreamFlags();

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(CheckConversion(reportTestCases), test_tag, "native conversions");
	nrOfFailedTestCases += ReportTestResult(VerifySet(reportTestCases), test_tag, "set");
	nrOfFailedTestCases += ReportTestResult(VerifyStreamFlags(reportTestCases), test_tag, "stream flags");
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
catch (const std::runtime_error& err) {
	std::cerr << "Uncaught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
