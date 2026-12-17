// float_compare.cpp: fixpnt compared with float, double and long double values that it cannot hold
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

// The six comparisons of a fixpnt with a Real are those of the exact values. They converted the
// Real to the fixpnt first, so fixpnt(1) == 1.03125 was true in fixpnt<8,4>, a Real past the range
// compared with the wrapped or saturated value, and a NaN compared equal to 0 (#2258).
template<typename Fixpnt, typename Real>
int CheckAllComparisons(const Fixpnt& f, Real v, double fd, bool reportTestCases, int& shown) {
	// fd is f exactly; the reference compares fd with v in long double, exact for the values used
	const long double a = static_cast<long double>(fd), b = static_cast<long double>(v);
	const bool eq = (a == b), ne = (a != b), lt = (a < b), gt = (a > b), le = (a <= b), ge = (a >= b);
	int fails = 0;
	fails += ((f == v) != eq) + ((f != v) != ne) + ((f < v) != lt) + ((f > v) != gt) + ((f <= v) != le) + ((f >= v) != ge);
	fails += ((v == f) != eq) + ((v != f) != ne) + ((v > f) != lt) + ((v < f) != gt) + ((v >= f) != le) + ((v <= f) != ge);
	if (fails > 0 && reportTestCases && shown++ < 10) {
		std::cerr << "FAIL: " << to_binary(f) << " (" << fd << ") vs " << static_cast<double>(v) << '\n';
	}
	return fails > 0 ? 1 : 0;
}

template<typename Fixpnt, typename Real>
int VerifyFloatComparisons(bool reportTestCases) {
	constexpr unsigned nbits = Fixpnt::nbits;
	constexpr unsigned rbits = Fixpnt::rbits;
	static_assert(nbits <= 10, "an exhaustive enumeration");
	// every multiple of a quarter ulp across twice the range, so values on the grid, between grid
	// points and at the midpoints, inside and past the range; and the non-finite values
	const double ulp = std::ldexp(1.0, -static_cast<int>(rbits));
	const double top = std::ldexp(1.0, static_cast<int>(nbits) - static_cast<int>(rbits));   // twice maxpos
	std::vector<Real> values;
	for (double v = -top; v <= top; v += ulp / 4) values.push_back(static_cast<Real>(v));
	values.push_back(std::numeric_limits<Real>::infinity());
	values.push_back(-std::numeric_limits<Real>::infinity());
	values.push_back(std::numeric_limits<Real>::max());
	values.push_back(std::numeric_limits<Real>::lowest());
	values.push_back(std::numeric_limits<Real>::denorm_min());
	values.push_back(-std::numeric_limits<Real>::denorm_min());
	int nrOfFailedTests = 0, shown = 0;
	for (unsigned long long i = 0; i < (1ull << nbits); ++i) {
		Fixpnt f;
		f.setbits(i);
		const double fd = double(f);
		for (Real v : values) nrOfFailedTests += CheckAllComparisons(f, v, fd, reportTestCases, shown);
		// a NaN is unordered: only != holds
		const Real nan = std::numeric_limits<Real>::quiet_NaN();
		const bool nanOk = !(f == nan) && (f != nan) && !(f < nan) && !(f > nan) && !(f <= nan) && !(f >= nan) &&
		                   !(nan == f) && (nan != f) && !(nan < f) && !(nan > f) && !(nan <= f) && !(nan >= f);
		if (!nanOk) {
			++nrOfFailedTests;
			if (reportTestCases && shown++ < 10) std::cerr << "FAIL: " << to_binary(f) << " vs NaN is not unordered\n";
		}
	}
	return nrOfFailedTests;
}

// a fixpnt holding more bits than the Real: the comparison may not round the fixpnt to the Real
int VerifyWideComparisons(bool reportTestCases) {
	int nrOfFailedTests = 0;
	auto check = [&](bool ok, const std::string& label) {
		if (!ok) {
			++nrOfFailedTests;
			if (reportTestCases) std::cerr << "FAIL: " << label << '\n';
		}
	};
	using W = fixpnt<80, 8, Modulo, std::uint32_t>;
	W f(1);
	f <<= 60;
	W ulp;
	ulp.setbits(1);                                        // 2^-8
	f += ulp;                                              // 2^60 + 2^-8, which no double holds
	const double d = std::ldexp(1.0, 60);
	check(f > d && d < f && f != d && !(f == d) && f >= d && !(f <= d), "2^60 + 2^-8 > 2^60 (double)");
	const W g = f - ulp - ulp;                             // 2^60 - 2^-8
	check(g < d && d > g && g != d, "2^60 - 2^-8 < 2^60 (double)");
	check(W(d) == d && !(W(d) < d), "fixpnt(2^60) == 2^60");
	using F40 = fixpnt<40, 8, Saturate, std::uint32_t>;
	F40 h(16777216);
	h += F40(1);                                           // 2^24 + 1, which no float holds
	check(h > 16777216.0f && h < 16777218.0f && h != 16777216.0f, "2^24 + 1 between the floats 2^24 and 2^24 + 2");
#if LONG_DOUBLE_SUPPORT
	using W100 = fixpnt<100, 8, Modulo, std::uint32_t>;
	W100 k(1);
	k <<= 80;
	W100 kulp;
	kulp.setbits(1);
	k += kulp;                                             // 2^80 + 2^-8: no x87 or binary128 long double holds it
	const long double ld = std::ldexp(1.0L, 80);
	check(k > ld && ld < k && k != ld, "2^80 + 2^-8 > 2^80 (long double)");
	check(W100(1.5) < 1.5000000001L && W100(1.5) > 1.4999999999L && W100(1.5) == 1.5L, "1.5 against long doubles near it");
	if constexpr (std::numeric_limits<long double>::digits == 106) {
		// an IBM double-double holds 1 + 2^-200 exactly; so does fixpnt<210,205> (CodeRabbit on #2258)
		using D = fixpnt<210, 205, Modulo, std::uint32_t>;
		D a(0);
		a.setbit(205);
		a.setbit(5);                                       // 1 + 2^-200
		const long double v = 1.0L + std::ldexp(1.0L, -200);
		check(a == v && v == a && !(a < v) && !(a > v) && a <= v && a >= v, "fixpnt<210,205>(1 + 2^-200) == 1 + 2^-200 L");
		D b(a);
		b.setbit(5, false);
		b.setbit(4);                                       // 1 + 2^-201
		check(b < v && v > b && b != v, "1 + 2^-201 < 1 + 2^-200 L");
		const long double w = 1.0L - std::ldexp(1.0L, -200);   // a negative low part
		D c(0);
		c.setbit(205);
		c.setbit(5);
		check(c > w && w < c, "1 + 2^-200 > 1 - 2^-200 L");
		check(D(1.25) == 1.25L && D(1.25) < 1.25L + std::ldexp(1.0L, -150), "1.25 against 1.25 L and 1.25 + 2^-150 L");
		// the low part 2000 bits below the high one, which a conversion into the fixpnt drops
		using E = fixpnt<2002, 1000, Saturate, std::uint32_t>;
		E big(0);
		big.setbit(2000);                                  // 2^1000
		E ulp(0);
		ulp.setbit(0);                                     // 2^-1000
		const E g = big - ulp;
		const long double gv = std::ldexp(1.0L, 1000) - std::ldexp(1.0L, -1000);
		check(g == gv && gv == g && !(g < gv) && !(g > gv), "fixpnt<2002,1000>(2^1000 - 2^-1000) == 2^1000 - 2^-1000 L");
		check(g - ulp < gv && big > gv && big != gv, "2^1000 - 2^-999 < 2^1000 - 2^-1000 L < 2^1000");
	}
#endif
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

	std::string test_suite  = "fixpnt comparisons with native floating-point values";
	std::string test_tag    = "float compare";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	using F = fixpnt<8, 4, Modulo, std::uint8_t>;
	std::cout << std::boolalpha << "fixpnt(1) == 1.03125 : " << (F(1) == 1.03125) << '\n';
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<6, 2, Modulo, std::uint8_t>, double >(reportTestCases), "fixpnt<6,2,Modulo> vs double", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<6, 2, Saturate, std::uint8_t>, float >(reportTestCases), "fixpnt<6,2,Saturate> vs float", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<6, 6, Modulo, std::uint8_t>, double >(reportTestCases), "fixpnt<6,6,Modulo> vs double", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<6, 0, Saturate, std::uint8_t>, double >(reportTestCases), "fixpnt<6,0,Saturate> vs double", test_tag);
#if LONG_DOUBLE_SUPPORT
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<6, 3, Modulo, std::uint8_t>, long double >(reportTestCases), "fixpnt<6,3,Modulo> vs long double", test_tag);
#endif
	nrOfFailedTestCases += ReportTestResult(VerifyWideComparisons(reportTestCases), "wide fixpnt", test_tag);
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<8, 4, Modulo, std::uint8_t>, double >(reportTestCases), "fixpnt<8,4,Modulo> vs double", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<8, 4, Saturate, std::uint8_t>, float >(reportTestCases), "fixpnt<8,4,Saturate> vs float", test_tag);
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<10, 5, Modulo, std::uint16_t>, double >(reportTestCases), "fixpnt<10,5,Modulo> vs double", test_tag);
#endif

#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyFloatComparisons< fixpnt<10, 9, Saturate, std::uint16_t>, float >(reportTestCases), "fixpnt<10,9,Saturate> vs float", test_tag);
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
