// text_and_limits.cpp: dfixpnt numeric_limits values, text validation and the sign of a zero ceil (#2112)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <cstring>
#include <limits>
#include <cstdlib>
#include <string>

#include <universal/number/dfixpnt/dfixpnt.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

int CheckTrue(bool ok, const std::string& label) {
	if (ok) return 0;
	std::cout << "FAIL: " << label << '\n';
	return 1;
}

// Fill a stretch of the stack with a pattern, so that a value built in the next frame from
// uninitialized storage shows it: epsilon(), round_error() and denorm_min() set only digit 0 of a
// default-constructed dfixpnt, and read the rest uninitialized (#2112, found under Valgrind).
#if defined(_MSC_VER)
__declspec(noinline)
#else
__attribute__((noinline))
#endif
void PolluteStack() {
	volatile unsigned char junk[4096];
	for (unsigned i = 0; i < sizeof(junk); ++i) junk[i] = 0x99;
	(void)junk[0];
}

template<typename D>
#if defined(_MSC_VER)
__declspec(noinline)
#else
__attribute__((noinline))
#endif
int CheckLimits(const char* label) {
	int fails = 0;
	const D minpos(SpecificValue::minpos);
	fails += CheckTrue(std::numeric_limits<D>::epsilon() == minpos, std::string(label) + " epsilon() == 10^-radix");
	fails += CheckTrue(std::numeric_limits<D>::round_error() == minpos, std::string(label) + " round_error() == 10^-radix");
	fails += CheckTrue(std::numeric_limits<D>::denorm_min() == minpos, std::string(label) + " denorm_min() == 10^-radix");
	fails += CheckTrue(std::numeric_limits<D>::round_style == std::round_to_nearest, std::string(label) + " round_style is round_to_nearest");
	return fails;
}

template<typename D>
int VerifyLimits(const char* label) {
	PolluteStack();
	return CheckLimits<D>(label);
}

// excess fraction digits round half away from zero, as the conversion from a double and * and / do
// (USER decision on #2152): assign("0.999") on dfixpnt<4,2> was 0.99 while dfixpnt(0.999) was 1.00
template<typename D>
int VerifyTextRounding() {
	int fails = 0;
	D v;
	v.assign("0.999");
	fails += CheckTrue(v.to_string() == "1.00" && v == D(0.999), "assign(\"0.999\") rounds to 1.00, as D(0.999)");
	v.assign("0.994");
	fails += CheckTrue(v.to_string() == "0.99", "assign(\"0.994\") rounds down to 0.99");
	v.assign("0.995");
	fails += CheckTrue(v.to_string() == "1.00", "assign(\"0.995\") rounds half away from zero to 1.00");
	v.assign("-0.995");
	fails += CheckTrue(v.to_string() == "-1.00", "assign(\"-0.995\") rounds half away from zero to -1.00");
	v.assign("1.2349");
	fails += CheckTrue(v.to_string() == "1.23", "assign(\"1.2349\"): only the first dropped digit decides");
	// the carry past the integer digits: Saturate clamps to 99.99, Modulo drops it to 0.00
	v.assign("99.996");
	if constexpr (D::arithmetic) fails += CheckTrue(v.to_string() == "0.00", "Modulo assign(\"99.996\") wraps to 0.00");
	else fails += CheckTrue(v.to_string() == "99.99", "Saturate assign(\"99.996\") clamps to 99.99");
	return fails;
}

// assign() and operator>> took any character as a digit: assign("abc") was 123.00
template<typename D>
int VerifyText() {
	int fails = 0;
	D v;
	v.assign("abc");
	fails += CheckTrue(v.iszero(), "assign(\"abc\") leaves 0");
	v.assign("12x.5");
	fails += CheckTrue(v.iszero(), "assign(\"12x.5\") leaves 0");
	v.assign("1.2.3");
	fails += CheckTrue(v.iszero(), "assign(\"1.2.3\") leaves 0");
	v.assign("-");
	fails += CheckTrue(v.iszero(), "assign(\"-\") leaves 0");
	v.assign("-1.25");
	fails += CheckTrue(v.to_string() == "-1.25", "assign(\"-1.25\")");
	v.assign("+.5");
	fails += CheckTrue(v.to_string() == "0.50", "assign(\"+.5\")");
	v.assign("7.");
	fails += CheckTrue(v.to_string() == "7.00", "assign(\"7.\")");

	// integer digits past idigits follow the mode: dfixpnt<6,2> holds 4 integer digits
	D s;
	s.assign("12345.67");
	if constexpr (D::arithmetic) fails += CheckTrue(s.to_string() == "2345.67", "Modulo assign(\"12345.67\") drops the excess digit");
	else fails += CheckTrue(s.to_string() == "9999.99", "Saturate assign(\"12345.67\") clamps");
	s.assign("-12345.67");
	if constexpr (D::arithmetic) fails += CheckTrue(s.to_string() == "-2345.67", "Modulo assign(\"-12345.67\")");
	else fails += CheckTrue(s.to_string() == "-9999.99", "Saturate assign(\"-12345.67\") clamps");
	s.assign("001234.5");
	fails += CheckTrue(s.to_string() == "1234.50", "assign(\"001234.5\"): leading zeros are not an overflow");

	D w(3);
	fails += CheckTrue(!parse("abc", w) && w.to_string() == "3.00", "parse(\"abc\") fails and leaves the value");
	fails += CheckTrue(parse("-42.5", w) && w.to_string() == "-42.50", "parse(\"-42.5\")");

	std::istringstream bad("x1.2");
	D x(7);
	bad >> x;
	fails += CheckTrue(bad.fail() && x.to_string() == "7.00", "operator>> of \"x1.2\" sets failbit and leaves the value");
	std::istringstream good("12.75");
	good >> x;
	fails += CheckTrue(!good.fail() && x.to_string() == "12.75", "operator>> of \"12.75\"");
	return fails;
}

// a magnitude that rounds to 0 is +0 (#2076): ceil(-0.5) was -0
template<typename D>
int VerifyZeroSign() {
	int fails = 0;
	const D c = ceil(D(-0.5));
	fails += CheckTrue(c.iszero() && !c.sign(), "ceil(-0.5) is +0");
	const D c2 = ceil(D(-0.01));
	fails += CheckTrue(c2.iszero() && !c2.sign(), "ceil(-0.01) is +0");
	const D f = floor(D(-0.5));
	fails += CheckTrue(f.to_string() == "-1.00", "floor(-0.5) is -1");
	const D c3 = ceil(D(-1.5));
	fails += CheckTrue(c3.to_string() == "-1.00", "ceil(-1.5) is -1");
	return fails;
}

// numeric_limits names the radix 10, and the exponents follow the standard's convention: min() is
// radix^(min_exponent - 1), and 10^(max_exponent - 1) is the largest power of ten held (#2258)
int VerifyRadixAndExponents() {
	int fails = 0;
	using L = std::numeric_limits<dfixpnt<8, 3>>;
	static_assert(L::radix == 10, "numeric_limits<dfixpnt>::radix");
	fails += CheckTrue(L::radix_value == 10, "radix_value is kept");
	fails += CheckTrue(L::min_exponent == -2 && L::max_exponent == 5, "dfixpnt<8,3> min_exponent -2, max_exponent 5");
	fails += CheckTrue(L::min_exponent10 == -3 && L::max_exponent10 == 4, "dfixpnt<8,3> exponent10 pair -3, 4");
	fails += CheckTrue(double(L::min()) == 0.001, "dfixpnt<8,3> min() == 10^(min_exponent - 1)");
	using F = std::numeric_limits<dfixpnt<3, 3>>;
	fails += CheckTrue(F::min_exponent == -2 && F::max_exponent == 0 && F::max_exponent10 == -1, "dfixpnt<3,3> exponents");
	using I = std::numeric_limits<dfixpnt<5, 0>>;
	fails += CheckTrue(I::min_exponent == 1 && I::max_exponent == 5 && I::is_integer, "dfixpnt<5,0> exponents");
	return fails;
}

// long double in and out, and the integer types beyond int, long and long long (#2258: 1.5L was
// ambiguous, and there were no unsigned, short or char casts)
int VerifyMoreConversions() {
	int fails = 0;
	using D = dfixpnt<8, 3>;
	fails += CheckTrue(static_cast<unsigned>(D(42.9)) == 42u && static_cast<short>(D(-42.9)) == -42, "unsigned and short casts");
	fails += CheckTrue(static_cast<unsigned char>(D(7)) == 7u && static_cast<char>(D(7)) == 7, "char casts");
	fails += CheckTrue(static_cast<unsigned long>(D(99999.999)) == 99999ul, "unsigned long cast");
#if LONG_DOUBLE_SUPPORT
	fails += CheckTrue(D(1.5L) == D(1.5) && D(-2.125L) == D(-2.125), "dfixpnt<8,3>(1.5L), (-2.125L)");
	D a;
	a = 0.0625L;                                           // 0.0625 rounds half away from zero to 0.063
	fails += CheckTrue(a == D(0.063), "dfixpnt<8,3> = 0.0625L rounds to 0.063, got " + a.to_string());
	fails += CheckTrue(static_cast<long double>(D(2.5)) == 2.5L, "(long double)dfixpnt<8,3>(2.5)");
	fails += CheckTrue(D(std::numeric_limits<long double>::infinity()) == D(SpecificValue::maxpos), "dfixpnt<8,3>(inf L) saturates");
	fails += CheckTrue(D(std::numeric_limits<long double>::quiet_NaN()).iszero(), "dfixpnt<8,3>(NaN L) is 0");
	if constexpr (std::numeric_limits<long double>::digits >= 64) {
		// 0.1L carries 64 or more bits: it is 0.1 to 19 digits, where 0.1 (double) is 0.1000000000000000055
		using W = dfixpnt<20, 19>;
		fails += CheckTrue(W(0.1L).to_string() == "0.1000000000000000000", "dfixpnt<20,19>(0.1L) = " + W(0.1L).to_string());
		const long double big = std::ldexp(1.0L, 62) + 1.0L;   // 2^62 + 1, which no double holds
		using B = dfixpnt<19, 0>;
		fails += CheckTrue(B(big).to_string() == "4611686018427387905", "dfixpnt<19,0>(2^62 + 1 L) = " + B(big).to_string());
		// 1 + 2^-63 = 1.000000000000000000108..., rounded at 20 fraction digits
		using F20 = dfixpnt<21, 20>;
		const long double one_ulp = std::ldexp(1.0L, -63);
		fails += CheckTrue(F20(1.0L + one_ulp).to_string() == "1.00000000000000000011", "dfixpnt<21,20>(1 + 2^-63 L) = " + F20(1.0L + one_ulp).to_string());
	}
	if constexpr (std::numeric_limits<long double>::max_exponent > std::numeric_limits<double>::max_exponent) {
		// past double's range, the long double keeps the value: 10^309 was an infinity (CodeRabbit on #2258)
		using H = dfixpnt<310, 0>;
		H h;
		h.assign("1" + std::string(309, '0'));
		// correctly rounded, against strtold, which is: it was Horner in long double, one rounding per
		// digit, 1-2 ulp off (#2370). The references are parsed at run time: a literal past double's
		// range would not parse on a long double without the wider range, where this block is discarded.
		const long double e309 = std::strtold("1e309", nullptr);
		fails += CheckTrue(static_cast<long double>(h) == e309, "(long double)dfixpnt<310,0>(10^309)");
		fails += CheckTrue(static_cast<long double>(-h) == -e309, "(long double)dfixpnt<310,0>(-10^309)");
		using T = dfixpnt<400, 400>;
		fails += CheckTrue(static_cast<long double>(T(SpecificValue::minpos)) == std::strtold("1e-400", nullptr), "(long double)dfixpnt<400,400>(10^-400)");
		using K = dfixpnt<400, 0>;
		K k;
		k.assign("1" + std::string(330, '0'));
		fails += CheckTrue(static_cast<long double>(k) == std::strtold("1e330", nullptr), "(long double)dfixpnt<400,0>(10^330)");
		k.assign(std::string(400, '9'));
		fails += CheckTrue(static_cast<long double>(k) == std::strtold("1e400", nullptr), "(long double)dfixpnt<400,0>(10^400 - 1)");
		// 40 significant digits, every one of them held: more than a binary128 significand resolves
		using R = dfixpnt<440, 440>;
		R r;
		const std::string tiny = "0." + std::string(400, '0') + "1234567890123456789012345678901234567891";
		r.assign(tiny);
		fails += CheckTrue(static_cast<long double>(r) == std::strtold(tiny.c_str(), nullptr), "(long double)dfixpnt<440,440>(1.2345...e-401)");
		fails += CheckTrue(static_cast<long double>(-r) == -std::strtold(tiny.c_str(), nullptr), "(long double)dfixpnt<440,440>(-1.2345...e-401)");
		fails += CheckTrue(static_cast<long double>(H(12345)) == 12345.0L, "(long double)dfixpnt<310,0>(12345) still through double");
	}
	if constexpr (std::numeric_limits<long double>::digits == 106) {
		// an IBM double-double holds 1 + 2^-200: it is 1 to 45 digits, and 1 + 2^-130 is 1 + 7.3e-40
		// (CodeRabbit on #2258: a sticky bit at bit 128 gave 1.0000000000000000000000000000000000000059)
		using F45 = dfixpnt<46, 45>;
		const long double v = 1.0L + std::ldexp(1.0L, -200);
		fails += CheckTrue(F45(v).to_string() == "1." + std::string(45, '0'), "dfixpnt<46,45>(1 + 2^-200 L) = " + F45(v).to_string());
		const long double u = 1.0L + std::ldexp(1.0L, -130);   // 7.346839692639297...e-40
		fails += CheckTrue(F45(u).to_string() == "1.000000000000000000000000000000000000000734684", "dfixpnt<46,45>(1 + 2^-130 L) = " + F45(u).to_string());
		fails += CheckTrue(F45(-u).to_string() == "-1.000000000000000000000000000000000000000734684", "dfixpnt<46,45>(-(1 + 2^-130) L)");
	}
	if constexpr (std::numeric_limits<long double>::digits >= 113) {
		// binary128 holds 1 + 2^-65 = 1.0000000000000000000271...: every significand bit counts, not only
		// the top 64 and a sticky bit, which gave 1.00000000000000000011 (CodeRabbit on #2258)
		using F20 = dfixpnt<21, 20>;
		const long double v = 1.0L + std::ldexp(1.0L, -65);
		fails += CheckTrue(F20(v).to_string() == "1.00000000000000000003", "dfixpnt<21,20>(1 + 2^-65 L) = " + F20(v).to_string());
		const long double w = -(std::ldexp(1.0L, 100) + std::ldexp(1.0L, -12));   // 113 bits apart
		using G = dfixpnt<40, 8>;
		fails += CheckTrue(G(w).to_string() == "-1267650600228229401496703205376.00024414", "dfixpnt<40,8>(-(2^100 + 2^-12) L) = " + G(w).to_string());
	}
#endif
	return fails;
}

}} // namespace sw::universal

// Regression testing guards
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

	std::string test_suite  = "dfixpnt numeric_limits, text validation and zero sign (#2112)";
	std::string test_tag    = "text and limits";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	std::cout << "epsilon of dfixpnt<8,3> = " << std::numeric_limits<dfixpnt<8, 3>>::epsilon() << '\n';
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyLimits<dfixpnt<8, 3, DecimalEncoding::BCD>>("dfixpnt<8,3,BCD>"), test_tag, "numeric_limits, BCD");
	nrOfFailedTestCases += ReportTestResult(VerifyLimits<dfixpnt<8, 3, DecimalEncoding::BID>>("dfixpnt<8,3,BID>"), test_tag, "numeric_limits, BID");
	nrOfFailedTestCases += ReportTestResult(VerifyLimits<dfixpnt<9, 3, DecimalEncoding::DPD>>("dfixpnt<9,3,DPD>"), test_tag, "numeric_limits, DPD");
	nrOfFailedTestCases += ReportTestResult(VerifyText<dfixpnt<6, 2, DecimalEncoding::BCD>>(), test_tag, "assign, parse, operator>>, BCD");
	nrOfFailedTestCases += ReportTestResult(VerifyText<dfixpnt<6, 2, DecimalEncoding::DPD>>(), test_tag, "assign, parse, operator>>, DPD");
	nrOfFailedTestCases += ReportTestResult(VerifyTextRounding<dfixpnt<4, 2, DecimalEncoding::BCD, false>>(), test_tag, "excess fraction digits round, Saturate");
	nrOfFailedTestCases += ReportTestResult(VerifyTextRounding<dfixpnt<4, 2, DecimalEncoding::DPD, true>>(), test_tag, "excess fraction digits round, Modulo");
	nrOfFailedTestCases += ReportTestResult(VerifyText<dfixpnt<6, 2, DecimalEncoding::BCD, Saturate>>(), test_tag, "assign, parse, operator>>, BCD Saturate");
	nrOfFailedTestCases += ReportTestResult(VerifyZeroSign<dfixpnt<4, 2, DecimalEncoding::BCD>>(), test_tag, "ceil and floor zero sign");
	nrOfFailedTestCases += ReportTestResult(VerifyRadixAndExponents(), test_tag, "numeric_limits radix and exponents (#2258)");
	nrOfFailedTestCases += ReportTestResult(VerifyMoreConversions(), test_tag, "long double and the other integer casts (#2258)");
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
