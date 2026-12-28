// logic.cpp : test suite runner for logic operators between posit2 values
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// enable literals to simplify the testing codes
#define POSIT_ENABLE_LITERALS 1
#include <cmath>
#include <limits>
#include <universal/number/posit/posit.hpp>
#include <universal/verification/posit_test_suite.hpp>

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

namespace sw { namespace universal {

	// Comparisons with a native operand compare the values exactly (#2323): the operand used to be
	// converted into the posit first, which rounds and saturates, so posit<8,0>(64) == 1000 and
	// posit<8,0>(1) == 1.01 were true. A NaN is unordered, NaR lies below every number, and +-inf
	// above and below every posit. The reference is double's own comparison, exact here: every
	// posit<nbits,es> below is exact in double, and so is every operand.
	template<typename Posit, typename Native>
	int VerifyAgainstNative(const Posit& p, Native v, bool reportTestCases) {
		const double pv = p.isnar() ? -std::numeric_limits<double>::infinity() : double(p);
		const double dv = static_cast<double>(v);
		const bool vnan = (dv != dv);
		// NaR below everything that is not a NaN, -inf included
		const bool lt = !vnan && (p.isnar() ? true : pv < dv);
		const bool eq = !vnan && !p.isnar() && pv == dv;
		const bool gt = !vnan && !p.isnar() && pv > dv;
		int fails = 0;
		auto check = [&](bool got, bool want, const char* op) {
			if (got != want) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << to_binary(p) << ' ' << op << ' ' << v << ": " << got << '\n';
			}
		};
		check(p == v, eq, "==");  check(v == p, eq, "== (reversed)");
		check(p != v, !eq, "!="); check(v != p, !eq, "!= (reversed)");
		check(p < v, lt, "<");    check(v > p, lt, "> (reversed)");
		check(p > v, gt, ">");    check(v < p, gt, "< (reversed)");
		check(p <= v, lt || eq, "<="); check(v >= p, lt || eq, ">= (reversed)");
		check(p >= v, gt || eq, ">="); check(v <= p, gt || eq, "<= (reversed)");
		return fails;
	}

	template<unsigned nbits, unsigned es>
	int VerifyNativeComparisons(bool reportTestCases) {
		using Posit = posit<nbits, es>;
		int fails = 0;
		const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
		for (unsigned i = 0; i < (1u << nbits); ++i) {
			Posit p;
			p.setbits(i);
			// every posit, the midpoints and quarter points between neighbours, and past the ends
			Posit next(p);
			++next;
			const double a = p.isnar() ? 0.0 : double(p);
			for (double v : { a, a * 1.0000001, a * 0.9999999, a + 0.25, a - 0.25, 1000.0, -1000.0, 1e300, -1e300, 1e-300, -1e-300, 0.0, -0.0, nan, inf, -inf }) {
				fails += VerifyAgainstNative(p, v, reportTestCases);
				fails += VerifyAgainstNative(p, static_cast<float>(v), reportTestCases);
			}
			if (!p.isnar() && !next.isnar()) {
				const double mid = (a + double(next)) / 2.0;   // exact in double
				fails += VerifyAgainstNative(p, mid, reportTestCases);
				fails += VerifyAgainstNative(next, mid, reportTestCases);
			}
			for (long long v : { 0ll, 1ll, -1ll, 3ll, 63ll, 64ll, 65ll, 1000ll, -1000ll, 1ll << 40 }) {
				fails += VerifyAgainstNative(p, v, reportTestCases);
				fails += VerifyAgainstNative(p, static_cast<int>(v), reportTestCases);
				fails += VerifyAgainstNative(p, static_cast<short>(v), reportTestCases);
				fails += VerifyAgainstNative(p, static_cast<signed char>(v), reportTestCases);
				if (v >= 0) fails += VerifyAgainstNative(p, static_cast<unsigned long long>(v), reportTestCases);
				if (v >= 0) fails += VerifyAgainstNative(p, static_cast<unsigned>(v), reportTestCases);
			}
		}
		return fails;
	}

	// integers past double's precision, and past the posit's range, at wide posits
	int VerifyWideNativeComparisons(bool reportTestCases) {
		int fails = 0;
		auto expect = [&](bool ok, const char* what) {
			if (!ok) { ++fails; if (reportTestCases) std::cerr << "FAIL " << what << '\n'; }
		};
		using P = posit<128, 2>;
		const long long p60 = 1ll << 60;
		const P a(p60);
		expect(a < p60 + 1 && a != p60 + 1 && p60 + 1 > a && a == p60, "posit<128,2>(2^60) < 2^60 + 1");
		expect(P(p60 + 1) == p60 + 1 && !(P(p60 + 1) < p60 + 1), "posit<128,2>(2^60 + 1) == 2^60 + 1");
		const unsigned long long umax = std::numeric_limits<unsigned long long>::max();
		const long long lmin = std::numeric_limits<long long>::min(), lmax = std::numeric_limits<long long>::max();
		using W = posit<256, 5>;
		expect(W(umax) == umax && W(lmin) == lmin && W(lmax) == lmax, "posit<256,5> holds the 64-bit extremes");
		expect(W(std::ldexp(1.0, 64)) > umax && W(std::ldexp(1.0, 63)) > lmax && W(-std::ldexp(1.0, 63)) == lmin, "2^64 > UINT64_MAX, 2^63 > INT64_MAX, -2^63 == INT64_MIN");
		expect(W(-std::ldexp(1.0, 64)) < lmin && W(std::ldexp(1.0, 63)) < umax, "-2^64 < INT64_MIN, 2^63 < UINT64_MAX");
		using Q = posit<32, 2>;   // 2^64 and 2^63 are posit<32,2> values, the 64-bit extremes are not
		expect(Q(umax) > umax && Q(std::ldexp(1.0, 63)) > lmax && Q(-std::ldexp(1.0, 63)) == lmin, "posit<32,2> rounds the extremes, compares exactly");
		const posit<8, 0> m(64);
		expect(!(m == 1000) && m < 1000 && m < umax && m > lmin && !(posit<8, 0>(1) == 1.01) && posit<8, 0>(1) < 1.01, "posit<8,0>: 64 < 1000, 1 < 1.01");
		using D = posit<64, 3>;   // a double between two posit<64,3> values near 2^400, where the posit is coarser
		const D big(std::ldexp(1.0, 400));
		const double just_above = std::ldexp(1.0 + std::ldexp(1.0, -52), 400);
		expect(big < just_above && big != just_above && just_above > big, "posit<64,3>(2^400) < 2^400 (1 + 2^-52)");
		// posit<64,3> maxpos is 2^496, below DBL_MAX: the direction, not just "not equal" (QA sweep #2334)
		expect(D(SpecificValue::maxpos) < std::numeric_limits<double>::max() && !(D(SpecificValue::maxpos) > std::numeric_limits<double>::max()), "posit<64,3> maxpos (2^496) < DBL_MAX");
		// t == -2^digits, a power of 2, with v != min(): the posit rounded v to -2^digits, so p < v
		// (#2326, from QA sweep #2334). Only long long at v == min() reached this branch before
		expect(Q(-std::ldexp(1.0, 63)) < lmin + 1 && !(Q(-std::ldexp(1.0, 63)) == lmin + 1) && lmin + 1 > Q(-std::ldexp(1.0, 63)), "posit<32,2>(-2^63) < INT64_MIN + 1");
		{
			const posit<16, 1> s(-32767);   // rounds to -32768
			const short sv = -32767, smin = -32768;
			expect(s == -32768.0 && s < sv && !(s == sv) && sv > s && s == smin, "posit<16,1>(-32767) is -32768 < (short)-32767");
			const posit<8, 1> c(-127);      // rounds to -128
			const signed char cv = -127, cmin = -128;
			expect(c == -128.0 && c < cv && !(c == cv) && cv > c && c == cmin, "posit<8,1>(-127) is -128 < (signed char)-127");
		}
#if LONG_DOUBLE_SUPPORT
		// a long double with more bits than a double (x87, quad): v is compared exactly, not through
		// double (#2326, from QA sweep #2334). posit<128,2> holds 1 + 2^-60 exactly. IBM double-double
		// (106 digits on POWER) is a pair of doubles, not one significand, and is left out
		constexpr int ldDigits = std::numeric_limits<long double>::digits;
		if constexpr (ldDigits == 64 || ldDigits == 113) {
			const P q = P(1.0) + P(std::ldexp(1.0, -60));
			const long double above = 1.0L + std::ldexp(1.0L, -59), at = 1.0L + std::ldexp(1.0L, -60);
			expect(q < above && !(q == above) && above > q, "posit<128,2>(1 + 2^-60) < 1 + 2^-59 (long double)");
			expect(q == at && !(q < at) && !(q > at) && at == q, "posit<128,2>(1 + 2^-60) == 1 + 2^-60 (long double)");
		}
#endif
		const posit<256, 5> huge(SpecificValue::maxpos);
		expect(huge > std::numeric_limits<double>::max() && huge < std::numeric_limits<double>::infinity(), "posit<256,5> maxpos lies between DBL_MAX and inf");
		return fails;
	}

}}

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "posit2 logic operator validation";
	std::string test_tag    = "comparisons";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	{
		constexpr size_t nbits = 8;
		constexpr size_t es = 0;
		double nan    = NAN;
		double inf    = INFINITY;
		double normal = 0;
		posit<nbits, es> pa(nan), pb(inf), pc(normal);
		std::cout << pa << " " << pb << " " << pc << std::endl;

		// showcasing the differences between posit and IEEE float
		std::cout << "NaN ==  NaN: IEEE=" << (nan == nan ? "true" : "false")    << "    Posit=" << (pa == pa ? "true" : "false") << std::endl;
		std::cout << "NaN == real: IEEE=" << (nan == normal ? "true" : "false") << "    Posit=" << (pa == pc ? "true" : "false") << std::endl;
		std::cout << "INF ==  INF: IEEE=" << (inf == inf ? "true" : "false")    << "    Posit=" << (pb == pb ? "true" : "false") << std::endl;
		std::cout << "NaN !=  NaN: IEEE=" << (nan != nan ? "true" : "false")    << "   Posit=" << (pa != pb ? "true" : "false") << std::endl;
		std::cout << "INF !=  INF: IEEE=" << (inf != inf ? "true" : "false")    << "   Posit=" << (pb != pb ? "true" : "false") << std::endl;
		std::cout << "NaN <= real: IEEE=" << (nan <= normal ? "true" : "false") << "    Posit=" << (pa <= pc ? "true" : "false") << std::endl;
		std::cout << "NaN >= real: IEEE=" << (nan >= normal ? "true" : "false") << "    Posit=" << (pa >= pc ? "true" : "false") << std::endl;
		std::cout << "INF <  real: IEEE=" << (inf <  normal ? "true" : "false") << "   Posit=" << (pa <  pc ? "true" : "false") << std::endl;
		std::cout << "INF >  real: IEEE=" << (inf  > normal ? "true" : "false") << "    Posit=" << (pa  > pc ? "true" : "false") << std::endl;
	}

	{
		nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<3, 0>>(reportTestCases), "posit<3,0>", "==");
		nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<3, 0>>(reportTestCases), "posit<3,0>", "!=");
		nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<3, 0>>(reportTestCases), "posit<3,0>", "<");
		nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<3, 0>>(reportTestCases), "posit<3,0>", ">");
		nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<3, 0>>(reportTestCases), "posit<3,0>", "<=");
		nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<3, 0>>(reportTestCases), "posit<3,0>", ">=");
	}

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
	posit<16, 1> p(0);

#if REGRESSION_LEVEL_1
	std::cout << "Logic: operator==()\n";
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<3, 0>>(reportTestCases), "posit<3,0>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<4, 0>>(reportTestCases), "posit<4,0>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<4, 1>>(reportTestCases), "posit<4,1>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<5, 0>>(reportTestCases), "posit<5,0>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<5, 1>>(reportTestCases), "posit<5,1>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<5, 2>>(reportTestCases), "posit<5,2>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<6, 0>>(reportTestCases), "posit<6,0>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<6, 1>>(reportTestCases), "posit<6,1>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<6, 2>>(reportTestCases), "posit<6,2>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<6, 3>>(reportTestCases), "posit<6,3>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<7, 0>>(reportTestCases), "posit<7,0>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<7, 1>>(reportTestCases), "posit<7,1>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<7, 2>>(reportTestCases), "posit<7,2>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<7, 3>>(reportTestCases), "posit<7,3>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<7, 4>>(reportTestCases), "posit<7,4>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<8, 0>>(reportTestCases), "posit<8,0>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<8, 1>>(reportTestCases), "posit<8,1>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<8, 2>>(reportTestCases), "posit<8,2>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<8, 3>>(reportTestCases), "posit<8,3>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<8, 4>>(reportTestCases), "posit<8,4>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<8, 5>>(reportTestCases), "posit<8,5>", "==");
	if (!(p == 0)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> == 0", "== int literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> == 0", "== int literal");
	}
	if (!(p == 0.0f)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> == 0.0", "== float literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> == 0.0", "== float literal");
	}
	if (!(p == 0.0)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> == 0.0", "== double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> == 0.0", "== double literal");
	}
#if LONG_DOUBLE_SUPPORT
	if (!(p == 0.0l)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> == 0.0", "== long double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> == 0.0", "== long double literal");
	}
#endif

	std::cout << "Logic: operator!=()\n";
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<3, 0>>(reportTestCases), "posit<3,0>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<4, 0>>(reportTestCases), "posit<4,0>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<4, 1>>(reportTestCases), "posit<4,1>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<5, 0>>(reportTestCases), "posit<5,0>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<5, 1>>(reportTestCases), "posit<5,1>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<5, 2>>(reportTestCases), "posit<5,2>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<6, 0>>(reportTestCases), "posit<6,0>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<6, 1>>(reportTestCases), "posit<6,1>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<6, 2>>(reportTestCases), "posit<6,2>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<6, 3>>(reportTestCases), "posit<6,3>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<7, 0>>(reportTestCases), "posit<7,0>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<7, 1>>(reportTestCases), "posit<7,1>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<7, 2>>(reportTestCases), "posit<7,2>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<7, 3>>(reportTestCases), "posit<7,3>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<8, 0>>(reportTestCases), "posit<8,0>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<8, 1>>(reportTestCases), "posit<8,1>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<8, 2>>(reportTestCases), "posit<8,2>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<8, 3>>(reportTestCases), "posit<8,3>", "!=");
	if (p != 0) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> != 0", "!= int literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> != 0", "!= int literal");
	}
	if (p != 0.0f) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> != 0.0", "!= float literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> != 0.0", "!= float literal");
	}
	if (p != 0.0) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> != 0.0", "!= double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> != 0.0", "!= double literal");
	}
#if LONG_DOUBLE_SUPPORT
	if (p != 0.0l) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> != 0.0", "!= long double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> != 0.0", "!= long double literal");
	}
#endif

	std::cout << "Logic: operator<()\n";
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<3, 0>>(reportTestCases), "posit<3,0>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<4, 0>>(reportTestCases), "posit<4,0>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<4, 1>>(reportTestCases), "posit<4,1>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<5, 0>>(reportTestCases), "posit<5,0>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<5, 1>>(reportTestCases), "posit<5,1>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<5, 2>>(reportTestCases), "posit<5,2>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<6, 0>>(reportTestCases), "posit<6,0>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<6, 1>>(reportTestCases), "posit<6,1>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<6, 2>>(reportTestCases), "posit<6,2>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<6, 3>>(reportTestCases), "posit<6,3>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<7, 0>>(reportTestCases), "posit<7,0>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<7, 1>>(reportTestCases), "posit<7,1>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<7, 2>>(reportTestCases), "posit<7,2>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<7, 3>>(reportTestCases), "posit<7,3>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<8, 0>>(reportTestCases), "posit<8,0>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<8, 1>>(reportTestCases), "posit<8,1>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<8, 2>>(reportTestCases), "posit<8,2>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<8, 3>>(reportTestCases), "posit<8,3>", "<");
	if (p < 0) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> < 0", "< int literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> < 0", "< int literal");
	}
	if (p < 0.0f) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> < 0.0", "< float literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> < 0.0", "< float literal");
	}
	if (p < 0.0) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> < 0.0", "< double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> < 0.0", "< double literal");
	}
#if LONG_DOUBLE_SUPPORT
	if (p < 0.0l) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> < 0.0", "< long double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> < 0.0", "< long double literal");
	}
#endif

	std::cout << "Logic: operator<=()\n";
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<3, 0>>(reportTestCases), "posit<3,0>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<4, 0>>(reportTestCases), "posit<4,0>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<4, 1>>(reportTestCases), "posit<4,1>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<5, 0>>(reportTestCases), "posit<5,0>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<5, 1>>(reportTestCases), "posit<5,1>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<5, 2>>(reportTestCases), "posit<5,2>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<6, 0>>(reportTestCases), "posit<6,0>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<6, 1>>(reportTestCases), "posit<6,1>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<6, 2>>(reportTestCases), "posit<6,2>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<6, 3>>(reportTestCases), "posit<6,3>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<7, 0>>(reportTestCases), "posit<7,0>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<7, 1>>(reportTestCases), "posit<7,1>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<7, 2>>(reportTestCases), "posit<7,2>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<7, 3>>(reportTestCases), "posit<7,3>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<8, 0>>(reportTestCases), "posit<8,0>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<8, 1>>(reportTestCases), "posit<8,1>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<8, 2>>(reportTestCases), "posit<8,2>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<8, 3>>(reportTestCases), "posit<8,3>", "<=");
	if (!(p <= 0)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> <= 0", "<= int literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> <= 0", "<= int literal");
	}
	if (!(p <= 0.0f)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> <= 0.0", "<= float literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> <= 0.0", "<= float literal");
	}
	if (!(p <= 0.0)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> <= 0.0", "<= double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> <= 0.0", "<= double literal");
	}
#if LONG_DOUBLE_SUPPORT
	if (!(p <= 0.0l)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> <= 0.0", "<= long double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> <= 0.0", "<= long double literal");
	}
#endif

	std::cout << "Logic: operator>()\n";
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<3, 0>>(reportTestCases), "posit<3,0>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<4, 0>>(reportTestCases), "posit<4,0>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<4, 1>>(reportTestCases), "posit<4,1>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<5, 0>>(reportTestCases), "posit<5,0>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<5, 1>>(reportTestCases), "posit<5,1>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<5, 2>>(reportTestCases), "posit<5,2>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<6, 0>>(reportTestCases), "posit<6,0>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<6, 1>>(reportTestCases), "posit<6,1>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<6, 2>>(reportTestCases), "posit<6,2>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<6, 3>>(reportTestCases), "posit<6,3>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<7, 0>>(reportTestCases), "posit<7,0>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<7, 1>>(reportTestCases), "posit<7,1>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<7, 2>>(reportTestCases), "posit<7,2>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<7, 3>>(reportTestCases), "posit<7,3>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<8, 0>>(reportTestCases), "posit<8,0>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<8, 1>>(reportTestCases), "posit<8,1>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<8, 2>>(reportTestCases), "posit<8,2>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<8, 3>>(reportTestCases), "posit<8,3>", ">");
	if (p > 0) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> > 0", "> int literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> > 0", "> int literal");
	}
	if (p > 0.0f) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> > 0.0", "> float literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> > 0.0", "> float literal");
	}
	if (p > 0.0) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> > 0.0", "> double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> > 0.0", "> double literal");
	}
#if LONG_DOUBLE_SUPPORT
	if (p > 0.0l) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> > 0.0", "> long double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> > 0.0", "> long double literal");
	}
#endif

	std::cout << "Logic: operator>=()\n";
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<3, 0>>(reportTestCases), "posit<3,0>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<4, 0>>(reportTestCases), "posit<4,0>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<4, 1>>(reportTestCases), "posit<4,1>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<5, 0>>(reportTestCases), "posit<5,0>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<5, 1>>(reportTestCases), "posit<5,1>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<5, 2>>(reportTestCases), "posit<5,2>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<6, 0>>(reportTestCases), "posit<6,0>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<6, 1>>(reportTestCases), "posit<6,1>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<6, 2>>(reportTestCases), "posit<6,2>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<6, 3>>(reportTestCases), "posit<6,3>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<7, 0>>(reportTestCases), "posit<7,0>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<7, 1>>(reportTestCases), "posit<7,1>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<7, 2>>(reportTestCases), "posit<7,2>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<7, 3>>(reportTestCases), "posit<7,3>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<8, 0>>(reportTestCases), "posit<8,0>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<8, 1>>(reportTestCases), "posit<8,1>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<8, 2>>(reportTestCases), "posit<8,2>", ">=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<8, 3>>(reportTestCases), "posit<8,3>", ">=");
	if (!(p >= 0)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> >= 0", ">= int literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> >= 0", ">= int literal");
	}
	if (!(p >= 0.0f)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> >= 0.0", ">= float literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> >= 0.0", ">= float literal");
	}
	if (!(p >= 0.0)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> >= 0.0", ">= double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> >= 0.0", ">= double literal");
	}
#if LONG_DOUBLE_SUPPORT
	if (!(p >= 0.0l)) {
		nrOfFailedTestCases += ReportTestResult(1, "posit<16,1> >= 0.0", ">= long double literal");
	}
	else {
		ReportTestResult(0, "posit<16,1> >= 0.0", ">= long double literal");
	}
#endif
#endif

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult((VerifyNativeComparisons<8, 0>(reportTestCases)), "posit<8,0>", "native operands");
	nrOfFailedTestCases += ReportTestResult((VerifyNativeComparisons<8, 2>(reportTestCases)), "posit<8,2>", "native operands");
	nrOfFailedTestCases += ReportTestResult((VerifyNativeComparisons<5, 1>(reportTestCases)), "posit<5,1>", "native operands");
	nrOfFailedTestCases += ReportTestResult(VerifyWideNativeComparisons(reportTestCases), "wide posits", "native operands");
#endif

#if REGRESSION_LEVEL_2
	// levels 2 and 3 were empty (#2071)
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<12, 1>>(reportTestCases), "posit<12,1>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<12, 1>>(reportTestCases), "posit<12,1>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<12, 1>>(reportTestCases), "posit<12,1>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<12, 1>>(reportTestCases), "posit<12,1>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<12, 1>>(reportTestCases), "posit<12,1>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<12, 1>>(reportTestCases), "posit<12,1>", ">=");
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<14, 2>>(reportTestCases), "posit<14,2>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<14, 2>>(reportTestCases), "posit<14,2>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<14, 2>>(reportTestCases), "posit<14,2>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<14, 2>>(reportTestCases), "posit<14,2>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<14, 2>>(reportTestCases), "posit<14,2>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<14, 2>>(reportTestCases), "posit<14,2>", ">=");
#endif

#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyLogicEqual<posit<16, 1>>(reportTestCases), "posit<16,1>", "==");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicNotEqual<posit<16, 1>>(reportTestCases), "posit<16,1>", "!=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessThan<posit<16, 1>>(reportTestCases), "posit<16,1>", "<");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicLessOrEqualThan<posit<16, 1>>(reportTestCases), "posit<16,1>", "<=");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterThan<posit<16, 1>>(reportTestCases), "posit<16,1>", ">");
	nrOfFailedTestCases += ReportTestResult(VerifyLogicGreaterOrEqualThan<posit<16, 1>>(reportTestCases), "posit<16,1>", ">=");
#endif // REGRESSION_LEVEL_4

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);

#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::posit_arithmetic_exception& err) {
	std::cerr << "Uncaught posit arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::posit_internal_exception& err) {
	std::cerr << "Uncaught posit internal exception: " << err.what() << std::endl;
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
