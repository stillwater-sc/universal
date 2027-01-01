// beyond_double.cpp: fixpnt math functions past double's range, poles, the exact integer power, rsqrt
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The fixpnt functions compute through double (#2015). #2369 fixed where that lost the value:
// - past double's range (a fixpnt with more than 1024 integer or 1022 fraction bits) log, log2,
//   log10, log1p, pow, expm1, sinh, cosh and hypot saturated or vanished: log2(2^1050) was maxpos;
//   below 2^-1022 sin, tan, expm1 and log1p were 0;
// - pow(x, int) went through std::pow: fixpnt<96,0>(3)^40 lost its low bits;
// - rsqrt rounded twice (13 of the 127 positive fixpnt<8,4> values were off), and a negative
//   argument threw divide-by-zero;
// - cot(x) was tan(pi/2 - x), which lost pi/2 for a large x;
// - poles (log(0), pow(0, -1), csc(0), atanh(1)) were 0 in Modulo, the value of log(1) for log(0).
// The references below do not use the expressions under test: exact values, long double where its
// range holds the value, and exact products in a wider fixpnt.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <limits>

#define FIXPNT_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// a long double that holds 2^1100 and 2^-1200: x87 and binary128, not double or double-double
#if LONG_DOUBLE_SUPPORT
	constexpr bool wide_long_double = std::numeric_limits<long double>::max_exponent > 1200 &&
	                                  std::numeric_limits<long double>::min_exponent < -1300;
#else
	constexpr bool wide_long_double = false;
#endif

	template<typename T>
	T pow2(int k) {
		T x(0);
		x.setbit(static_cast<unsigned>(k + static_cast<int>(T::rbits)));
		return x;
	}

	// |a - b| <= max(lsb, |b| 2^-bits): the functions are correct to double's precision, not correctly rounded
	// in two more bits, where a - b and the magnitudes cannot wrap: in Modulo a - b could be maxneg, whose
	// negation is maxneg again, and a result of the wrong sign passed (CodeRabbit on #2372)
	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	bool agree(const fixpnt<nbits, rbits, arithmetic, bt>& a, const fixpnt<nbits, rbits, arithmetic, bt>& b, int bits) {
		using W = fixpnt<nbits + 2, rbits, arithmetic, bt>;
		const W wa(a), wb(b);
		const W d = wa - wb;
		const W ad = d.isneg() ? -d : d;
		W tol = wb.isneg() ? -wb : wb;
		tol >>= bits;             // |b| 2^-bits, rounded down
		W lsb;
		lsb.setbits(1u);
		return ad <= tol || ad <= lsb;   // the magnitudes, not their msb positions (CodeRabbit on #2369)
	}

	template<typename T>
	T from_long_double(long double v) {
#if LONG_DOUBLE_SUPPORT
		return T(v);
#else
		return T(static_cast<double>(v));
#endif
	}

	int VerifyBeyondDouble(bool reportTestCases) {
		int fails = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << what << '\n';
			}
		};
		using B = fixpnt<1200, 20, Saturate, uint32_t>;   // to 2^1179
		const B x1050 = pow2<B>(1050);
		check(log2(x1050) == B(1050), "log2(2^1050) == 1050");
		check(log2(x1050 * 3) == B(1050) + B(1.584962500721156), "log2(3 2^1050)");   // log2(3), 20 bits
		check(log(x1050) == B(727.8045395879426), "log(2^1050)");
		check(log10(x1050) == B(316.08149544718026), "log10(2^1050)");
		check(log1p(x1050) == log(x1050), "log1p(2^1050) == log(2^1050)");
		check(pow(B(2), 1050) == x1050, "pow(2, 1050) == 2^1050");
		check(pow(B(2), B(1050)) == x1050, "pow(2, B(1050)) == 2^1050");
		check(pow(B(2), 1050.0) == x1050, "pow(2, 1050.0) == 2^1050");
		check(pow(B(-2), 1051) == -pow2<B>(1051), "pow(-2, 1051) == -2^1051");
		check(hypot(x1050, B(1)) == x1050, "hypot(2^1050, 1) == 2^1050");
		check(hypot(x1050 * 3, x1050 * 4) == x1050 * 5, "hypot(3 2^1050, 4 2^1050) == 5 2^1050");
		const B e800 = exp(B(800));
		check(expm1(B(800)) == e800 - B(1), "expm1(800) == exp(800) - 1");
		check(sinh(B(800)) == cosh(B(800)), "sinh(800) == cosh(800)");
		check(sinh(B(-800)) == -cosh(B(800)), "sinh(-800) == -cosh(800)");
		if constexpr (wide_long_double) {
			// through double (#2262): y = 800 log2(e) ~= 1154 carries ulp(y) = 2^-42 absolute error, which
			// 2^y turns into relative error, so 40 bits, not 53; measured 43 bits
			check(agree(e800, from_long_double<B>(std::exp(800.0L)), 40), "exp(800) to 40 bits");
			check(agree(sinh(B(800)), from_long_double<B>(std::exp(800.0L) / 2), 40), "sinh(800) to 40 bits");
			check(agree(asinh(x1050), from_long_double<B>(std::asinh(std::ldexp(1.0L, 1050))), 40), "asinh(2^1050)");
			check(agree(acosh(x1050), from_long_double<B>(std::acosh(std::ldexp(1.0L, 1050))), 40), "acosh(2^1050)");
		}

		// below 2^-1022: x itself for the odd functions, the log of a power of two exactly
		using Tn = fixpnt<1200, 1150, Saturate, uint32_t>;   // to 2^-1150
		const Tn t = pow2<Tn>(-1150), t3 = pow2<Tn>(-1149) * 3;
		check(log2(t) == Tn(-1150), "log2(2^-1150) == -1150");
		check(agree(log(t), Tn(-797.1192576439371), 40), "log(2^-1150)");
		for (const Tn& v : { t, t3, -t3 }) {
			check(sin(v) == v, "sin(tiny) == tiny");
			check(tan(v) == v, "tan(tiny) == tiny");
			check(asin(v) == v, "asin(tiny) == tiny");
			check(atan(v) == v, "atan(tiny) == tiny");
			check(sinh(v) == v, "sinh(tiny) == tiny");
			check(tanh(v) == v, "tanh(tiny) == tiny");
			check(asinh(v) == v, "asinh(tiny) == tiny");
			check(atanh(v) == v, "atanh(tiny) == tiny");
			check(expm1(v) == v, "expm1(tiny) == tiny");
			check(log1p(v) == v, "log1p(tiny) == tiny");
		}
		// erf(x) = 2x / sqrt(pi) below 2^-1022: 7 lsb times 1.1284 is 7.899, 8 lsb
		check(erf(pow2<Tn>(-1150) * 7) == pow2<Tn>(-1147), "erf(7 lsb) == 8 lsb");

		// CodeRabbit on #2369: each case failed before its fix
		errno = 0;
		check(acosh(t).iszero() && errno == EDOM, "acosh(2^-1150): below 1, EDOM and 0");
		errno = 0;
		check(pow(-t, 0.5).iszero() && errno == EDOM, "pow(-2^-1150, 0.5): EDOM and 0");
		// the discarded bit 936 is sticky: 2^1000 (1 + 2^-53 + 2^-64) rounds up to 53 bits
		using H = fixpnt<1100, 0, Saturate, uint32_t>;
		const H h = pow2<H>(1000) + pow2<H>(947) + pow2<H>(936);
		check(hypot(h, H(0)) == pow2<H>(1000) + pow2<H>(948), "hypot(2^1000 + 2^947 + 2^936, 0) == 2^1000 + 2^948");
		// 1 -+ 2^-60 is 1 in double: the distance to the pole is kept in fixed point
		using Q = fixpnt<128, 64, Modulo, uint32_t>;
		const Q e60 = pow2<Q>(-60);
		// agree() itself: a result maxneg away, of the wrong sign, wrapped to agree in Modulo
		check(!agree(Q(21) + Q(SpecificValue::maxneg), Q(21), 40), "agree(21 + maxneg, 21) is false");
		errno = 0;
		check(agree(atanh(Q(1) - e60), Q(21.140989007078332), 40) && errno == 0, "atanh(1 - 2^-60) ~= 21.14");
		check(agree(atanh(e60 - Q(1)), Q(-21.140989007078332), 40) && errno == 0, "atanh(-1 + 2^-60) ~= -21.14");
		check(agree(log1p(e60 - Q(1)), Q(-41.58883083359672), 40) && errno == 0, "log1p(-1 + 2^-60) == -60 ln 2");
		check(atanh(Q(1) + e60).iszero() && errno == EDOM, "atanh(1 + 2^-60): EDOM and 0");
		errno = 0;
		check(log1p(-Q(1) - e60).iszero() && errno == EDOM, "log1p(-1 - 2^-60): EDOM and 0");
		errno = 0;
		// a nonzero x below 2^-1022 is not a pole of cot or csc: 1/x fits fixpnt<2400,1200>
		using R = fixpnt<2400, 1200, Saturate, uint32_t>;
		const R r1100 = pow2<R>(-1100);
		check(cot(r1100) == pow2<R>(1100) && errno == 0, "cot(2^-1100) == 2^1100, no ERANGE");
		check(csc(-r1100) == -pow2<R>(1100) && errno == 0, "csc(-2^-1100) == -2^1100, no ERANGE");
		// hypot does not report the underflow of a negligible operand
		using G = fixpnt<2200, 1100, Saturate, uint32_t>;
		check(hypot(pow2<G>(1000), pow2<G>(-1000)) == pow2<G>(1000) && errno == 0, "hypot(2^1000, 2^-1000) == 2^1000, no ERANGE");
		return fails;
	}

	// poles: errno = ERANGE and maxpos or maxneg in both modes; domain errors: errno = EDOM and 0
	template<typename T>
	int VerifyPoles(bool reportTestCases) {
		int fails = 0;
		auto check = [&](const T& r, const T& expected, int err, const char* what) {
			if (!(r == expected) || errno != err) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << type_tag(r) << ' ' << what << " = " << r << ", errno " << errno << '\n';
			}
			errno = 0;
		};
		const T maxpos(SpecificValue::maxpos), maxneg(SpecificValue::maxneg), zero(0);
		errno = 0;
		check(log(zero), maxneg, ERANGE, "log(0)");
		check(log2(zero), maxneg, ERANGE, "log2(0)");
		check(log10(zero), maxneg, ERANGE, "log10(0)");
		check(log1p(T(-1)), maxneg, ERANGE, "log1p(-1)");
		check(pow(zero, -1), maxpos, ERANGE, "pow(0, -1)");
		check(pow(zero, -1.0), maxpos, ERANGE, "pow(0, -1.0)");
		check(csc(zero), maxpos, ERANGE, "csc(0)");
		check(cot(zero), maxpos, ERANGE, "cot(0)");
		check(atanh(T(1)), maxpos, ERANGE, "atanh(1)");
		check(atanh(T(-1)), maxneg, ERANGE, "atanh(-1)");
		check(rsqrt(zero), maxpos, ERANGE, "rsqrt(0)");
		check(log(T(-2)), zero, EDOM, "log(-2)");
		check(atanh(T(2)), zero, EDOM, "atanh(2)");
		check(rsqrt(T(-4)), zero, EDOM, "rsqrt(-4)");
		check(pow(T(-2), 0.5), zero, EDOM, "pow(-2, 0.5)");
		return fails;
	}

	// pow(x, n) against the exact power: x^|n| by exact products in a fixpnt with |n| rbits fraction
	// bits, rounded once by the size adapter; x^-n as 1 / x^n in a fixpnt with 200 more fraction bits
	template<typename T, int maxN>
	int VerifyIntegerPower(bool reportTestCases) {
		constexpr unsigned nbits = T::nbits, rbits = T::rbits;
		using E = fixpnt<nbits * maxN + 2, rbits * maxN, T::arithmetic, typename T::BlockType>;
		using Q = fixpnt<nbits * maxN + rbits * maxN + 402, rbits * maxN + 200, T::arithmetic, typename T::BlockType>;
		int fails = 0;
		for (unsigned i = 0; i < (1u << nbits); ++i) {
			T x;
			x.setbits(i);
			E ex;
			ex = x;
			E p(1);
			for (int n = 1; n <= maxN; ++n) {
				p *= ex;   // exact: rbits n fraction bits, nbits n integer bits
				T expected;
				expected = p;
				const T r = pow(x, n);
				if (!(r == expected)) {
					++fails;
					if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << " pow(" << x << ", " << n << ") = " << r << ", expected " << expected << '\n';
				}
				if (x.iszero()) continue;
				Q q(1), qp;
				qp = p;
				q /= qp;
				T rexpected;
				rexpected = q;
				const T rr = pow(x, -n);
				if (!(rr == rexpected)) {
					++fails;
					if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << " pow(" << x << ", " << -n << ") = " << rr << ", expected " << rexpected << '\n';
				}
			}
			if (!(pow(x, 0) == T(1))) ++fails;
			if (reportTestCases && fails > 20) return fails;
		}
		return fails;
	}

	int VerifyIntegerPowerWide(bool reportTestCases) {
		int fails = 0;
		using I = fixpnt<96, 0, Saturate, uint32_t>;
		I p(1);
		for (int n = 1; n <= 40; ++n) {
			p *= I(3);   // exact: 3^40 < 2^64
			if (!(pow(I(3), n) == p)) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL pow(3, " << n << ") = " << pow(I(3), n) << ", expected " << p << '\n';
			}
		}
		// 12157665459056928801, not the 12157665459056928768 of std::pow
		if (!(pow(I(3), 40) == I(12157665459056928801ull))) ++fails;
		// INT_MIN exponent: |n| does not overflow; 1^n is 1, and 2^INT_MIN underflows to 0
		if (!(pow(I(1), std::numeric_limits<int>::min()) == I(1))) ++fails;
		if (!pow(I(2), std::numeric_limits<int>::min()).iszero()) ++fails;
		if (!(pow(I(-1), std::numeric_limits<int>::min()) == I(1))) ++fails;
		if (!(pow(I(2), 100) == I(SpecificValue::maxpos))) ++fails;   // saturates
		// an integer y in the fixpnt and double forms is the integer power: 13^15 mod 32 is 5, the low
		// bits of the double 13^15 are 8
		using M5 = fixpnt<5, 0, Modulo, uint8_t>;
		if (!(pow(M5(13), M5(15)) == M5(5))) ++fails;
		if (!(pow(M5(13), 15.0) == M5(5))) ++fails;
		// an integer x is exact for every n: 3^1000001 mod 32 = 3, 13^(2^31 - 1) mod 32 = 5, and in
		// fixpnt<8,3,Modulo>, whose integer part wraps mod 32, 3^1001 is 3
		if (!(pow(M5(3), 1000001) == M5(3))) ++fails;
		if (!(pow(M5(13), 2147483647) == M5(5))) ++fails;
		if (!(pow(M5(-13), 2147483647) == M5(-5))) ++fails;
		if (!(pow(fixpnt<8, 3, Modulo, uint8_t>(3), 1001) == fixpnt<8, 3, Modulo, uint8_t>(3))) ++fails;
		if (!(pow(I(3), I(40)) == I(12157665459056928801ull))) ++fails;
		using M = fixpnt<96, 0, Modulo, uint32_t>;
		if (!(pow(M(3), 100) == [] { M m(1); for (int i = 0; i < 100; ++i) m *= M(3); return m; }())) ++fails;   // the wrap
		return fails;
	}

	// rsqrt against long double's 1 / sqrt, rounded once by the conversion: every positive value
	template<typename T>
	int VerifyRsqrt(bool reportTestCases) {
		int fails = 0;
		for (unsigned i = 1; i < (1u << (T::nbits - 1)); ++i) {
			T x;
			x.setbits(i);
#if LONG_DOUBLE_SUPPORT
			const T expected(1.0L / std::sqrt(static_cast<long double>(x)));
#else
			const T expected(1.0 / std::sqrt(double(x)));
#endif
			const T r = rsqrt(x);
			if (!(r == expected)) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << " rsqrt(" << x << ") = " << r << ", expected " << expected << '\n';
			}
		}
		return fails;
	}

	// cot is 1 / tan; and the functions no test called before (#2369)
	int VerifyTrigAndRest(bool reportTestCases) {
		int fails = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << what << '\n';
			}
		};
		using L = fixpnt<96, 32, Saturate, uint32_t>;
		const L big = pow2<L>(60);
		// references from mpmath at 60 digits: a long double tanl is no reference, Apple's x87 tanl
		// reduces 2^60 inexactly (macOS x64 CI)
		check(agree(cot(big), L(0.67031434022224663), 28), "cot(2^60) ~= 0.670314340222246634");
		check(agree(cot(L(123456789012345ll)), L(-1.3380030254671651), 28), "cot(123456789012345) ~= -1.338003025467165");
		check(cot(big) > L(0.67) && cot(big) < L(0.671), "cot(2^60) in (0.67, 0.671)");
		using S = fixpnt<16, 8, Saturate, uint16_t>;
		check(erfc(S(0)) == S(1), "erfc(0) == 1");
		check(erfc(S(1)) == S(0.15729920705028513), "erfc(1)");
		check(sec(S(0)) == S(1), "sec(0) == 1");
		check(sec(S(1)) == S(1.8508157176809257), "sec(1)");
		check(csc(S(1)) == S(1.1883951057781212), "csc(1)");
		check(hypotf(S(3), S(4)) == S(5), "hypotf(3, 4) == 5");
#if LONG_DOUBLE_SUPPORT
		check(hypotl(S(5), S(12)) == S(13), "hypotl(5, 12) == 13");
#endif
		check(pow(S(2), 0.5) == S(1.4142135623730951), "pow(2, 0.5)");
		// a negative x to an odd y past INT_MAX, whose double power underflows to a zero: the sign is x's
		using P = fixpnt<1700, 1600, Saturate, uint32_t>;
		const P xm = P(-1) + pow2<P>(-21);
		const P pm = pow(xm, 2147483649.0);
		check(pm.isneg() && !pm.iszero() && pm == -pow(-xm, 2147483649.0), "pow(-1 + 2^-21, 2147483649) ~= -2^-1477");
		// an infinite y is even: pow(-2, inf) = +inf saturates to maxpos, not maxneg
		check(pow(S(-2), std::numeric_limits<double>::infinity()) == S(SpecificValue::maxpos), "pow(-2, inf) == maxpos");
		// x past double's range with a result inside it is rounded on the grid: sqrt(2) is 1.5 in fixpnt<1100,1>
		using T = fixpnt<1100, 1, Saturate, uint32_t>;
		T xb(0);
		xb.setbit(1025);   // 2^1024
		check(pow(xb, 1.0 / 2048.0) == T(1.5), "pow(2^1024, 2^-11) == 1.5 in fixpnt<1100,1>");
		check(pow(-xb, 1.0) == -xb, "pow(-2^1024, 1) == -2^1024");
		// y = INT_MIN is an integer power: (1 + 2^-60)^-2^31 ~= 1 - 2^-29, not 1 through double
		using Q = fixpnt<128, 64, Saturate, uint32_t>;
		const Q xq = Q(1) + pow2<Q>(-60);
		check(pow(xq, -2147483648.0) == pow(xq, std::numeric_limits<int>::min()) && pow(xq, -2147483648.0) < Q(1), "pow(1 + 2^-60, -2^31) is the integer power");
		check(!isdenorm(S(0.00390625)), "isdenorm(minpos) is false: fixpnt has no subnormals");
		return fails;
	}

}} // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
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

	std::string test_suite  = "fixpnt math past double's range, poles, pow(x, int), rsqrt";
	std::string test_tag    = "beyond double";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += VerifyBeyondDouble(true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyBeyondDouble(reportTestCases), "fixpnt<1200,*>", "past double's range");
	nrOfFailedTestCases += ReportTestResult(VerifyPoles<fixpnt<8, 4, Saturate, uint8_t>>(reportTestCases), "fixpnt<8,4,Saturate>", "poles");
	nrOfFailedTestCases += ReportTestResult(VerifyPoles<fixpnt<8, 4, Modulo,   uint8_t>>(reportTestCases), "fixpnt<8,4,Modulo>", "poles");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower<fixpnt<8, 4, Saturate, uint8_t>, 5>(reportTestCases), "fixpnt<8,4,Saturate>", "pow(x, int)");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower<fixpnt<8, 4, Modulo,   uint8_t>, 5>(reportTestCases), "fixpnt<8,4,Modulo>", "pow(x, int)");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower<fixpnt<6, 6, Saturate, uint8_t>, 4>(reportTestCases), "fixpnt<6,6,Saturate>", "pow(x, int)");
	// the Modulo wrap: every exponent of the type, exact past double (13^15) and past long double
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower<fixpnt<5, 0, Modulo,   uint8_t>, 15>(reportTestCases), "fixpnt<5,0,Modulo>", "pow(x, int)");
	// a non-integer x is exact while x^n has at most 2 nbits + 192 = 208 bits: 8 bits times 24
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower<fixpnt<8, 1, Modulo,   uint8_t>, 24>(reportTestCases), "fixpnt<8,1,Modulo>", "pow(x, int)");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower<fixpnt<8, 0, Modulo,   uint8_t>, 40>(reportTestCases), "fixpnt<8,0,Modulo>", "pow(x, int)");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPowerWide(reportTestCases), "fixpnt<96,0>", "pow(x, int)");
	nrOfFailedTestCases += ReportTestResult(VerifyRsqrt<fixpnt<8, 4, Saturate, uint8_t>>(reportTestCases), "fixpnt<8,4,Saturate>", "rsqrt");
	nrOfFailedTestCases += ReportTestResult(VerifyRsqrt<fixpnt<8, 4, Modulo,   uint8_t>>(reportTestCases), "fixpnt<8,4,Modulo>", "rsqrt");
	nrOfFailedTestCases += ReportTestResult(VerifyRsqrt<fixpnt<12, 10, Saturate, uint16_t>>(reportTestCases), "fixpnt<12,10,Saturate>", "rsqrt");
	nrOfFailedTestCases += ReportTestResult(VerifyRsqrt<fixpnt<10, 0, Saturate, uint8_t>>(reportTestCases), "fixpnt<10,0,Saturate>", "rsqrt");
	nrOfFailedTestCases += ReportTestResult(VerifyTrigAndRest(reportTestCases), "fixpnt", "cot, erfc, sec, csc, hypotf, hypotl, pow(x, double)");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower<fixpnt<10, 5, Saturate, uint8_t>, 6>(reportTestCases), "fixpnt<10,5,Saturate>", "pow(x, int)");
	nrOfFailedTestCases += ReportTestResult(VerifyRsqrt<fixpnt<16, 8, Saturate, uint16_t>>(reportTestCases), "fixpnt<16,8,Saturate>", "rsqrt");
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
catch (const sw::universal::fixpnt_arithmetic_exception& err) {
	std::cerr << "Uncaught fixpnt arithmetic exception: " << err.what() << std::endl;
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
