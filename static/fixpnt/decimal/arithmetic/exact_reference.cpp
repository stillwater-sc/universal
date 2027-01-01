// exact_reference.cpp: dfixpnt arithmetic, with dfixpnt and native operands, against an exact reference (#2370)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Every dfixpnt operation is the exact result rounded once to the last digit, to nearest with ties away
// from zero on the magnitude, then Saturate clamps to all nines and Modulo keeps the low digits; zero is
// +0. The reference forms that exact result as a rational P / Q in integer<> (binary, not decimal, so it
// shares no code with dfixpnt): a = A 10^-r, and a native v is exactly M 2^e.
//   - native operands: a + v, v + a, a - v, v - a, a * v, v * a, a / v and v / a, and the compound
//     forms, with int, long long, unsigned long long, float and double, in both modes, including
//     operands past the type's range. There were no such operators (#2370), and d += v converted v
//     first, so dfixpnt<4,1,Modulo> d += 1000 added 0.
//   - dfixpnt operands, exhaustively in small configurations of every encoding and both modes, with
//     no integer digit and no fraction digit among them, and randomly in wide ones, on both sides of
//     the 19-digit word division.
#include <universal/utility/directives.hpp>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>
#include <universal/number/dfixpnt/dfixpnt.hpp>
#include <universal/number/integer/integer.hpp>
#include <universal/verification/test_suite.hpp>

namespace {
	using namespace sw::universal;
	// wide enough for the widest reference: a product of two 60-digit values is below 2^400
	using I = integer<512, std::uint32_t, IntegerNumberType::IntegerNumber>;

	template<typename D>
	std::string digits_of(const D& d) {
		std::string s(d.sign() ? "-" : "+");
		for (unsigned i = D::ndigits; i-- > 0;) {
			if (i + 1u == D::radix) s += '.';
			s += static_cast<char>('0' + d.digit(i));
		}
		return s;
	}

	template<typename D>
	std::string tag_of() {
		const char* enc = D::encoding == DecimalEncoding::BCD ? "BCD" : (D::encoding == DecimalEncoding::BID ? "BID" : "DPD");
		return "dfixpnt<" + std::to_string(D::ndigits) + ',' + std::to_string(D::radix) + ',' + enc + (D::arithmetic ? ",Modulo>" : ",Saturate>");
	}

	I pow10I(unsigned k) {
		I p(1);
		for (unsigned i = 0; i < k; ++i) p *= I(10);
		return p;
	}

	// the dfixpnt's signed value in units of its last digit
	template<typename D>
	I scaled_of(const D& d) {
		I n(0);
		for (unsigned i = D::ndigits; i-- > 0;) n = n * I(10) + I(static_cast<long long>(d.digit(i)));
		return d.sign() ? -n : n;
	}

	// the dfixpnt with the signed scaled value n, which fits
	template<typename D>
	D from_scaled(I n) {
		D d(0);
		const bool negative = n < I(0);
		if (negative) n = -n;
		for (unsigned i = 0; !n.iszero(); ++i) {
			d.setdigit(i, static_cast<unsigned>(static_cast<unsigned long long>(n % I(10))));
			n /= I(10);
		}
		if (negative && !d.iszero()) d.setsign(true);
		return d;
	}

	// round(P / Q), ties away from zero, into D by its mode
	template<typename D>
	D reference(I P, I Q) {
		bool negative = false;
		if (P < I(0)) { P = -P; negative = !negative; }
		if (Q < I(0)) { Q = -Q; negative = !negative; }
		I q = P / Q;
		const I r = P % Q;
		if (!(r + r < Q)) q += I(1);
		const I limit = pow10I(D::ndigits);
		if (!(q < limit)) {
			if constexpr (!D::arithmetic) {
				D m(0);
				for (unsigned i = 0; i < D::ndigits; ++i) m.setdigit(i, 9);
				if (negative) m.setsign(true);
				return m;
			}
			q = q % limit;
		}
		return from_scaled<D>(negative ? -q : q);
	}

	// a native value as Vn / Vd, exactly
	struct rational { I num, den; };
	template<typename Native>
	rational rational_of(Native v) {
		if constexpr (std::is_integral_v<Native>) {
			if constexpr (std::is_signed_v<Native>) {
				const long long x = static_cast<long long>(v);
				if (x == LLONG_MIN) return { -(I(1) << 63), I(1) };
				return { I(x), I(1) };
			}
			else {
				const unsigned long long x = static_cast<unsigned long long>(v);
				I n(static_cast<long long>(x >> 1));
				n <<= 1;
				n += I(static_cast<long long>(x & 1u));
				return { n, I(1) };
			}
		}
		else {
			const double x = static_cast<double>(v);
			int e = 0;
			const double f = std::frexp(std::fabs(x), &e);
			I m(static_cast<long long>(std::ldexp(f, 53)));
			e -= 53;
			I den(1);
			if (e >= 0) m <<= e;
			else den <<= -e;
			return { x < 0 ? -m : m, den };
		}
	}

	struct failure_log {
		int fails = 0;
		bool report = false;
		void record(const std::string& what, const std::string& got, const std::string& want) {
			if (report && fails < 10) std::cerr << "FAIL: " << what << " = " << got << ", expected " << want << '\n';
			++fails;
		}
	};

	template<typename D>
	void compare(failure_log& log, const D& got, const D& want, const std::string& what) {
		if (got != want || got.sign() != want.sign()) log.record(what, digits_of(got), digits_of(want));
	}

	// a op v and v op a, and the compound forms, for one dfixpnt and one native
	template<typename D, typename Native>
	void verify_native_pair(failure_log& log, const D& a, Native v, const std::string& vtag) {
		const I A = scaled_of(a);
		const rational V = rational_of(v);
		const I P = pow10I(D::radix);
		const std::string at = digits_of(a);
		// a + v = (A Vd + Vn 10^r) / Vd in units of 10^-r
		const D sum = reference<D>(A * V.den + V.num * P, V.den);
		const D diff = reference<D>(A * V.den - V.num * P, V.den);
		const D rdiff = reference<D>(V.num * P - A * V.den, V.den);
		const D prod = reference<D>(A * V.num, V.den);
		compare(log, D(a + v), sum, tag_of<D>() + ' ' + at + " + " + vtag);
		compare(log, D(v + a), sum, tag_of<D>() + ' ' + vtag + " + " + at);
		compare(log, D(a - v), diff, tag_of<D>() + ' ' + at + " - " + vtag);
		compare(log, D(v - a), rdiff, tag_of<D>() + ' ' + vtag + " - " + at);
		compare(log, D(a * v), prod, tag_of<D>() + ' ' + at + " * " + vtag);
		compare(log, D(v * a), prod, tag_of<D>() + ' ' + vtag + " * " + at);
		D c(a);
		c += v;
		compare(log, c, sum, tag_of<D>() + ' ' + at + " += " + vtag);
		c = a;
		c -= v;
		compare(log, c, diff, tag_of<D>() + ' ' + at + " -= " + vtag);
		c = a;
		c *= v;
		compare(log, c, prod, tag_of<D>() + ' ' + at + " *= " + vtag);
		if (!V.num.iszero()) {
			const D quot = reference<D>(A * V.den, V.num);
			compare(log, D(a / v), quot, tag_of<D>() + ' ' + at + " / " + vtag);
			c = a;
			c /= v;
			compare(log, c, quot, tag_of<D>() + ' ' + at + " /= " + vtag);
		}
		else {
			// the dfixpnt rule for a zero divisor: Saturate all nines by the dividend's sign, Modulo 0
			D want(0);
			if constexpr (!D::arithmetic) { if (a.sign()) want.maxneg(); else want.maxpos(); }
			compare(log, D(a / v), want, tag_of<D>() + ' ' + at + " / " + vtag);
		}
		if (!A.iszero()) {
			const D rquot = reference<D>(V.num * P * P, V.den * A);
			compare(log, D(v / a), rquot, tag_of<D>() + ' ' + vtag + " / " + at);
		}
		else {
			D want(0);
			if constexpr (!D::arithmetic) { if (V.num < I(0)) want.maxneg(); else want.maxpos(); }
			compare(log, D(v / a), want, tag_of<D>() + ' ' + vtag + " / " + at);
		}
	}

	template<typename D>
	void verify_natives(failure_log& log, const D& a) {
		for (int v : { 0, 1, -1, 7, -13, 250, 999, 1000, -12345, INT_MAX, INT_MIN }) verify_native_pair(log, a, v, std::to_string(v));
		for (long long v : { 3LL, -4000000000LL, LLONG_MAX, LLONG_MIN }) verify_native_pair(log, a, v, std::to_string(v) + "LL");
		for (unsigned long long v : { 5ull, 18446744073709551615ull }) verify_native_pair(log, a, v, std::to_string(v) + "ull");
		const double ds[] = { 0.0, -0.0, 0.5, -0.25, 1.375, 0.1, -0.7, 0.05, 1e-5, 123.456, -999.5, 12345.678, 1e30, -3e-20,
		                      std::ldexp(1.0, -40), std::ldexp(1.0, 63), -std::ldexp(1.0, 70) + 1024.0 };
		for (double v : ds) {
			char buf[64];
			std::snprintf(buf, sizeof(buf), "%a", v);
			verify_native_pair(log, a, v, buf);
		}
		for (float v : { 0.1f, -2.5f, 3.0e20f }) {
			char buf[64];
			std::snprintf(buf, sizeof(buf), "%af", static_cast<double>(v));
			verify_native_pair(log, a, v, buf);
		}
	}

	// the dfixpnt with a random scaled value, with a random number of leading digits
	template<typename D>
	D random_dfixpnt(std::mt19937_64& rng) {
		D d(0);
		const unsigned top = 1u + static_cast<unsigned>(rng() % D::ndigits);
		for (unsigned i = 0; i < top; ++i) d.setdigit(i, static_cast<unsigned>(rng() % 10u));
		if (!d.iszero() && (rng() & 1u)) d.setsign(true);
		return d;
	}

	// every value of a small type, or random ones of a wide type, with every native operand
	template<typename D>
	int VerifyNativeOperands(bool reportTestCases, unsigned samples = 0) {
		failure_log log;
		log.report = reportTestCases;
		if (samples == 0) {
			const long long limit = static_cast<long long>(std::pow(10.0, D::ndigits));
			for (long long n = -(limit - 1); n < limit; ++n) verify_natives(log, from_scaled<D>(I(n)));
		}
		else {
			std::mt19937_64 rng(2370);
			for (unsigned k = 0; k < samples; ++k) verify_natives(log, random_dfixpnt<D>(rng));
		}
		return log.fails;
	}

	// a op b for two dfixpnt
	template<typename D>
	void verify_pair(failure_log& log, const D& a, const D& b) {
		const I A = scaled_of(a), B = scaled_of(b), P = pow10I(D::radix);
		const std::string at = digits_of(a), bt = digits_of(b);
		compare(log, D(a + b), reference<D>(A + B, I(1)), tag_of<D>() + ' ' + at + " + " + bt);
		compare(log, D(a - b), reference<D>(A - B, I(1)), tag_of<D>() + ' ' + at + " - " + bt);
		compare(log, D(a * b), reference<D>(A * B, P), tag_of<D>() + ' ' + at + " * " + bt);
		if (!B.iszero()) compare(log, D(a / b), reference<D>(A * P, B), tag_of<D>() + ' ' + at + " / " + bt);
	}

	template<typename D>
	int VerifyExhaustive(bool reportTestCases) {
		failure_log log;
		log.report = reportTestCases;
		const long long limit = static_cast<long long>(std::pow(10.0, D::ndigits));
		std::vector<D> all;
		for (long long n = -(limit - 1); n < limit; ++n) all.push_back(from_scaled<D>(I(n)));
		for (const D& a : all)
			for (const D& b : all) verify_pair(log, a, b);
		return log.fails;
	}

	template<typename D>
	int VerifyRandom(bool reportTestCases, unsigned samples) {
		failure_log log;
		log.report = reportTestCases;
		std::mt19937_64 rng(2371);
		for (unsigned k = 0; k < samples; ++k) verify_pair(log, random_dfixpnt<D>(rng), random_dfixpnt<D>(rng));
		return log.fails;
	}

	// infinities and NaN: NaN, and an infinity in Modulo, convert first (0, and all nines); an
	// infinity in Saturate is the IEEE result saturated
	int VerifyNonFinite(bool reportTestCases) {
		failure_log log;
		log.report = reportTestCases;
		using S = dfixpnt<4, 2, DecimalEncoding::BCD, Saturate>;
		using M = dfixpnt<4, 2, DecimalEncoding::BCD, Modulo>;
		const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
		S smax, smin, s(1.5);
		smax.maxpos();
		smin.maxneg();
		compare(log, S(s + inf), smax, "S 1.5 + inf");
		compare(log, S(s - inf), smin, "S 1.5 - inf");
		compare(log, S(inf - s), smax, "S inf - 1.5");
		compare(log, S(-s * inf), smin, "S -1.5 * inf");
		compare(log, S(S(0) * inf), S(0), "S 0 * inf");
		compare(log, S(s / inf), S(0), "S 1.5 / inf");
		compare(log, S(-inf / s), smin, "S -inf / 1.5");
		compare(log, S(inf / S(0)), smax, "S inf / 0");
		compare(log, S(s + nan), s, "S 1.5 + NaN");
		compare(log, S(s * nan), S(0), "S 1.5 * NaN");
		M m(1.5), mmax;
		mmax.maxpos();
		compare(log, M(m + nan), m, "M 1.5 + NaN");
		compare(log, M(m * inf), M(m * mmax), "M 1.5 * inf");
		compare(log, M(m - inf), M(m - mmax), "M 1.5 - inf");
		// an unscoped enum operand is its int value, and a long double one is exact (CodeRabbit on #2370)
		{
			enum Step { two = 2 };
			using D = dfixpnt<8, 3>;
			compare(log, D(D(1.25) + two), D(3.25), "dfixpnt<8,3>(1.25) + enum 2");
			compare(log, D(two * D(1.25)), D(2.5), "enum 2 * dfixpnt<8,3>(1.25)");
			D e(1.0);
			e /= two;
			compare(log, e, D(0.5), "dfixpnt<8,3>(1) /= enum 2");
			compare(log, D(D(1.25) + 0.5L), D(1.75), "dfixpnt<8,3>(1.25) + 0.5L");
			// a wide underlying type keeps its value: it went through int
			enum Offset : unsigned long long { large = (1ull << 40) + 7u };
			using W = dfixpnt<16, 0>;
			compare(log, W(W(1) + large), W(1099511627784ll), "dfixpnt<16,0>(1) + enum 2^40 + 7");
			compare(log, W(large - W(8)), W(1099511627775ll), "enum 2^40 + 7 - dfixpnt<16,0>(8)");
			compare(log, D(D(1.25) * std::numeric_limits<long double>::infinity()), D(D(1.25) * inf), "dfixpnt<8,3>(1.25) * inf L");
		}
		// the issue's examples
		using D = dfixpnt<8, 3>;
		D d(1.5);
		compare(log, D(d + 1), D(2.5), "dfixpnt<8,3>(1.5) + 1");
		compare(log, D(d * 2.0), D(3.0), "dfixpnt<8,3>(1.5) * 2.0");
		compare(log, D(2 * d), D(3.0), "2 * dfixpnt<8,3>(1.5)");
		return log.fails;
	}

}  // namespace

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

	std::string test_suite  = "dfixpnt arithmetic against an exact reference (#2370)";
	std::string test_tag    = "exact reference";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	constexpr DecimalEncoding BCD = DecimalEncoding::BCD, BID = DecimalEncoding::BID, DPD = DecimalEncoding::DPD;

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyNonFinite(reportTestCases), "non-finite native operands", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyNonFinite(reportTestCases), "non-finite native operands", test_tag);
	// native operands: every value of small types, random values of wide ones
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<2, 1, BCD, Modulo>>(reportTestCases)), "native <2,1,BCD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<2, 1, BCD, Saturate>>(reportTestCases)), "native <2,1,BCD,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<2, 0, BID, Saturate>>(reportTestCases)), "native <2,0,BID,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<2, 2, DPD, Modulo>>(reportTestCases)), "native <2,2,DPD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<8, 3, BCD, Modulo>>(reportTestCases, 100)), "native <8,3,BCD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<19, 10, BID, Saturate>>(reportTestCases, 100)), "native <19,10,BID,Saturate>", test_tag);
	// dfixpnt operands: every pair of small types, of every encoding and both modes
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<2, 1, BCD, Modulo>>(reportTestCases)), "exhaustive <2,1,BCD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<2, 1, BCD, Saturate>>(reportTestCases)), "exhaustive <2,1,BCD,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<2, 1, BID, Modulo>>(reportTestCases)), "exhaustive <2,1,BID,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<2, 1, DPD, Saturate>>(reportTestCases)), "exhaustive <2,1,DPD,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<2, 0, BCD, Saturate>>(reportTestCases)), "exhaustive <2,0,BCD,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<2, 0, BID, Modulo>>(reportTestCases)), "exhaustive <2,0,BID,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<2, 2, BCD, Modulo>>(reportTestCases)), "exhaustive <2,2,BCD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<2, 2, DPD, Saturate>>(reportTestCases)), "exhaustive <2,2,DPD,Saturate>", test_tag);
	// wide: either side of the 19-digit word division, and past it
	nrOfFailedTestCases += ReportTestResult((VerifyRandom<dfixpnt<10, 8, BCD, Saturate>>(reportTestCases, 3000)), "random <10,8,BCD,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRandom<dfixpnt<11, 8, BID, Modulo>>(reportTestCases, 3000)), "random <11,8,BID,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRandom<dfixpnt<18, 0, BCD, Modulo>>(reportTestCases, 3000)), "random <18,0,BCD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRandom<dfixpnt<40, 20, BCD, Modulo>>(reportTestCases, 2000)), "random <40,20,BCD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRandom<dfixpnt<40, 20, DPD, Saturate>>(reportTestCases, 2000)), "random <40,20,DPD,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRandom<dfixpnt<40, 40, DPD, Saturate>>(reportTestCases, 1000)), "random <40,40,DPD,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRandom<dfixpnt<40, 0, BCD, Saturate>>(reportTestCases, 1000)), "random <40,0,BCD,Saturate>", test_tag);
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<3, 1, BCD, Modulo>>(reportTestCases)), "native <3,1,BCD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<3, 3, BID, Saturate>>(reportTestCases)), "native <3,3,BID,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<3, 1, BCD, Saturate>>(reportTestCases)), "exhaustive <3,1,BCD,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<3, 2, BID, Modulo>>(reportTestCases)), "exhaustive <3,2,BID,Modulo>", test_tag);
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult((VerifyExhaustive<dfixpnt<3, 0, DPD, Modulo>>(reportTestCases)), "exhaustive <3,0,DPD,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRandom<dfixpnt<60, 30, BCD, Saturate>>(reportTestCases, 5000)), "random <60,30,BCD,Saturate>", test_tag);
#endif

#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult((VerifyNativeOperands<dfixpnt<40, 20, BCD, Saturate>>(reportTestCases, 2000)), "native <40,20,BCD,Saturate>", test_tag);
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
