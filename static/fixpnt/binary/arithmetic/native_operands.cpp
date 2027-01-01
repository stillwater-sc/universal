// native_operands.cpp: fixpnt arithmetic with a native integer or floating-point operand
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// a op v and v op a, for a native v, compute with v exactly and round once (#2369). They converted v
// to the fixpnt first, so an operand outside its range saturated or wrapped before the operation:
// fixpnt<8,4,Saturate>(-4) + 10 gave 3.9375, not 6, and fixpnt<8,4,Modulo>(1) / 16 threw
// divide-by-zero, as 16 wraps to 0.
//
// The reference is independent of the operators under test: both operands go exactly into a
// fixpnt<2230 + nbits,1152>, which holds every double and every 64-bit integer, the operation runs in that
// fixpnt's own arithmetic (exact for + - * %, and for / exact to far below the target's last bit),
// and the size adapter rounds the result once to the target and clamps or wraps it.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <climits>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

// no throw on a zero divisor: the test compares the results of x / 0 and x % 0 too
#define FIXPNT_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// the reference: exact in a fixpnt<2230 + nbits, 1152>, then one rounding by the size adapter; the operands are
	// converted once for all ten operations, the conversions at this width are most of the test's time
	// 1152 fraction bits hold every double and float; the integer bits hold a double times 2^nbits, the
	// shifted terms of the product below, and a fixpnt over the smallest double, 2^(ibits + 1074), with
	// a margin: a fixed 1152 saturated the product terms of fixpnt<200,100> (CodeRabbit on #2372)
	template<typename T>
	using reference_t = fixpnt<1152u + 1078u + T::nbits, 1152, T::arithmetic, typename T::BlockType>;

	// the exact product a * v as shifts and adds over the bits of a: a full 2304-bit multiply takes about
	// 1 ms under the sanitizers, and timed the test out (#2372). a is two's complement, its top bit
	// weighs -2^(nbits-1); each shift stays inside the reference, see reference_t
	template<typename T>
	reference_t<T> exact_product(const T& a, const reference_t<T>& wv) {
		using W = reference_t<T>;
		W acc(0);
		for (unsigned i = 0; i < T::nbits; ++i) {
			if (!a.test(i)) continue;
			W term(wv);
			term <<= static_cast<int>(i);
			if (i == T::nbits - 1) acc -= term; else acc += term;
		}
		acc >>= static_cast<int>(T::rbits);
		return acc;
	}

	template<char op, bool nativeLeft, typename T>
	T reference(const T& a, const reference_t<T>& wa, const reference_t<T>& wv) {
		using W = reference_t<T>;
		const W& l = nativeLeft ? wv : wa;
		const W& r = nativeLeft ? wa : wv;
		W w;
		if constexpr (op == '+') w = l + r;
		else if constexpr (op == '-') w = l - r;
		else if constexpr (op == '*') w = exact_product(a, wv);   // commutative
		else if constexpr (op == '/') w = l / r;
		else w = l % r;
		T t;
		t = w;
		return t;
	}

	template<char op, bool nativeLeft, typename T, typename Native>
	T compute(const T& a, Native v) {
		if constexpr (nativeLeft) {
			if constexpr (op == '+') return v + a;
			else if constexpr (op == '-') return v - a;
			else if constexpr (op == '*') return v * a;
			else if constexpr (op == '/') return v / a;
			else return v % a;
		}
		else {
			if constexpr (op == '+') return a + v;
			else if constexpr (op == '-') return a - v;
			else if constexpr (op == '*') return a * v;
			else if constexpr (op == '/') return a / v;
			else return a % v;
		}
	}

	template<char op, bool nativeLeft, typename T, typename Native>
	int VerifyOne(const T& a, Native v, const reference_t<T>& wa, const reference_t<T>& wv, bool reportTestCases) {
		const T c = compute<op, nativeLeft>(a, v);
		const T ref = reference<op, nativeLeft, T>(a, wa, wv);
		if (c == ref) return 0;
		if (reportTestCases) {
			std::cerr << "FAIL " << type_tag(a) << ' ';
			if (nativeLeft) std::cerr << std::setprecision(17) << v << ' ' << op << ' ' << a;
			else std::cerr << a << ' ' << op << ' ' << std::setprecision(17) << v;
			std::cerr << " = " << c << " (" << to_binary(c) << "), expected " << ref << " (" << to_binary(ref) << ")\n";
		}
		return 1;
	}

	template<typename T, typename Native>
	int VerifyAllOps(const T& a, Native v, bool reportTestCases) {
		using W = reference_t<T>;
		W wa;
		wa = a;
		const W wv(v);
		int fails = 0;
		fails += VerifyOne<'+', false>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'-', false>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'*', false>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'/', false>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'%', false>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'+', true>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'-', true>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'*', true>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'/', true>(a, v, wa, wv, reportTestCases);
		fails += VerifyOne<'%', true>(a, v, wa, wv, reportTestCases);
		return fails;
	}

	// the double operands: zero, below half the lsb, the half-lsb ties, in range, just past the range,
	// far past it, and values double holds but the fixpnt does not
	template<typename T>
	std::vector<double> DoubleOperands() {
		constexpr int rbits = static_cast<int>(T::rbits);
		constexpr int ib = static_cast<int>(T::nbits) - rbits;
		const double lsb = std::ldexp(1.0, -rbits);
		std::vector<double> v = {
			0.0, 1.0, -1.0, 0.1, -0.3, 2.75, -2.75, 10.0, 12.0, 16.0, -16.0, 100.0, 1.0e3, -1.0e4,
			lsb, -lsb, lsb / 2.0, -lsb / 2.0, 3.0 * lsb / 2.0, lsb / 2.0 + std::ldexp(1.0, -rbits - 40), lsb / 4.0, lsb / 3.0,
			std::ldexp(1.0, ib - 1), -std::ldexp(1.0, ib - 1), std::ldexp(1.0, ib), std::ldexp(1.0, ib) + 0.5, std::ldexp(3.0, ib + 2),
			1.0e20, -1.0e20, 1.0e300, -1.0e300, std::numeric_limits<double>::max(),
			1.0e-300, -1.0e-300, std::numeric_limits<double>::denorm_min(), 3.0 * std::numeric_limits<double>::denorm_min(),
			std::ldexp(1.0, 60) + 1.0e3, 0.6875, 1.0 / 3.0
		};
		return v;
	}

	template<typename T>
	std::vector<long long> IntegerOperands() {
		return { 0, 1, -1, 2, 3, 7, -7, 10, 12, 16, -16, 100, -1000, 65536, INT_MAX, INT_MIN, LLONG_MAX, LLONG_MIN };
	}

	// every value of a small fixpnt (or a sample of a wide one) against every operand
	template<typename T>
	int VerifyNativeOperands(bool reportTestCases, unsigned samples = 0) {
		std::vector<T> values;
		if (samples == 0) {
			for (std::uint64_t i = 0; i < (std::uint64_t(1) << (T::nbits < 24 ? T::nbits : 24)); ++i) {
				T a;
				a.setbits(i);
				values.push_back(a);
			}
		}
		else {
			std::mt19937_64 rng(0x2369);
			for (unsigned i = 0; i < samples; ++i) {
				T a;
				a.setbits(rng());   // the low 64 bits; the rest are the sign extension below
				if (i & 1u) a = -a;
				values.push_back(a);
			}
			values.push_back(T(SpecificValue::maxpos));
			values.push_back(T(SpecificValue::maxneg));
			values.push_back(T(SpecificValue::minpos));
		}
		int fails = 0;
		const std::vector<double> dv = DoubleOperands<T>();
		const std::vector<long long> iv = IntegerOperands<T>();
		for (const T& a : values) {
			for (double v : dv) fails += VerifyAllOps(a, v, reportTestCases);
			for (long long v : iv) fails += VerifyAllOps(a, v, reportTestCases);
			fails += VerifyAllOps(a, std::numeric_limits<unsigned long long>::max(), reportTestCases);
			fails += VerifyAllOps(a, 3u, reportTestCases);
			fails += VerifyAllOps(a, 0.375f, reportTestCases);
			fails += VerifyAllOps(a, 1.0e30f, reportTestCases);
			fails += VerifyAllOps(a, std::numeric_limits<float>::denorm_min(), reportTestCases);
			fails += VerifyAllOps(a, static_cast<short>(-300), reportTestCases);
#if LONG_DOUBLE_SUPPORT
			fails += VerifyAllOps(a, 2.25L, reportTestCases);
			fails += VerifyAllOps(a, 1.0L + std::ldexp(1.0L, -std::numeric_limits<long double>::digits + 1), reportTestCases);
			fails += VerifyAllOps(a, -1.0e200L, reportTestCases);
			// an IBM double-double with parts 200 bits apart: every bit counts in Modulo (x87 rounds it)
			fails += VerifyAllOps(a, std::ldexp(1.0L, 200) + 1.0L, reportTestCases);
#endif
			if (reportTestCases && fails > 40) return fails;
		}
		return fails;
	}

	// an enum with its own unary +, which must not take part in the promotion
	enum Tilt { tilt_one = 1 };
	constexpr int operator+(Tilt) { return 2; }

	// the sweep's cases (#2369), and the compound forms, which took the implicit conversion
	int VerifySweepCases(bool reportTestCases) {
		int fails = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << what << '\n';
			}
		};
		using S = fixpnt<8, 4, Saturate, uint8_t>;
		using M = fixpnt<8, 4, Modulo, uint8_t>;
		check(S(-4) + 10 == S(6), "fixpnt<8,4,Saturate>(-4) + 10 == 6");
		check(S(7) / 10 == S(0.6875), "fixpnt<8,4,Saturate>(7) / 10 == 0.6875");
		check(M(4) / 12 == M(0.3125), "fixpnt<8,4,Modulo>(4) / 12 == 0.3125");
		check(M(1) / 16 == M(0.0625), "fixpnt<8,4,Modulo>(1) / 16 == 0.0625");
		S s(-4);
		s += 10;
		check(s == S(6), "fixpnt<8,4,Saturate> -4 += 10 == 6");
		s = S(7);
		s /= 10;
		check(s == S(0.6875), "fixpnt<8,4,Saturate> 7 /= 10 == 0.6875");
		M m(1);
		m /= 16;
		check(m == M(0.0625), "fixpnt<8,4,Modulo> 1 /= 16 == 0.0625");
		m = M(3);
		m *= 1.0e-300;
		check(m.iszero(), "fixpnt<8,4,Modulo> 3 *= 1e-300 == 0");
		m = M(1);
		m -= 20;   // 1 - 20 = -19 wraps to -3
		check(m == M(-3), "fixpnt<8,4,Modulo> 1 -= 20 == -3");
		s = S(1);
		s %= 1.0e300;
		check(s == S(1), "fixpnt<8,4,Saturate> 1 %= 1e300 == 1");
		// a tie at half the lsb rounds to even, just above it rounds up
		check(S(3) + 0.03125 == S(3), "3 + lsb/2 == 3 (tie to even)");
		check(S(3) + 0.03125000001 == S(3.0625), "3 + just over lsb/2 == 3.0625");
		// infinities in Saturate: the IEEE result, saturated
		constexpr double inf = std::numeric_limits<double>::infinity();
		check(S(0.5) * inf == S(SpecificValue::maxpos), "0.5 * inf == maxpos");
		check(S(-0.5) * inf == S(SpecificValue::maxneg), "-0.5 * inf == maxneg");
		check((S(0) * inf).iszero(), "0 * inf == 0");
		check((S(3) / inf).iszero(), "3 / inf == 0");
		check(inf / S(-3) == S(SpecificValue::maxneg), "inf / -3 == maxneg");
		check(S(3) % inf == S(3), "3 % inf == 3");
		check(S(3) - inf == S(SpecificValue::maxneg), "3 - inf == maxneg");
		check(M(3) + inf == M(3), "Modulo 3 + inf == 3 (inf converts to 0)");
		// an unscoped enum computes as its integer, as the int overloads took it (CodeRabbit on #2369)
		enum Step { one = 1, ten = 10 };
		check(S(-4) + ten == S(6), "-4 + enum 10 == 6");
		check(one - S(3) == S(-2), "enum 1 - 3 == -2");
		S e(-4);
		e += ten;
		check(e == S(6), "-4 += enum 10 == 6");
		check(S(3) + tilt_one == S(4), "3 + enum 1 == 4, not the enum's unary + (CodeRabbit on #2372)");
		// a wide unscoped enum keeps its underlying type: 2^40 is not narrowed to int
		enum Wide : long long { big = 1ll << 40 };
		check((fixpnt<64, 0, Saturate, uint32_t>(1) + big) == fixpnt<64, 0, Saturate, uint32_t>((1ll << 40) + 1), "1 + enum 2^40 == 2^40 + 1");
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

	std::string test_suite  = "fixpnt arithmetic with native operands";
	std::string test_tag    = "native operand";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += VerifySweepCases(true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySweepCases(reportTestCases), "fixpnt<8,4>", "sweep cases (#2369)");
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<8, 4, Saturate, uint8_t>>(reportTestCases), "fixpnt<8,4,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<8, 4, Modulo,   uint8_t>>(reportTestCases), "fixpnt<8,4,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<6, 6, Saturate, uint8_t>>(reportTestCases), "fixpnt<6,6,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<6, 0, Modulo,   uint8_t>>(reportTestCases), "fixpnt<6,0,Modulo>", test_tag);
	// multi-limb: the wide terms, the limb multiply and the modular quotient past the direct width
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<40, 20, Saturate, uint16_t>>(reportTestCases, 24), "fixpnt<40,20,Saturate,uint16_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<40, 20, Modulo,   uint32_t>>(reportTestCases, 24), "fixpnt<40,20,Modulo,uint32_t>", test_tag);
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<10, 3, Saturate, uint8_t>>(reportTestCases), "fixpnt<10,3,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<10, 7, Modulo,   uint8_t>>(reportTestCases), "fixpnt<10,7,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<96, 32, Saturate, uint64_t>>(reportTestCases, 64), "fixpnt<96,32,Saturate,uint64_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<96, 32, Modulo,   uint64_t>>(reportTestCases, 64), "fixpnt<96,32,Modulo,uint64_t>", test_tag);
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<12, 6, Saturate, uint16_t>>(reportTestCases), "fixpnt<12,6,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<12, 6, Modulo,   uint16_t>>(reportTestCases), "fixpnt<12,6,Modulo>", test_tag);
#endif

#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<200, 100, Saturate, uint32_t>>(reportTestCases, 256), "fixpnt<200,100,Saturate,uint32_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeOperands<fixpnt<200, 100, Modulo,   uint32_t>>(reportTestCases, 256), "fixpnt<200,100,Modulo,uint32_t>", test_tag);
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
