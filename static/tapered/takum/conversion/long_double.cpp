// long_double.cpp: conversion from long double, both takum variants, against an exact reference
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Both variants converted a long double by narrowing it to a double first (#2335). That rounds
// twice, drops every bit past 53, and turns any value outside double's range into infinity or 0:
//
//   takum<16,3>(1e400L)                    NaR        (expected maxpos)
//   takum<16,3>(1e-400L)                   0          (expected minpos)
//   takum<24,4>(2^2000L)                   NaR        (in range: expected 2^2000)
//   takum_log<16,3>(1e400L)                minpos     (expected maxpos; inf - inf inside)
//   takum<16,3>(1 + 2^-12 + 2^-60 L)       0x4000     (expected 0x4001: the double is the midpoint)
//
// native_float.cpp checks that every native type converts a value that is exact in a double the
// same way. This suite checks the rest against a reference that splits the long double into two
// doubles h + l exactly (x87's 64 bits fit 106) and rounds h + l once through efloat. Where long
// double is a double (MSVC) or binary128 (AArch64), the cases a double cannot tell apart are
// skipped or still hold, as marked.
#include <universal/utility/directives.hpp>

#include <cfloat>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/mathlib.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using namespace sw::universal;
using E = takum_math::efloat_t;

#if LONG_DOUBLE_SUPPORT
constexpr bool kWiderSignificand = std::numeric_limits<long double>::digits > 53;
constexpr bool kWiderRange       = std::numeric_limits<long double>::max_exponent > 1024;
constexpr bool kExactSplit       = std::numeric_limits<long double>::digits <= 106;   // h + l is exact

// v as h + l, two doubles, exactly (for kExactSplit and v inside double's normal range)
E split_value(long double v) {
	const double h = static_cast<double>(v);
	const double l = static_cast<double>(v - static_cast<long double>(h));
	E eh(h), el(l);
	eh.set_precision(256); el.set_precision(256);
	return eh + el;
}

template<typename T>
T linear_reference(long double v) { T t; return takum_math::from_efloat(t, split_value(v)); }

template<typename TL>
TL log_reference(long double v) {
	const E w = split_value(v);
	return takum_log_math::encode<TL>(ldexp(log(abs(w)), 1), v < 0.0L);
}

int check(bool ok, bool report, const std::string& what) {
	if (!ok && report) std::cout << "FAIL " << what << '\n';
	return ok ? 0 : 1;
}

int VerifyOutOfDoubleRange(bool report) {
	int fails = 0;
	if constexpr (kWiderRange) {
		using T16 = takum<16, 3, std::uint16_t>;
		using L16 = takum_log<16, 3, std::uint16_t>;
		using T24 = takum<24, 4, std::uint32_t>;
		const long double big = std::ldexp(1.0L, 1400), small = std::ldexp(1.0L, -1400);
		fails += check(T16(big) == T16(SpecificValue::maxpos), report, "takum<16,3>(2^1400 L) == maxpos");
		fails += check(T16(-big) == T16(SpecificValue::maxneg), report, "takum<16,3>(-2^1400 L) == maxneg");
		fails += check(T16(small) == T16(SpecificValue::minpos), report, "takum<16,3>(2^-1400 L) == minpos");
		fails += check(T16(-small) == T16(SpecificValue::minneg), report, "takum<16,3>(-2^-1400 L) == minneg");
		fails += check(L16(big) == L16(SpecificValue::maxpos), report, "takum_log<16,3>(2^1400 L) == maxpos");
		fails += check(L16(-big) == L16(SpecificValue::maxneg), report, "takum_log<16,3>(-2^1400 L) == maxneg");
		fails += check(L16(small) == L16(SpecificValue::minpos), report, "takum_log<16,3>(2^-1400 L) == minpos");
		const T24 e1000(std::ldexp(1.0, 1000));
		fails += check(T24(std::ldexp(1.0L, 2000)) == e1000 * e1000, report, "takum<24,4>(2^2000 L) == 2^2000");
		fails += check(T24(std::ldexp(1.0L, -2000)) == T24(1.0) / (e1000 * e1000), report, "takum<24,4>(2^-2000 L) == 2^-2000");
		// takum_log<32,5> reaches e^(2^31): 2^2000 = e^1386.3 is in range, and l = 2 ln 2^2000
		using L325 = takum_log<32, 5, std::uint32_t>;
		const L325 x(std::ldexp(1.0L, 2000)), two(2.0);
		fails += check(x == takum_log_math::encode<L325>(ldexp(log(E(2)) * E(2000), 1), false), report, "takum_log<32,5>(2^2000 L)");
		(void)two;
	}
	return fails;
}

int VerifySingleRounding(bool report) {
	int fails = 0;
	if constexpr (std::numeric_limits<long double>::digits >= 61) {
		using T16 = takum<16, 3, std::uint16_t>;
		const T16 x(1.0L + std::ldexp(1.0L, -12) + std::ldexp(1.0L, -60));
		fails += check(x.raw_bits() == 0x4001u, report, "takum<16,3>(1 + 2^-12 + 2^-60 L) == 0x4001");
		const T16 y(1.0L + std::ldexp(1.0L, -12) - std::ldexp(1.0L, -60));
		fails += check(y.raw_bits() == 0x4000u, report, "takum<16,3>(1 + 2^-12 - 2^-60 L) == 0x4000");
		using T64 = takum<64, 3, std::uint64_t>;
		const T64 z(1.0L + std::ldexp(1.0L, -59));
		fails += check(z == T64(1.0) + T64(std::ldexp(1.0, -59)), report, "takum<64,3>(1 + 2^-59 L) is exact");
	}
	return fails;
}

// random long doubles that use every significand bit, inside double's normal range so that the
// reference can split them
template<typename T>
int VerifyRandomLinear(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	if constexpr (kWiderSignificand && kExactSplit) {
		std::uniform_int_distribution<int> expo(-300, 300);
		for (int i = 0; i < count; ++i) {
			const long double m = 1.0L + static_cast<long double>(rng()) * std::ldexp(1.0L, -64);
			long double v = std::ldexp(m, expo(rng));
			if (rng() & 1u) v = -v;
			const T got(v), want = linear_reference<T>(v);
			if (!(got == want)) { ++fails; if (report) std::cout << "FAIL " << type_tag(got) << " from " << static_cast<double>(v) << '\n'; }
		}
	}
	return fails;
}

template<typename TL>
int VerifyRandomLog(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	if constexpr (kWiderSignificand && kExactSplit) {
		std::uniform_int_distribution<int> expo(-150, 150);
		for (int i = 0; i < count; ++i) {
			const long double m = 1.0L + static_cast<long double>(rng()) * std::ldexp(1.0L, -64);
			long double v = std::ldexp(m, expo(rng));
			if (rng() & 1u) v = -v;
			const TL got(v), want = log_reference<TL>(v);
			if (!(got == want)) { ++fails; if (report) std::cout << "FAIL " << type_tag(got) << " from " << static_cast<double>(v) << '\n'; }
		}
	}
	return fails;
}

// v exactly, from frexp: its significand as two 64-bit integers (x87 has 64 bits, binary128 113) and
// its exponent, at any exponent long double has. No double is involved, unlike split_value.
E exact_value(long double v) {
	int e = 0;
	const long double m = std::frexp(v < 0.0L ? -v : v, &e);       // [1/2, 1)
	const long double sig = std::ldexp(m, 64);                      // [2^63, 2^64)
	const std::uint64_t hi = static_cast<std::uint64_t>(sig);
	const std::uint64_t lo = static_cast<std::uint64_t>((sig - static_cast<long double>(hi)) * std::ldexp(1.0L, 64));
	auto from_u64 = [](std::uint64_t u) {
		E a(static_cast<double>(u >> 32)), b(static_cast<double>(u & 0xFFFFFFFFull));
		a.set_precision(256); b.set_precision(256);
		return ldexp(a, 32) + b;
	};
	E w = ldexp(from_u64(hi), e - 64) + ldexp(from_u64(lo), e - 128);
	return v < 0.0L ? -w : w;
}

// takum_log past double's range: l = 2 (ln w + E ln2) with E up to 16000, where ln2 needs its low
// parts (#2360: dropping ln2_lo from operator=(long double) passed every test, as the random test
// above stays inside +-2^150; here it gives 300 mismatches in 300)
template<typename TL>
int VerifyRandomLogWide(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	if constexpr (kWiderSignificand && kWiderRange) {
		std::uniform_int_distribution<int> expo(1100, 16000);
		for (int i = 0; i < count; ++i) {
			const long double m = 1.0L + static_cast<long double>(rng()) * std::ldexp(1.0L, -64);
			long double v = std::ldexp(m, (rng() & 2u) ? expo(rng) : -expo(rng));
			if (rng() & 1u) v = -v;
			const E w = exact_value(v);
			const TL got(v), want = takum_log_math::encode<TL>(ldexp(log(abs(w)), 1), v < 0.0L);
			if (!(got == want)) { ++fails; if (report && fails <= 5) std::cout << "FAIL " << type_tag(got) << " from 2^" << std::ilogb(v) << '\n'; }
		}
	}
	return fails;
}

// a long double that IS a double must still give the double's conversion
template<typename T>
int VerifyDoubleValuesUnchanged(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	std::uniform_real_distribution<double> u(-1.0e6, 1.0e6);
	for (int i = 0; i < count; ++i) {
		const double d = u(rng);
		const T a(d), b(static_cast<long double>(d));
		if (!(a == b)) { ++fails; if (report) std::cout << "FAIL " << type_tag(a) << " long double " << d << " != double\n"; }
	}
	return fails;
}
#endif

} // anonymous namespace

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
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
	std::string test_suite = "takum and takum_log conversion from long double (#2335)";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if LONG_DOUBLE_SUPPORT
	std::cout << "long double: " << std::numeric_limits<long double>::digits << " significand bits, max_exponent "
	          << std::numeric_limits<long double>::max_exponent << '\n';
	std::mt19937_64 rng(2335);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifySingleRounding(true), "takum", "single rounding");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyOutOfDoubleRange(reportTestCases), "takum, takum_log", "outside double's range");
	nrOfFailedTestCases += ReportTestResult(VerifySingleRounding(reportTestCases), "takum", "single rounding");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomLinear<takum<32, 3, std::uint32_t>>(rng, 2000, reportTestCases), "takum<32,3>", "random long double");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomLinear<takum<64, 3, std::uint64_t>>(rng, 2000, reportTestCases), "takum<64,3>", "random long double");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomLog<takum_log<32, 3, std::uint32_t>>(rng, 500, reportTestCases), "takum_log<32,3>", "random long double");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomLog<takum_log<64, 3, std::uint64_t>>(rng, 500, reportTestCases), "takum_log<64,3>", "random long double");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomLogWide<takum_log<64, 5, std::uint64_t>>(rng, 300, reportTestCases), "takum_log<64,5>", "random long double past double's range");
	nrOfFailedTestCases += ReportTestResult(VerifyDoubleValuesUnchanged<takum<64, 3, std::uint64_t>>(rng, 1000, reportTestCases), "takum<64,3>", "double values unchanged");
	nrOfFailedTestCases += ReportTestResult(VerifyDoubleValuesUnchanged<takum_log<64, 3, std::uint64_t>>(rng, 1000, reportTestCases), "takum_log<64,3>", "double values unchanged");
#endif
#endif  // MANUAL_TESTING
#else
	std::cout << "long double support is disabled on this platform: nothing to test\n";
#endif  // LONG_DOUBLE_SUPPORT

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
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
