// native_rounding.cpp: fixpnt to float and double is correctly rounded past the target's precision (#2111)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <cstdint>
#include <cmath>
#include <limits>

#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

// to_native added the bits one at a time in the target type, which rounded at every step once
// nbits passed 24 (float) or 53 (double): fixpnt<64,0,Modulo,uint64_t> was 1 ulp off for 13% of
// float and 8% of double conversions. The reference converts the raw value as an int64, which the
// hardware rounds once, to nearest even, and scales it by 2^-rbits, which is exact.
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt, typename Real>
int VerifyNativeRounding(unsigned long long nrSamples, bool reportTestCases) {
	static_assert(nbits <= 64, "the reference holds the raw value in an int64");
	using F = fixpnt<nbits, rbits, arithmetic, bt>;
	int nrOfFailedTestCases = 0;
	std::uint64_t x = 0x9E3779B97F4A7C15ull;
	auto check = [&](std::uint64_t bits) {
		if constexpr (nbits < 64) bits &= (std::uint64_t(1) << nbits) - 1;
		F f;
		f.setbits(bits);
		long long raw = static_cast<long long>(bits);
		if constexpr (nbits < 64) {
			if (bits & (std::uint64_t(1) << (nbits - 1))) raw = static_cast<long long>(bits | ~((std::uint64_t(1) << nbits) - 1));
		}
		const Real expected = std::ldexp(static_cast<Real>(raw), -static_cast<int>(rbits));
		const Real got = Real(f);
		if (got != expected) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) {
				std::cout << "FAIL: " << to_binary(f) << " -> " << std::setprecision(20) << got << ", expected " << expected << '\n';
			}
		}
	};
	for (unsigned long long i = 0; i < nrSamples; ++i) {
		x ^= x << 13; x ^= x >> 7; x ^= x << 17;   // xorshift64
		check(x);
		check(x >> (x & 63));                       // smaller magnitudes as well
	}
	// ties at the target's precision: a 1 just below it, with and without a sticky bit
	constexpr unsigned digits = static_cast<unsigned>(std::numeric_limits<Real>::digits);
	if constexpr (nbits > digits + 2) {
		for (unsigned top = digits + 1; top + 1 < nbits; ++top) {
			const std::uint64_t base = std::uint64_t(1) << top;
			const std::uint64_t half = std::uint64_t(1) << (top - digits);
			check(base | half);                  // tie, even: rounds down
			check(base | half | (half << 1));    // tie, odd: rounds up
			check(base | half | 1u);             // above the tie: rounds up
			check(~(base | half));               // negative
		}
	}
	return nrOfFailedTestCases;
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

// the edges of the native range (#2152): float's subnormals, overflow to infinity, a long double
// target, and the constant-evaluated branch of to_native
inline int VerifyNativeEdges(bool reportTestCases) {
	using namespace sw::universal;
	int fails = 0;
	auto check = [&](bool ok, const char* what) { if (!ok) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; } };
	{
		// fixpnt<160,150>: minpos is 2^-150, below float's smallest subnormal 2^-149
		using F = fixpnt<160, 150, Modulo, std::uint32_t>;
		F one_ulp(0), three_ulp(0), sub(0);   // the default constructor leaves the bits uninitialized
		one_ulp.setbit(0);                       // 2^-150: a tie between 0 and 2^-149, to even: 0
		three_ulp.setbit(0); three_ulp.setbit(1); // 3 2^-150 = 1.5 2^-149: a tie, to even: 2^-148
		sub.setbit(20);                          // 2^-130: a float subnormal, exact
		check(float(one_ulp) == 0.0f, "2^-150 to float rounds to 0, ties to even");
		check(float(three_ulp) == std::ldexp(1.0f, -148), "3 2^-150 to float rounds to 2^-148, ties to even");
		check(float(sub) == std::ldexp(1.0f, -130), "2^-130 to float is the exact subnormal");
		check(double(sub) == std::ldexp(1.0, -130), "2^-130 to double");
	}
	{
		// past float's range: 2^200 overflows to inf in float and is exact in double
		using F = fixpnt<210, 0, Modulo, std::uint32_t>;
		F big(0);
		big.setbit(200);
		check(std::isinf(float(big)) && float(big) > 0.0f, "2^200 to float is +inf");
		check(double(big) == std::ldexp(1.0, 200), "2^200 to double is exact");
		check(std::isinf(float(-big)) && float(-big) < 0.0f, "-2^200 to float is -inf");
	}
#if LONG_DOUBLE_SUPPORT
	if constexpr (std::numeric_limits<long double>::digits >= 64) {
		// a 64-bit significand is exact in an x87 or binary128 long double
		using F = fixpnt<128, 64, Modulo, std::uint64_t>;
		F v(0);
		v.setbit(62 + 64); v.setbit(64); v.setbit(0);   // 2^62 + 1 + 2^-64 (bit 127 is the sign): rounded once
		const long double expected = std::ldexp(1.0l, 62) + 1.0l;   // 2^-64 is below half an ulp of 2^62
		check(static_cast<long double>(v) == expected, "fixpnt<128,64> to long double rounds once");
		// a set guard bit with a sticky bit below rounds up: 2^62 + 1 + 2^-2 + 2^-64 on a 64-bit significand
		// is 2^62 + 1 + 2^-1; binary128 holds 2^62 + 1 + 2^-2 and rounds the 2^-64 away
		F u(0);
		u.setbit(62 + 64); u.setbit(64); u.setbit(62); u.setbit(0);
		const long double up = (std::numeric_limits<long double>::digits == 64)
			? std::ldexp(1.0l, 62) + 1.0l + 0.5l
			: std::ldexp(1.0l, 62) + 1.0l + 0.25l;
		check(static_cast<long double>(u) == up, "fixpnt<128,64> to long double rounds a guard and sticky bit up");
	}
#endif
	{
		// to_native in a constant expression
		constexpr double c = double(fixpnt<16, 8, Modulo, std::uint8_t>(1.5));
		static_assert(c == 1.5, "to_native is usable in a constant expression");
		check(c == 1.5, "constexpr to_native");
	}
	return fails;
}

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "fixpnt to native floating-point rounding (#2111)";
	std::string test_tag    = "to_native";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	fixpnt<64, 0, Modulo, std::uint64_t> f;
	f.setbits(0x0000000001000001ull);
	std::cout << to_binary(f) << " : " << float(f) << '\n';
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyNativeEdges(reportTestCases), test_tag, "subnormals, overflow, long double, constexpr");
	nrOfFailedTestCases += ReportTestResult((VerifyNativeRounding<64, 0, Modulo, std::uint64_t, float>(20000, reportTestCases)), test_tag, "fixpnt<64,0,Modulo,uint64_t> -> float");
	nrOfFailedTestCases += ReportTestResult((VerifyNativeRounding<64, 0, Modulo, std::uint64_t, double>(20000, reportTestCases)), test_tag, "fixpnt<64,0,Modulo,uint64_t> -> double");
	nrOfFailedTestCases += ReportTestResult((VerifyNativeRounding<32, 16, Saturate, std::uint32_t, float>(20000, reportTestCases)), test_tag, "fixpnt<32,16,Saturate,uint32_t> -> float");
	nrOfFailedTestCases += ReportTestResult((VerifyNativeRounding<64, 32, Saturate, std::uint32_t, double>(20000, reportTestCases)), test_tag, "fixpnt<64,32,Saturate,uint32_t> -> double");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult((VerifyNativeRounding<64, 60, Modulo, std::uint64_t, float>(100000, reportTestCases)), test_tag, "fixpnt<64,60,Modulo,uint64_t> -> float");
	nrOfFailedTestCases += ReportTestResult((VerifyNativeRounding<56, 7, Modulo, std::uint8_t, double>(100000, reportTestCases)), test_tag, "fixpnt<56,7,Modulo,uint8_t> -> double");
	nrOfFailedTestCases += ReportTestResult((VerifyNativeRounding<40, 20, Saturate, std::uint16_t, float>(100000, reportTestCases)), test_tag, "fixpnt<40,20,Saturate,uint16_t> -> float");
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult((VerifyNativeRounding<64, 0, Modulo, std::uint64_t, double>(2000000, reportTestCases)), test_tag, "fixpnt<64,0,Modulo,uint64_t> -> double, 2M");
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
