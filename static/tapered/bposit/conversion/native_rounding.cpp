// native_rounding.cpp: bposit to float, double and long double rounds once (#2273, #2276)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// operator float went through double, and to_native<Real> rounded the significand to Real's
// precision before applying the scale. A 64-bit bposit holds up to 61 fraction bits, so a value
// just above a float midpoint was first rounded onto the midpoint by the double, and the tie then
// went to even: bposit<64,2,0> 1 + 2^-24 + 2^-61 gave 1 instead of 1 + 2^-23. Into the float
// subnormals the scale itself rounded a second time. Both are checked here against values built
// beside every kind of midpoint (verification/native_rounding_midpoints.hpp).
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>
#include <universal/number/bposit/bposit.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/native_rounding_midpoints.hpp>

namespace {

using namespace sw::universal;

// the cases a test means to cover must all be built: a type that cannot hold them tests nothing
int expect_checked(unsigned checked, unsigned atLeast, const std::string& name, bool reportTestCases) {
	if (checked >= atLeast) return 0;
	if (reportTestCases) std::cout << "FAIL: " << name << " built only " << checked << " of at least " << atLeast << " cases\n";
	return 1;
}

// the issue's value, by encoding: 1 + 2^-24 + 2^-61, the 2^-61 in the last fraction bit
int VerifyIssueEncoding(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	bposit<64, 2, 0> b;
	b.setbits((1ull << 62) | (1ull << 37) | 1ull);
	const float expected = 0x1.000002p+0f;
	if (float(b) != expected) {
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: float(bposit<64,2,0> 1 + 2^-24 + 2^-61) = " << std::hexfloat << float(b) << std::defaultfloat << '\n';
	}
	if (float(-b) != -expected) {
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: float(-(1 + 2^-24 + 2^-61)) = " << std::hexfloat << float(-b) << std::defaultfloat << '\n';
	}
	// one bit lower is the midpoint itself, which ties to even: 1
	b.setbits((1ull << 62) | (1ull << 37));
	if (float(b) != 1.0f) {
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: float(bposit<64,2,0> 1 + 2^-24) = " << std::hexfloat << float(b) << std::defaultfloat << '\n';
	}
	return nrOfFailedTestCases;
}

// bposit<64,2,0> holds no value below 2^-2, so the deltas cannot be built by arithmetic: its
// values in [1, 2) are encoded directly, 1 + F 2^-61 with F the 61-bit fraction field. For each
// anchor r = 1 + A 2^-61 of Real (A a multiple of the spacing u = 2^(61 - (P - 1))), x is
// r + u/2 +/- 2^j for j below log2(u/2), the tie r + u/2, and r itself.
template<typename Real>
int VerifyEncodedMidpoints(bool reportTestCases, unsigned& checked) {
	using B = bposit<64, 2, 0>;
	constexpr int P = std::numeric_limits<Real>::digits;
	constexpr unsigned shift = 61u - static_cast<unsigned>(P - 1);   // u = 2^shift fraction units
	const std::uint64_t u = 1ull << shift;
	const std::uint64_t topF = (1ull << 61) - u;                      // r = 2 - u: the carry into 2
	int nrOfFailedTestCases = 0;
	checked = 0;
	auto value = [](std::uint64_t F) { return std::ldexp(static_cast<Real>(F), -61) + Real(1); };   // exact: F is a multiple of u
	const std::uint64_t anchors[] = { 0ull, u, 3ull * u, topF, (0x5555555555555555ull & ((1ull << 61) - 1ull)) & ~(u - 1ull) };
	for (std::uint64_t A : anchors) {
		const Real r = value(A);
		const Real n = (A == topF) ? Real(2) : value(A + u);
		const Real tie = ((A >> shift) & 1ull) ? n : r;
		auto check = [&](std::uint64_t F, bool negative, Real expected, const char* what) {
			B b;
			b.setbits((1ull << 62) | F);
			if (negative) b = -b;
			const Real actual = static_cast<Real>(b);
			++checked;
			if (actual != (negative ? -expected : expected)) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases <= 12)
					std::cout << "FAIL: bposit<64,2,0> " << what << " F = 0x" << std::hex << F << std::dec << " : got "
					          << std::hexfloat << static_cast<double>(actual) << std::defaultfloat << '\n';
			}
		};
		for (bool negative : { false, true }) {
			check(A, negative, r, "exact");
			check(A + u / 2, negative, tie, "tie");
			for (std::uint64_t d = 1; d < u / 2; d <<= 1) {
				check(A + u / 2 + d, negative, n, "above");
				check(A + u / 2 - d, negative, r, "below");
			}
		}
	}
	return nrOfFailedTestCases;
}

// The word-level fast path of to_native (#2324) against the bit-serial general rounding it
// stands in for: the same value for every encoding, at every scale, also where the general path
// still takes over (subnormal results). The bit patterns are random: 2^-k of them fall in
// regime runs of length k, so the long regimes are reached as well.
template<typename B, typename Real>
int VerifyFastPathAgrees(unsigned samples, bool reportTestCases) {
	if constexpr (std::is_same_v<Real, long double> && !long_double_midpoints_supported()) {
		return ReportLongDoubleMidpointsSkipped(sw::universal::type_tag(B()), reportTestCases);   // IBM double-double
	}
	else {
		int fails = 0;
		std::uint64_t state = 0x9E3779B97F4A7C15ull;
		auto general = [](const B& b) {
			const auto d = b.decode_fields();
			const std::uint64_t sig = (1ull << d.nf) | d.frac;
			return sw::universal::round_bits_to_native<Real>(d.negative, d.scale, d.nf + 1u,
				[&](unsigned i) { return ((sig >> (d.nf - i)) & 1ull) != 0; });
		};
		auto check = [&](const B& b) {
			if (b.isnar() || b.iszero()) return;
			const Real got = static_cast<Real>(b), want = general(b);
			if (got == want && std::signbit(got) == std::signbit(want)) return;
			++fails;
			if (reportTestCases && fails < 8) std::cerr << "FAIL " << sw::universal::type_tag(b) << ' ' << sw::universal::to_binary(b) << ": fast " << got << ", general " << want << '\n';
		};
		B b;
		if constexpr (B::nbits <= 16) {
			for (std::uint64_t p = 0; p < (1ull << B::nbits); ++p) { b.setbits(p); check(b); }
		}
		else {
			for (unsigned i = 0; i < samples; ++i) {
				state ^= state << 13; state ^= state >> 7; state ^= state << 17;
				b.setbits(state); check(b);
				// the neighbors of a rounding boundary k bits up: low bits 0111.., 1000.. (a tie) and 1000..1
				// k from a mix of the state: its own top bits are the sign and regime, which fix the
				// rounding position, and would tie k to it
				const unsigned k = 1u + static_cast<unsigned>(((state * 0x2545F4914F6CDD1Dull) >> 32) % 40u);
				const std::uint64_t low = (1ull << k) - 1ull, half = 1ull << (k - 1u);
				b.setbits((state & ~low) | (half - 1ull)); check(b);
				b.setbits((state & ~low) | half);          check(b);
				b.setbits((state & ~low) | (half + 1ull)); check(b);
			}
		}
		return fails;
	}
}

// into long double (#2276). A bposit has at most 62 significand bits, so every normal value is
// a long double exactly, x87 extended or binary128: the conversion rounds only into the long
// double subnormals and past max. bposit<64,4,13> reaches both, with scales to +/-24575 and 47
// significand bits or more. The anchors are multiples of the smallest subnormal, so the values
// beside them need at most 11 + 1 + k bits; for a long double below the bposit's significand,
// that leaves room for deltas to 2^-30 of the spacing. A template, so that the sections a
// platform cannot run are not instantiated there.
template<typename LongDouble = long double>
int VerifyLongDoubleMidpoints(bool reportTestCases) {
	if constexpr (long_double_midpoints_supported()) {
		using B = bposit<64, 4, 13>;
		unsigned checked = 0;
		const LongDouble dmin = std::numeric_limits<LongDouble>::denorm_min();
		const std::vector<LongDouble> anchors = { LongDouble(0), dmin, LongDouble(3) * dmin, LongDouble(0x155) * dmin, LongDouble(0x2aa) * dmin };
		int f = VerifyNativeRoundingMidpoints<B, LongDouble>(anchors, { 1, 2, 5, 10, 20, 30 }, "bposit<64,4,13> -> long double", reportTestCases, checked);
		f += expect_checked(checked, 5u * 2u * (2u + 2u * 6u) - 2u, "bposit<64,4,13> -> long double", reportTestCases);
		// the normal range is exact, and past max is infinity
		auto check = [&](bool ok, const char* what) {
			if (ok) return;
			++f;
			if (reportTestCases) std::cout << "FAIL: " << what << '\n';
		};
		constexpr int maxExp = std::numeric_limits<LongDouble>::max_exponent;   // 2^maxExp is the first power past max
		const LongDouble top = std::ldexp(LongDouble(1), maxExp - 1);
		const B btop(top);
		check(static_cast<LongDouble>(btop) == top, "long double(bposit<64,4,13> 2^(max_exponent - 1)) is exact");
		check(static_cast<LongDouble>(btop * B(2)) == std::numeric_limits<LongDouble>::infinity(), "long double(bposit<64,4,13> 2^max_exponent) is inf");
		check(static_cast<LongDouble>(-(btop * B(2))) == -std::numeric_limits<LongDouble>::infinity(), "long double(bposit<64,4,13> -2^max_exponent) is -inf");
		const LongDouble wide = std::ldexp(LongDouble(0x1.23456789abp0), -16000);       // 41 bits, a normal long double
		check(static_cast<LongDouble>(B(wide)) == wide, "long double(bposit<64,4,13> 0x1.23456789abp-16000) is exact");
		return f;
	}
	else {
		return ReportLongDoubleMidpointsSkipped("bposit<64,4,13>", reportTestCases);
	}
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
	std::string test_suite  = "bposit conversion to native floating-point rounds once";
	std::string test_tag    = "native rounding";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyIssueEncoding(true), "bposit<64,2,0>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
#if REGRESSION_LEVEL_1
	unsigned checked = 0;
	nrOfFailedTestCases += ReportTestResult(VerifyIssueEncoding(reportTestCases), "bposit<64,2,0>", "1 + 2^-24 + 2^-61");

	// bposit<64,2,0>: 61 fraction bits, but only the binades around 1
	{
		int f = VerifyEncodedMidpoints<float>(reportTestCases, checked);
		f += expect_checked(checked, 5u * 2u * (2u + 2u * 37u), "bposit<64,2,0> -> float", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit<64,2,0>", "float midpoints");
		f = VerifyEncodedMidpoints<double>(reportTestCases, checked);
		f += expect_checked(checked, 5u * 2u * (2u + 2u * 8u), "bposit<64,2,0> -> double", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit<64,2,0>", "double midpoints");
	}
	// bposit<64,6,5>: scales to +/-191, past the float subnormals and max, with 52 fraction bits
	{
		using B = bposit<64, 6, 5>;
		const std::vector<int> ks = { 1, 2, 5, 10, 20, 26 };
		int f = VerifyNativeRoundingMidpoints<B, float>(float_midpoint_anchors(true, true), ks, "bposit<64,6,5> -> float", reportTestCases, checked);
		f += expect_checked(checked, 362, "bposit<64,6,5> -> float", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bposit<64,6,5>", "float midpoints");
	}
	// a narrow bposit is exact in float: its values convert unchanged
	{
		using B = bposit<16, 5, 2>;
		int f = 0;
		B b;
		for (std::uint64_t p = 0; p < (1ull << 16); ++p) {
			b.setbits(p);
			if (b.isnar()) continue;
			const double d = double(b);
			if (static_cast<double>(float(b)) != d || static_cast<long double>(d) != static_cast<long double>(b)) ++f;
		}
		nrOfFailedTestCases += ReportTestResult(f, "bposit<16,5,2>", "exact values");
	}
	nrOfFailedTestCases += ReportTestResult(VerifyLongDoubleMidpoints(reportTestCases), "bposit<64,4,13>", "long double midpoints");
	nrOfFailedTestCases += ReportTestResult(VerifyFastPathAgrees<bposit<16, 5, 2>, float>(0, reportTestCases), "bposit<16,5,2>", "fast path, float");
	nrOfFailedTestCases += ReportTestResult(VerifyFastPathAgrees<bposit<32, 5, 2>, float>(1u << 16, reportTestCases), "bposit<32,5,2>", "fast path, float");
	nrOfFailedTestCases += ReportTestResult(VerifyFastPathAgrees<bposit<32, 6, 5>, float>(1u << 16, reportTestCases), "bposit<32,6,5>", "fast path, float");
	nrOfFailedTestCases += ReportTestResult(VerifyFastPathAgrees<bposit<64, 6, 5>, float>(1u << 16, reportTestCases), "bposit<64,6,5>", "fast path, float");
	nrOfFailedTestCases += ReportTestResult(VerifyFastPathAgrees<bposit<64, 6, 5>, double>(1u << 16, reportTestCases), "bposit<64,6,5>", "fast path, double");
	nrOfFailedTestCases += ReportTestResult(VerifyFastPathAgrees<bposit<64, 2, 0>, double>(1u << 16, reportTestCases), "bposit<64,2,0>", "fast path, double");
	nrOfFailedTestCases += ReportTestResult(VerifyFastPathAgrees<bposit<64, 4, 13>, double>(1u << 16, reportTestCases), "bposit<64,4,13>", "fast path, double");
	nrOfFailedTestCases += ReportTestResult(VerifyFastPathAgrees<bposit<64, 6, 5>, long double>(1u << 16, reportTestCases), "bposit<64,6,5>", "fast path, long double");
#endif
#if REGRESSION_LEVEL_2
#endif
#if REGRESSION_LEVEL_3
#endif
#if REGRESSION_LEVEL_4
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime error: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
