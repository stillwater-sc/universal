// fma_pow.cpp: takum_log fma and integer powers against exact references
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Two functions that left the exact domain (#2335):
//
//   fma(a, b, c)   was std::fma(double(a), double(b), double(c)): not correctly rounded, and NaR
//                  wherever an operand or the product left double's range:
//                  fma(takum_log<24,4> maxpos, 1, 0) was NaR (expected maxpos)
//   pow(x, n)      scales l by n exactly, but fell back to std::pow in double when n N overflowed
//                  64 bits, |n| > ~32 at 64 bits: pow(0x47FFF278CD8302D0, 100) was ...B464, one
//                  encoding below the correctly rounded ...B465
//
// fma is checked against a + b c formed from the operands' exact l at 1000 bits and rounded once;
// pow(x, n) against L = n l, formed exactly, and rounded once.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>

#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/mathlib.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using namespace sw::universal;
using E = takum_math::efloat_t;

template<typename TL>
E value_of(const TL& x, unsigned P) {
	if (x.iszero()) { E z(0); z.set_precision(P); return z; }
	E v = takum_log_math::magnitude(abs(x), P);
	return x.sign() ? -v : v;
}

template<typename TL>
TL round_value(const E& r) {
	TL t;
	if (r.iszero()) { t.setzero(); return t; }
	return takum_log_math::encode<TL>(ldexp(log(abs(r)), 1), r.sign() < 0);
}

template<typename TL>
TL random_value(std::mt19937_64& rng, int maxc) {
	using Codec = typename TL::Codec;
	for (;;) {
		TL x; x.setbits(rng() & Codec::nbits_mask());
		if (x.isnar() || x.iszero()) continue;
		const int64_t c = Codec::characteristic_of(x.magnitude_bits());
		if (c < -maxc || c > maxc) continue;
		return x;
	}
}

// a b + c, rounded once; c is drawn both at random and close to -a b, where the sum cancels
template<typename TL>
int VerifyFma(std::mt19937_64& rng, int count, int maxc, bool report) {
	int fails = 0;
	for (int i = 0; i < count; ++i) {
		const TL a = random_value<TL>(rng, maxc), b = random_value<TL>(rng, maxc);
		TL cs[2] = { random_value<TL>(rng, 2 * maxc), -(a * b) };
		++cs[1];                                   // one encoding off -a b: heavy cancellation
		for (const TL& c : cs) {
			const TL got = fma(a, b, c);
			const E r = value_of(a, 1000) * value_of(b, 1000) + value_of(c, 1000);
			const TL want = round_value<TL>(r);
			if (!(got == want)) {
				++fails;
				if (report) std::cout << "FAIL fma(" << to_binary(a) << ", " << to_binary(b) << ", " << to_binary(c) << ") = "
				                      << to_binary(got) << ", expected " << to_binary(want) << '\n';
			}
		}
	}
	return fails;
}

int VerifyFmaRange(bool report) {
	int fails = 0;
	using L24 = takum_log<24, 4, std::uint32_t>;
	const L24 maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos), one(1.0), zero(0.0);
	auto check = [&](bool ok, const char* what) { if (!ok) { ++fails; if (report) std::cout << "FAIL " << what << '\n'; } };
	check(fma(maxpos, one, zero) == maxpos, "fma(maxpos, 1, 0) == maxpos at takum_log<24,4>");
	check(fma(minpos, one, zero) == minpos, "fma(minpos, 1, 0) == minpos at takum_log<24,4>");
	check(fma(maxpos, one, -maxpos).iszero(), "fma(maxpos, 1, -maxpos) == 0");
	check(fma(maxpos, maxpos, one) == maxpos, "fma(maxpos, maxpos, 1) saturates at maxpos");
	check(fma(maxpos, one, minpos) == maxpos, "fma(maxpos, 1, minpos) == maxpos");
	L24 nar; nar.setnar();
	check(fma(nar, one, one).isnar(), "fma(NaR, 1, 1) is NaR");
	return fails;
}

// pow(x, n) against L = n l, exactly
template<typename TL>
int VerifyPowInt(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	std::uniform_int_distribution<int> small(-40, 40), large(-5000, 5000);
	for (int i = 0; i < count; ++i) {
		const TL x = random_value<TL>(rng, 3);
		for (int n : { small(rng), large(rng), 100, -100, 33, 1000 }) {
			if (n == 0) continue;
			const TL got = pow(x, n);
			const E L = takum_log_math::exact_l(abs(x), 256) * E(n);
			const bool negative = x.sign() && (n & 1) != 0;
			const TL want = takum_log_math::encode<TL>(L, negative);
			if (!(got == want)) {
				++fails;
				if (report) std::cout << "FAIL pow(" << to_binary(x) << ", " << n << ") = " << to_binary(got) << ", expected " << to_binary(want) << '\n';
			}
		}
	}
	return fails;
}

int VerifyPowReported(bool report) {
	using TL = takum_log<64, 3, std::uint64_t>;
	TL x; x.setbits(0x47FFF278CD8302D0ull);
	int fails = 0;
	if (pow(x, 100).raw_bits() != 0x749FEADCC11CB465ull) { ++fails; if (report) std::cout << "FAIL pow(0x47FFF278CD8302D0, 100)\n"; }
	if (!(pow(x, 100) == pow(x, 100.0))) { ++fails; if (report) std::cout << "FAIL pow(x, 100) != pow(x, 100.0)\n"; }
	// a characteristic product past int64: saturates by the sign of n l
	using L325 = takum_log<32, 5, std::uint32_t>;
	const L325 big(1.0e300);
	if (!(pow(big, 1 << 30) == L325(SpecificValue::maxpos))) { ++fails; if (report) std::cout << "FAIL pow(1e300, 2^30) != maxpos\n"; }
	if (!(pow(big, -(1 << 30)) == L325(SpecificValue::minpos))) { ++fails; if (report) std::cout << "FAIL pow(1e300, -2^30) != minpos\n"; }
	return fails;
}

// The saturation branch: |n c| past 2^61 needs a characteristic past 2^31, which only the extremes
// of rbits 5 at 64 bits reach (#2360: 1e300 at <32,5> has c = 1381, and inverting the branch's
// overflow test passed every case). The sign of n l decides, and the parity of n the sign.
int VerifyPowSaturation(bool report) {
	using TL = takum_log<64, 5, std::uint64_t>;
	const TL maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos), maxneg(SpecificValue::maxneg), minneg(SpecificValue::minneg);
	const int n = 1 << 30;
	int fails = 0;
	auto expect = [&](bool ok, const char* what) { if (!ok) { ++fails; if (report) std::cout << "FAIL takum_log<64,5> " << what << '\n'; } };
	expect(pow(maxpos, n) == maxpos, "pow(maxpos, 2^30) is maxpos");
	expect(pow(maxpos, -n) == minpos, "pow(maxpos, -2^30) is minpos");
	expect(pow(minpos, n) == minpos, "pow(minpos, 2^30) is minpos");
	expect(pow(minpos, -n) == maxpos, "pow(minpos, -2^30) is maxpos");
	expect(pow(maxneg, n + 1) == maxneg, "pow(-maxpos, 2^30 + 1) is -maxpos");
	expect(pow(maxneg, n) == maxpos, "pow(-maxpos, 2^30) is maxpos");
	expect(pow(minneg, -(n + 1)) == maxneg, "pow(-minpos, -(2^30 + 1)) is -maxpos");
	return fails;
}

// a dyadic y puts y l on a rounding boundary more often than not; the result must still be the
// exact L rounded once (the fast path for it is #2335's performance fix)
template<typename TL>
int VerifyPowDyadic(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	for (int i = 0; i < count; ++i) {
		const TL x = abs(random_value<TL>(rng, 6));
		for (double y : { 0.5, 1.5, 2.5, 3.0, 0.25, -0.5, -1.5 }) {
			const TL got = pow(x, y);
			E ey(y); ey.set_precision(256);
			const TL want = takum_log_math::encode<TL>(ey * takum_log_math::exact_l(x, 256), false);
			if (!(got == want)) { ++fails; if (report) std::cout << "FAIL pow(" << to_binary(x) << ", " << y << ")\n"; }
		}
	}
	return fails;
}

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
	std::string test_suite = "takum_log fma and integer powers (#2335)";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);
	std::mt19937_64 rng(2335);

	using L16 = takum_log<16, 3, std::uint16_t>;
	using L32 = takum_log<32, 3, std::uint32_t>;
	using L64 = takum_log<64, 3, std::uint64_t>;

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyPowReported(true), "takum_log", "pow reported cases");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyFmaRange(reportTestCases), "takum_log<24,4>", "fma at the range limits");
	nrOfFailedTestCases += ReportTestResult(VerifyFma<L16>(rng, 300, 8, reportTestCases), "takum_log<16,3>", "fma correctly rounded");
	nrOfFailedTestCases += ReportTestResult(VerifyFma<L32>(rng, 300, 16, reportTestCases), "takum_log<32,3>", "fma correctly rounded");
	nrOfFailedTestCases += ReportTestResult(VerifyFma<L64>(rng, 100, 16, reportTestCases), "takum_log<64,3>", "fma correctly rounded");
	nrOfFailedTestCases += ReportTestResult(VerifyPowReported(reportTestCases), "takum_log", "pow reported cases");
	nrOfFailedTestCases += ReportTestResult(VerifyPowSaturation(reportTestCases), "takum_log<64,5>", "pow(x, n) saturation");
	nrOfFailedTestCases += ReportTestResult(VerifyPowInt<L32>(rng, 200, reportTestCases), "takum_log<32,3>", "pow(x, n)");
	nrOfFailedTestCases += ReportTestResult(VerifyPowInt<L64>(rng, 200, reportTestCases), "takum_log<64,3>", "pow(x, n)");
	nrOfFailedTestCases += ReportTestResult(VerifyPowDyadic<L16>(rng, 200, reportTestCases), "takum_log<16,3>", "pow(x, dyadic y)");
	nrOfFailedTestCases += ReportTestResult(VerifyPowDyadic<L32>(rng, 200, reportTestCases), "takum_log<32,3>", "pow(x, dyadic y)");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyFma<L32>(rng, 3000, 16, reportTestCases), "takum_log<32,3>", "fma correctly rounded");
	nrOfFailedTestCases += ReportTestResult(VerifyFma<L64>(rng, 1000, 16, reportTestCases), "takum_log<64,3>", "fma correctly rounded");
	nrOfFailedTestCases += ReportTestResult(VerifyPowInt<L64>(rng, 2000, reportTestCases), "takum_log<64,3>", "pow(x, n)");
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
