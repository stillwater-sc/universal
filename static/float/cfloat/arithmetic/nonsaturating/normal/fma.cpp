// fma.cpp: test suite runner for cfloat fused multiply-accumulate algorithm
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <universal/utility/directives.hpp>
//#define ALGORITHM_VERBOSE_OUTPUT 1
//#define ALGORITHM_TRACE_SQRT 1
#include <universal/number/algorithm/newtons_iteration.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/test_suite_randoms.hpp>
#include <universal/verification/cfloat_test_suite.hpp>
#include <random>
#include <cmath>

// generate specific test case that you can trace with the trace conditions in posit.hpp
// for most bugs they are traceable with _trace_conversion and _trace_[add|mul|div]
template<typename Cfloat, typename Ty>
void GenerateTestCase(Ty x, Ty y, Ty z) {
	using namespace sw::universal;
	constexpr unsigned nbits       = Cfloat::nbits;
	constexpr unsigned es          = Cfloat::es;
	using BlockType                = typename Cfloat::BlockType;
	constexpr bool hasSubnormals   = Cfloat::hasSubnormals;
	constexpr bool hasMaxExpValues = Cfloat::hasMaxExpValues;
	constexpr bool isSaturating    = Cfloat::isSaturating;
	cfloat<nbits, es, BlockType, hasSubnormals, hasMaxExpValues, isSaturating> cx, cy, cz, cref, cfma;

	Ty ref = std::fma(x, y, z);
	cref = ref;
	cx = x;
	cy = y;
	cz = z;
	cfma = sw::universal::fma(cx, cy, cz);

	auto precision = std::cout.precision();
	std::cout << std::setprecision(std::numeric_limits<Ty>::max_digits10);
	ReportValue(cx, "cx");
	ReportValue(cy, "cy");
	ReportValue(cz, "cz");
	ReportValue(ref,  "fma native reference");
	ReportValue(cref, "fma cfloat reference");
	ReportValue(cfma, "fma cfloat result   ");
	std::cout << (cref == cfma ? "PASS" : "FAIL") << "\n\n";
	std::cout << color_print(cfma) << '\n';
	std::cout << std::setprecision(precision);
}

// The exact reference for cfloats of at most 26 significand bits: the product of two operands is
// exact in a double, TwoSum gives s + err == a * b + c exactly, and Cfloat(s) rounds once unless
// s sits exactly on a midpoint between two cfloats, where the sign of err picks the side.
template<typename Cfloat>
Cfloat FmaReference(const Cfloat& a, const Cfloat& b, const Cfloat& c) {
	static_assert(Cfloat::fbits + 1 <= 26, "FmaReference: the product must be exact in a double");
	double p   = double(a) * double(b);
	double s   = p + double(c);
	double bp  = s - double(c);
	double err = (p - bp) + (double(c) - (s - bp));
	if (err != 0.0) {
		double up = std::nextafter(s, INFINITY), down = std::nextafter(s, -INFINITY);
		if (Cfloat(up) != Cfloat(down)) return Cfloat(err > 0.0 ? up : down);  // s is a midpoint
	}
	return Cfloat(s);
}

// every triple of finite encodings of a small cfloat. One fraction bit is the narrowest layout the
// fused rounding has to hand over: its single bit below the fraction was both guard and sticky
template<typename Cfloat>
int VerifyFmaExhaustive(bool reportTestCases) {
	using namespace sw::universal;
	constexpr unsigned NR_ENCODINGS = (1u << Cfloat::nbits);
	int nrOfFailedTestCases = 0;
	for (unsigned i = 0; i < NR_ENCODINGS; ++i) {
		for (unsigned j = 0; j < NR_ENCODINGS; ++j) {
			for (unsigned k = 0; k < NR_ENCODINGS; ++k) {
				Cfloat a, b, c;
				a.setbits(i);
				b.setbits(j);
				c.setbits(k);
				if (a.isnan() || b.isnan() || c.isnan() || a.isinf() || b.isinf() || c.isinf()) continue;
				Cfloat result = fma(a, b, c), ref = FmaReference(a, b, c);
				if (result != ref && !(result.iszero() && ref.iszero())) {
					++nrOfFailedTestCases;
					if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: fma(" << a << ", " << b << ", " << c << ") = " << result << " reference " << ref << '\n';
				}
			}
		}
	}
	return nrOfFailedTestCases;
}

// random operands of moderate scale (half of the cases cancel the product against c), or random
// encodings over the whole range, so products land below the smallest normal and past maxpos
template<typename Cfloat>
int VerifyFma(bool reportTestCases, int nrOfRandoms, std::uint64_t seed, int maxScale, bool fullRange) {
	using namespace sw::universal;
	std::mt19937_64 rng(seed);
	std::uniform_real_distribution<double> significand(-2.0, 2.0);
	std::uniform_int_distribution<int> scale(-maxScale, maxScale);
	int nrOfFailedTestCases = 0;
	for (int i = 0; i < nrOfRandoms; ++i) {
		Cfloat a, b, c;
		if (fullRange) {
			a.setbits(rng()); b.setbits(rng()); c.setbits(rng());
			if (a.isnan() || b.isnan() || c.isnan() || a.isinf() || b.isinf() || c.isinf()) continue;
		}
		else {
			a = std::ldexp(significand(rng), scale(rng));
			b = std::ldexp(significand(rng), scale(rng));
			c = (i & 1) ? Cfloat(-double(a) * double(b) * (1.0 + std::ldexp(significand(rng), -8)))
			            : Cfloat(std::ldexp(significand(rng), 2 * scale(rng)));
		}
		Cfloat result = fma(a, b, c);
		Cfloat ref    = FmaReference(a, b, c);
		if (result != ref || result.sign() != ref.sign()) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: fma(" << a << ", " << b << ", " << c << ") = " << result << " reference " << ref << '\n';
		}
	}
	return nrOfFailedTestCases;
}

// past 26 significand bits, where FmaReference's double product is no longer exact: an IEEE
// double layout, cfloat<64,11> with subnormals, against std::fma, which is correctly rounded
// (#2260; the fused rounding of wide significands had no test, 0 failures by hand). Random
// doubles of moderate scale, half of them cancelling the product against c, then random
// encodings over the whole range, which reach subnormal, overflowing and tie results.
template<typename Cfloat>
int VerifyFmaAgainstNative(bool reportTestCases, int nrOfRandoms, std::uint64_t seed) {
	using namespace sw::universal;
	static_assert(Cfloat::nbits == 64 && Cfloat::es == 11 && Cfloat::hasSubnormals && !Cfloat::hasMaxExpValues, "an IEEE double layout");
	std::mt19937_64 rng(seed);
	std::uniform_real_distribution<double> significand(-2.0, 2.0);
	std::uniform_int_distribution<int> scale(-60, 60);
	int nrOfFailedTestCases = 0;
	for (int i = 0; i < nrOfRandoms; ++i) {
		double x, y, z;
		if (i % 3 == 2) {
			// raw encodings: every exponent, subnormals included
			x = sw::universal::BitCast<double>(rng()); y = sw::universal::BitCast<double>(rng()); z = sw::universal::BitCast<double>(rng());
			if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z)) continue;
		}
		else {
			x = std::ldexp(significand(rng), scale(rng));
			y = std::ldexp(significand(rng), scale(rng));
			z = (i & 1) ? -(x * y) * (1.0 + std::ldexp(significand(rng), -40))   // cancels to a few bits
			            : std::ldexp(significand(rng), 2 * scale(rng));
		}
		const double ref = std::fma(x, y, z);
		if (std::isnan(ref)) continue;
		const Cfloat result = fma(Cfloat(x), Cfloat(y), Cfloat(z));
		const double r = double(result);
		if (!(r == ref || (std::isinf(r) && std::isinf(ref) && (r > 0) == (ref > 0))) || std::signbit(r) != std::signbit(ref)) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: fma(" << x << ", " << y << ", " << z << ") = " << r << " reference " << ref << '\n';
		}
	}
	return nrOfFailedTestCases;
}

// zeros, cancellation and the infinities, as IEEE-754 fma
template<typename Cfloat>
int VerifyFmaSpecialCases(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	Cfloat pz(0), nz, one(1), mone(-1), inf(SpecificValue::infpos), ninf(SpecificValue::infneg), nan(SpecificValue::qnan);
	nz.setzero(); nz.setsign(true);
	auto zero = [&](const Cfloat& r, bool negative, const char* what) {
		if (r.iszero() && r.sign() == negative) return;
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: " << what << " = " << r << '\n';
	};
	auto check = [&](bool ok, const char* what) {
		if (ok) return;
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: " << what << '\n';
	};
	zero(fma(one, one, mone), false, "fma(1, 1, -1)");   // exact cancellation is +0
	zero(fma(nz, one, nz), true, "fma(-0, 1, -0)");
	zero(fma(pz, mone, pz), false, "fma(0, -1, 0)");
	zero(fma(pz, one, nz), false, "fma(0, 1, -0)");
	check(fma(pz, one, one) == one, "fma(0, 1, 1) == 1");
	check(fma(inf, pz, one).isnan(), "fma(inf, 0, 1) is NaN");
	check(fma(inf, one, ninf).isnan(), "fma(inf, 1, -inf) is NaN");
	check(fma(inf, mone, one).isinf() && fma(inf, mone, one).sign(), "fma(inf, -1, 1) is -inf");
	check(fma(one, one, ninf).isinf() && fma(one, one, ninf).sign(), "fma(1, 1, -inf) is -inf");
	check(fma(nan, one, one).isnan(), "fma(NaN, 1, 1) is NaN");
	check(fma(one, one, nan).isnan(), "fma(1, 1, NaN) is NaN");
	return nrOfFailedTestCases;
}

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

	std::string test_suite  = "cfloat fma validation";
	std::string test_tag    = "fma";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	constexpr bool hasSubnormals   = false;
	constexpr bool hasMaxExpValues = false;
	constexpr bool isSaturating    = false;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	using cfloat8 = cfloat<  8, 2, uint8_t, hasSubnormals, hasMaxExpValues, isSaturating>;
	using cfloat16 = cfloat< 16, 5, uint8_t, hasSubnormals, hasMaxExpValues, isSaturating>;
	using cfloat32 = cfloat< 32, 8, uint8_t, hasSubnormals, hasMaxExpValues, isSaturating>;
//	using cfloat64 = cfloat< 64, 11, uint8_t, hasSubnormals, hasMaxExpValues, isSaturating>;
//	using cfloat80 = cfloat< 80, 11, uint8_t, hasSubnormals, hasMaxExpValues, isSaturating>;
//	using cfloat128 = cfloat<128, 15, uint8_t, hasSubnormals, hasMaxExpValues, isSaturating>;

	float x{ 2.0f }, y{ 1.0f }, z{ 0.0f };
	cfloat8 c8(SpecificValue::minpos);
	z = float(c8);
	/* quarter  precision */ GenerateTestCase < cfloat8, float>(x, y, z);
	/* half     precision */ GenerateTestCase < cfloat16, float>(x, y, z);
	/* single   precision */ GenerateTestCase < cfloat32, float>(x, y, z);
//	/* double   precision */ GenerateTestCase < cfloat64, double>(x, y, z);
//	/* extended precision */ GenerateTestCase < cfloat80, double>(x, y, z);
//	/* quad     precision */ GenerateTestCase < cfloat128, double>(x, y, z);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

	using C12_4 = cfloat<12, 4, uint8_t,  hasSubnormals, hasMaxExpValues, isSaturating>;
	using C16_5 = cfloat<16, 5, uint16_t, hasSubnormals, hasMaxExpValues, isSaturating>;
	using C24_8 = cfloat<24, 8, uint32_t, hasSubnormals, hasMaxExpValues, isSaturating>;
	using C32_8 = cfloat<32, 8, uint32_t, hasSubnormals, hasMaxExpValues, isSaturating>;

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyFmaSpecialCases< C16_5 >(reportTestCases), type_tag(C16_5()), "fma special cases");
	nrOfFailedTestCases += ReportTestResult(VerifyFmaSpecialCases< C32_8 >(reportTestCases), type_tag(C32_8()), "fma special cases");
	nrOfFailedTestCases += ReportTestResult(VerifyFmaExhaustive< cfloat<4, 2, uint8_t, true, true, false> >(reportTestCases), "cfloat<4,2>", "fma exhaustive");
	nrOfFailedTestCases += ReportTestResult(VerifyFmaExhaustive< cfloat<5, 3, uint8_t, false, false, false> >(reportTestCases), "cfloat<5,3>", "fma exhaustive");
	nrOfFailedTestCases += ReportTestResult(VerifyFmaExhaustive< cfloat<6, 3, uint8_t, true, false, true> >(reportTestCases), "cfloat<6,3,sat>", "fma exhaustive");
	nrOfFailedTestCases += ReportTestResult(VerifyFmaExhaustive< cfloat<6, 4, uint8_t, true, true, false> >(reportTestCases), "cfloat<6,4>", "fma exhaustive");
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C12_4 >(reportTestCases, 10000, 1,  3, false), type_tag(C12_4()), "fma");
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C16_5 >(reportTestCases, 10000, 2,  6, false), type_tag(C16_5()), "fma");
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C24_8 >(reportTestCases, 10000, 3, 30, false), type_tag(C24_8()), "fma");
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C32_8 >(reportTestCases, 10000, 4, 30, false), type_tag(C32_8()), "fma");
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C12_4 >(reportTestCases, 10000, 5,  0, true),  type_tag(C12_4()), "fma full range");
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C16_5 >(reportTestCases, 10000, 6,  0, true),  type_tag(C16_5()), "fma full range");
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C32_8 >(reportTestCases, 10000, 7,  0, true),  type_tag(C32_8()), "fma full range");
	// a MinGW CRT fma is correctly rounded only where the toolchain enables fma (tracked_bounded.hpp's fma_is_trusted)
#if !defined(__MINGW32__) || defined(__FMA__)
	nrOfFailedTestCases += ReportTestResult(VerifyFmaAgainstNative< cfloat<64, 11, uint8_t,  true, false, false> >(reportTestCases, 30000, 9),  "cfloat<64,11,uint8_t>",  "fma against std::fma");
	nrOfFailedTestCases += ReportTestResult(VerifyFmaAgainstNative< cfloat<64, 11, uint32_t, true, false, false> >(reportTestCases, 30000, 10), "cfloat<64,11,uint32_t>", "fma against std::fma");
	nrOfFailedTestCases += ReportTestResult(VerifyFmaAgainstNative< cfloat<64, 11, uint64_t, true, false, false> >(reportTestCases, 30000, 11), "cfloat<64,11,uint64_t>", "fma against std::fma");
#endif
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C16_5 >(reportTestCases, 1000000, 8,  6, false), type_tag(C16_5()), "fma");
	nrOfFailedTestCases += ReportTestResult(VerifyFma< C32_8 >(reportTestCases, 1000000, 9,  0, true),  type_tag(C32_8()), "fma full range");
#endif

#if REGRESSION_LEVEL_3

#endif

#if REGRESSION_LEVEL_4

#endif // REGRESSION_LEVEL_4

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);

#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Unexpected universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Unexpected universal internal exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Unexpected runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
