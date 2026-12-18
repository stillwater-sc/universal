// conversion.cpp: test suite runner for conversion of fixed-sized, arbitrary configuration rationals
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/rational/rational.hpp>
#include <universal/verification/test_suite.hpp>
#include <universal/verification/rational_test_suite.hpp>


namespace sw { namespace universal {

	template<typename Real, std::enable_if_t<std::is_floating_point<Real>::value, bool> = true>
	void reportConversionError(Real fp) {
		auto precision = std::cout.precision();
		std::cout << std::setprecision(std::numeric_limits<Real>::max_digits10);

		std::cout << "conversion error : " << to_binary(fp) << " : " << fp << "\n\n";

		std::cout << std::setprecision(precision);
	}

	template<typename RationalType, typename Real, std::enable_if_t<is_rational<RationalType>, bool> = true>
	Real reportRoundTrip(int64_t numerator, int64_t denominator) {

		auto precision = std::cout.precision();
		std::cout << std::setprecision(std::numeric_limits<Real>::max_digits10);

		RationalType twoTenths(numerator, denominator);
		std::cout << to_binary(twoTenths) << " : " << Real(twoTenths) << '\n';

		Real fp1 = Real(twoTenths);

		RationalType roundtrip{ fp1 };
		std::cout << to_binary(roundtrip) << " : " << Real(roundtrip) << '\n';

		Real fp2 = Real(roundtrip);

		std::cout << std::setprecision(precision);
		return std::abs(fp1 - fp2);
	}

	template<typename Real, std::enable_if_t<std::is_floating_point<Real>::value, bool> = true>
	void Experiment() {
		reportConversionError(reportRoundTrip<rb8, Real>(1, 5));
		reportConversionError(reportRoundTrip<rb16, Real>(1, 5));
		reportConversionError(reportRoundTrip<rb32, Real>(1, 5));
		reportConversionError(reportRoundTrip<rb64, Real>(1, 5));
	}

	template<typename Real>
	void roundingError(uint64_t a, uint64_t b) {
		constexpr unsigned nbits = sizeof(Real) * 8;
		blockbinary<nbits> numerator{static_cast<int64_t>(a)}, denominator{ static_cast<int64_t>(b)};
		int WIDTH = sizeof(Real)*8 + 5;

		auto precision = std::cout.precision();
		std::cout << std::setprecision(std::numeric_limits<Real>::max_digits10);

		for (unsigned i = 0; i < ieee754_parameter<Real>::fbits+1; ++i) {
			double v = double(numerator) / double(denominator);
			std::cout << std::setw(WIDTH) << to_binary(numerator) << std::setw(WIDTH) << to_binary(denominator) << " : " << v << '\n';

			numerator >>= 1;
			denominator >>= 1;
		}

		std::cout << std::setprecision(precision);
	}

	template<typename Real>
	void scaleRoundingError(Real fp) {
		fp = Real(0.2);
		bool s;
		uint64_t e, f, bits;
		extractFields(fp, s, e, f, bits);
		uint64_t a = f | ieee754_parameter<Real>::hmask;
		uint64_t b = ieee754_parameter<Real>::hmask;
		b <<= 3; // associated with the ratio that yields 0.2

		roundingError<Real>(a, b);

	}
} }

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

// rational<256> -> float and double through rational_exact::to_native's wide quotient: the
// overflow, subnormal and clamp branches, with the results computed by hand (#2260). A 256-bit
// numerator and denominator reach float's subnormals and overflow, but neither of double's.
template<typename Real>
int CheckWide(const char* what, const sw::universal::rational<256, sw::universal::base2, std::uint32_t>& r, Real want, bool reportTestCases) {
	const Real got = Real(r);
	if (got == want && std::signbit(got) == std::signbit(want)) return 0;
	if (reportTestCases) std::cerr << "FAIL: rational<256> " << what << " -> " << std::setprecision(std::numeric_limits<Real>::max_digits10) << got << ", expected " << want << '\n';
	return 1;
}

int VerifyWideToNative(bool reportTestCases) {
	using namespace sw::universal;
	using R = rational<256, base2, std::uint32_t>;
	// n / d with n and d sums of powers of two (each list of bit indices)
	auto make = [](std::initializer_list<unsigned> nbits, std::initializer_list<unsigned> dbits, bool negative = false) {
		R v;
		typename R::SignedBlockBinary n, d;
		n.clear(); d.clear();
		for (unsigned i : nbits) n.setbit(i);
		for (unsigned i : dbits) d.setbit(i);
		if (dbits.size() == 0) d.setbit(0);   // d = 1
		if (negative) n.twosComplement();
		v.set(n, d);
		return v;
	};
	int fails = 0;
	const float fmax = std::numeric_limits<float>::max();   // 2^128 - 2^104
	const float fden = std::numeric_limits<float>::denorm_min();   // 2^-149
	// overflow: float's range ends below 2^128
	fails += CheckWide<float>("2^200", make({ 200 }, {}), std::numeric_limits<float>::infinity(), reportTestCases);
	fails += CheckWide<float>("-2^200 / 3", make({ 200 }, { 0, 1 }, true), -std::numeric_limits<float>::infinity(), reportTestCases);
	// max + half an ulp is a tie, and max's significand is odd: it rounds up, to inf
	std::initializer_list<unsigned> maxTie = { 127, 126, 125, 124, 123, 122, 121, 120, 119, 118, 117, 116, 115, 114, 113, 112, 111, 110, 109, 108, 107, 106, 105, 104, 103 };
	fails += CheckWide<float>("max + 2^103", make(maxTie, {}), std::numeric_limits<float>::infinity(), reportTestCases);
	// just below the tie: max, the overflow branch's other side
	std::initializer_list<unsigned> belowTie = { 127, 126, 125, 124, 123, 122, 121, 120, 119, 118, 117, 116, 115, 114, 113, 112, 111, 110, 109, 108, 107, 106, 105, 104, 102, 1 };
	fails += CheckWide<float>("max + 2^102 + 2", make(belowTie, {}), fmax, reportTestCases);
	// subnormals: fewer significand bits
	fails += CheckWide<float>("1 / 2^140", make({ 0 }, { 140 }), std::ldexp(1.0f, -140), reportTestCases);
	fails += CheckWide<float>("3 / 2^150", make({ 0, 1 }, { 150 }), std::ldexp(1.0f, -148), reportTestCases);   // 1.5 denorm_min: tie, to even
	fails += CheckWide<float>("5 / 2^151", make({ 0, 2 }, { 151 }), fden, reportTestCases);   // 1.25 denorm_min
	fails += CheckWide<float>("-7 / 2^151", make({ 0, 1, 2 }, { 151 }, true), -2.0f * fden, reportTestCases);   // 1.75 denorm_min
	// the clamp: half of denorm_min is a tie to 0, anything above it rounds up to denorm_min
	fails += CheckWide<float>("1 / 2^150", make({ 0 }, { 150 }), 0.0f, reportTestCases);
	fails += CheckWide<float>("-1 / 2^150", make({ 0 }, { 150 }, true), -0.0f, reportTestCases);
	fails += CheckWide<float>("1 / (2^150 - 1)", make({ 0 }, { 149, 148, 147, 146, 145, 144, 143, 142, 141, 140, 139, 138, 137, 136, 135, 134, 133, 132, 131, 130, 129, 128, 127, 126, 125, 124, 123, 122, 121, 120, 119, 118, 117, 116, 115, 114, 113, 112, 111, 110, 109, 108, 107, 106, 105, 104, 103, 102, 101, 100, 99, 98, 97, 96, 95, 94, 93, 92, 91, 90, 89, 88, 87, 86, 85, 84, 83, 82, 81, 80, 79, 78, 77, 76, 75, 74, 73, 72, 71, 70, 69, 68, 67, 66, 65, 64, 63, 62, 61, 60, 59, 58, 57, 56, 55, 54, 53, 52, 51, 50, 49, 48, 47, 46, 45, 44, 43, 42, 41, 40, 39, 38, 37, 36, 35, 34, 33, 32, 31, 30, 29, 28, 27, 26, 25, 24, 23, 22, 21, 20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0 }), fden, reportTestCases);
	fails += CheckWide<float>("1 / 2^200", make({ 0 }, { 200 }), 0.0f, reportTestCases);
	fails += CheckWide<float>("3 / 2^200", make({ 0, 1 }, { 200 }), 0.0f, reportTestCases);
	// double: wide quotients round once, ties to even, and a sticky bit breaks the tie
	fails += CheckWide<double>("2^200 + 2^147", make({ 200, 147 }, {}), std::ldexp(1.0, 200), reportTestCases);
	fails += CheckWide<double>("2^200 + 2^147 + 1", make({ 200, 147, 0 }, {}), std::ldexp(1.0, 200) + std::ldexp(1.0, 148), reportTestCases);
	fails += CheckWide<double>("2^200 + 2^148 + 2^147", make({ 200, 148, 147 }, {}), std::ldexp(1.0, 200) + std::ldexp(1.0, 149), reportTestCases);
	fails += CheckWide<double>("1 / 2^250", make({ 0 }, { 250 }), std::ldexp(1.0, -250), reportTestCases);
	fails += CheckWide<double>("(2^254 - 2^200) / 2^250", make({ 253, 252, 251, 250, 249, 248, 247, 246, 245, 244, 243, 242, 241, 240, 239, 238, 237, 236, 235, 234, 233, 232, 231, 230, 229, 228, 227, 226, 225, 224, 223, 222, 221, 220, 219, 218, 217, 216, 215, 214, 213, 212, 211, 210, 209, 208, 207, 206, 205, 204, 203, 202, 201, 200 }, { 250 }), 16.0 - std::ldexp(1.0, -50), reportTestCases);
	return fails;
}

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "rational conversion validation";
	std::string test_tag    = "conversion";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	// rational to ieee-754 will yield rounding errors. For example, 1/5 does not have a representation in IEEE-754.
	// what is the rounding logic that would be able to support a round-trip?

	Experiment<float>();
	Experiment<double>();

	scaleRoundingError<float>(0.2f);
	scaleRoundingError<double>(0.2);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	// rational -> native rounds once, and native -> rational is the closest rational the type holds (#2207)
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb8, float>(reportTestCases, 2000, 1)), "rb8 -> float", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb8, double>(reportTestCases, 2000, 2)), "rb8 -> double", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb16, float>(reportTestCases, 2000, 3)), "rb16 -> float", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb16, double>(reportTestCases, 2000, 4)), "rb16 -> double", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb32, float>(reportTestCases, 2000, 5)), "rb32 -> float", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb32, double>(reportTestCases, 2000, 6)), "rb32 -> double", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb64, float>(reportTestCases, 2000, 7)), "rb64 -> float", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb64, double>(reportTestCases, 2000, 8)), "rb64 -> double", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyWideToNative(reportTestCases), "rational<256> -> float, double: overflow, subnormal, clamp", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeToRational<rational<8, base2, std::uint8_t>>(reportTestCases, 200, 9)), "double -> rational<8, base2, std::uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeToRational<rational<12, base2, std::uint16_t>>(reportTestCases, 50, 10)), "double -> rational<12, base2, std::uint16_t>", test_tag);
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult((VerifyRationalToNative<rb64, double>(reportTestCases, 200000, 11)), "rb64 -> double", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNativeToRational<rational<12, base2, std::uint16_t>>(reportTestCases, 2000, 12)), "double -> rational<12, base2, std::uint16_t>", test_tag);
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
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception : " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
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
