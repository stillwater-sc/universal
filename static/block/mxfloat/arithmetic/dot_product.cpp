// dot_product.cpp: test suite for mxblock block dot product
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// dot() is checked against the sum, in double, of the products of the dequantized elements: the
// quantization error is not dot()'s to explain, only the arithmetic after it. The tolerance covers
// the FP32 accumulation of BlockSize products and the final rounding to float. The tests used to
// compare against the unquantized inputs with up to 50% relative error, and no block had a scale
// near 2^+-127, so dot() could form the product of the two scales in float, overflow or underflow,
// and still pass (#2358).
#include <universal/utility/directives.hpp>
#include <universal/number/mxfloat/mxfloat.hpp>
#include <universal/verification/test_suite.hpp>
#include <cmath>
#include <iostream>
#include <string>

namespace {

	// dot(a, b) against the double sum of a[i] * b[i] over the dequantized elements
	template<typename MX>
	int VerifyDotAgainstDequantized(const float* x, const float* y, bool reportTestCases, const std::string& tag) {
		MX a, b;
		a.quantize(x);
		b.quantize(y);
		double ref = 0.0, magnitude = 0.0;
		for (size_t i = 0; i < MX::blockSize; ++i) {
			const double p = static_cast<double>(a[i]) * static_cast<double>(b[i]);
			ref += p;
			magnitude += std::fabs(p);
		}
		const double got = static_cast<double>(a.dot(b));
		// FP32 accumulation: at most BlockSize roundings of 2^-24, then one more for the scaling
		const double tolerance = magnitude * (static_cast<double>(MX::blockSize) + 2.0) * std::ldexp(1.0, -24)
		                       + std::ldexp(1.0, -149);   // the float subnormal step, for results at the bottom
		const bool ok = std::isfinite(got) == std::isfinite(ref) && std::fabs(got - ref) <= tolerance;
		if (!ok && reportTestCases) {
			std::cerr << "  FAIL " << tag << ": dot() = " << got << ", dequantized sum = " << ref << '\n';
		}
		return ok ? 0 : 1;
	}

	int VerifyCommonVectors(bool reportTestCases) {
		using namespace sw::universal;
		int nrOfFailedTests = 0;
		float x[32], y[32];
		for (int i = 0; i < 32; ++i) { x[i] = 1.0f; y[i] = 1.0f; }
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp8>(x, y, reportTestCases, "mxfp8 unit vectors");
		for (int i = 0; i < 32; ++i) { x[i] = (i % 2 == 0) ? 1.0f : 0.0f; y[i] = (i % 2 == 0) ? 0.0f : 1.0f; }
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp8>(x, y, reportTestCases, "mxfp8 orthogonal");
		for (int i = 0; i < 32; ++i) { x[i] = static_cast<float>(i + 1); y[i] = static_cast<float>(i + 1); }
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp8>(x, y, reportTestCases, "mxfp8 aligned 1..32");
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp6>(x, y, reportTestCases, "mxfp6 aligned 1..32");
		nrOfFailedTests += VerifyDotAgainstDequantized<mxint8>(x, y, reportTestCases, "mxint8 aligned 1..32");
		for (int i = 0; i < 32; ++i) { x[i] = 1.0f; y[i] = 2.0f; }
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp4>(x, y, reportTestCases, "mxfp4 ones and twos");
		for (int i = 0; i < 32; ++i) { x[i] = std::sin(0.3f * static_cast<float>(i)); y[i] = std::cos(0.7f * static_cast<float>(i)); }
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp8>(x, y, reportTestCases, "mxfp8 sin/cos");
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp4>(x, y, reportTestCases, "mxfp4 sin/cos");
		// the exact values: 32 * 1 * 1 and 32 * 1 * 2 are representable in every format
		{
			for (int i = 0; i < 32; ++i) { x[i] = 1.0f; y[i] = 2.0f; }
			mxfp4 a, b;
			a.quantize(x);
			b.quantize(y);
			if (a.dot(b) != 64.0f) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "  FAIL mxfp4 ones . twos = " << a.dot(b) << ", expected 64\n";
			}
		}
		return nrOfFailedTests;
	}

	// block scales near the ends of e8m0's range: the result is a finite float, but the product of
	// the two scales is not
	int VerifyExtremeScales(bool reportTestCases) {
		using namespace sw::universal;
		int nrOfFailedTests = 0;
		float x[32]{}, y[32]{};
		// scales 2^119 and 2^12: their product 2^131 overflows float, the result ~2.08e34 does not
		x[0] = std::ldexp(1.0f, 127);
		x[1] = std::ldexp(1.0f, 111);
		y[1] = 8.0f;
		y[2] = std::ldexp(1.0f, 20);
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp8>(x, y, reportTestCases, "mxfp8 scales 2^119 and 2^12");
		// scales 2^-127 (clamped) and 2^-28: their product 2^-155 is below float, the result ~7.2e-43 is not
		for (int i = 0; i < 32; ++i) { x[i] = std::ldexp(1.0f, -125); y[i] = std::ldexp(1.0f, -20); }
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp8>(x, y, reportTestCases, "mxfp8 scales 2^-127 and 2^-28");
		// a large and a small scale whose product is near 1
		for (int i = 0; i < 32; ++i) { x[i] = std::ldexp(1.0f + 0.0625f * static_cast<float>(i % 4), 120); y[i] = std::ldexp(1.0f, -118); }
		nrOfFailedTests += VerifyDotAgainstDequantized<mxfp8>(x, y, reportTestCases, "mxfp8 scales 2^112 and 2^-126");
		nrOfFailedTests += VerifyDotAgainstDequantized<mxint8>(x, y, reportTestCases, "mxint8 scales 2^114 and 2^-124");
		return nrOfFailedTests;
	}

	int VerifyNaNScale(bool reportTestCases) {
		using namespace sw::universal;
		float input[32];
		for (int i = 0; i < 32; ++i) input[i] = 1.0f;
		mxfp8 a, b;
		a.quantize(input);
		b.clear();
		b.setbits(0xFF);   // NaN scale on b
		const float result = a.dot(b);
		if (result == result) {
			if (reportTestCases) std::cerr << "  FAIL a NaN scale gives " << result << ", expected NaN\n";
			return 1;
		}
		return 0;
	}

}  // anonymous namespace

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

	std::string test_suite  = "mxblock dot product tests";
	std::string test_tag    = "mxblock dot";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyExtremeScales(reportTestCases), test_tag, "extreme scales");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyCommonVectors(reportTestCases), test_tag, "against the dequantized dot");
	nrOfFailedTestCases += ReportTestResult(VerifyExtremeScales(reportTestCases), test_tag, "extreme scales");
	nrOfFailedTestCases += ReportTestResult(VerifyNaNScale(reportTestCases), test_tag, "NaN scale");
#endif

#if REGRESSION_LEVEL_2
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
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception : " << err.what() << std::endl;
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
