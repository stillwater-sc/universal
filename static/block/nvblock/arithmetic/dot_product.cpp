// dot_product.cpp: test suite for nvblock block dot product with dual tensor scales
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// dot() is checked against the double sum of the products of the dequantized elements, tensor
// scales included: the quantization error is not dot()'s to explain. e2m1 products are exact in
// float, so the tolerance only covers the FP32 accumulation and the scaling. The tests used to
// allow 10-50% relative error against the unquantized inputs (#2358).
#include <universal/utility/directives.hpp>
#include <universal/number/nvblock/nvblock.hpp>
#include <universal/verification/test_suite.hpp>
#include <cmath>
#include <iostream>
#include <string>

namespace {

	template<typename NV>
	int VerifyDotAgainstDequantized(const float* x, const float* y, float scale_a, float scale_b, bool reportTestCases, const std::string& tag) {
		NV a, b;
		a.quantize(x, scale_a);
		b.quantize(y, scale_b);
		float da[NV::blockSize], db[NV::blockSize];
		a.dequantize(da, scale_a);
		b.dequantize(db, scale_b);
		double ref = 0.0, magnitude = 0.0;
		for (size_t i = 0; i < NV::blockSize; ++i) {
			const double p = static_cast<double>(da[i]) * static_cast<double>(db[i]);
			ref += p;
			magnitude += std::fabs(p);
		}
		const double got = static_cast<double>(a.dot(b, scale_a, scale_b));
		// FP32 accumulation of BlockSize products, plus the roundings of the scale products
		const double tolerance = magnitude * (static_cast<double>(NV::blockSize) + 6.0) * std::ldexp(1.0, -24);
		const bool ok = std::fabs(got - ref) <= tolerance;
		if (!ok && reportTestCases) {
			std::cerr << "  FAIL " << tag << ": dot() = " << got << ", dequantized sum = " << ref << '\n';
		}
		return ok ? 0 : 1;
	}

	int VerifyDotProducts(bool reportTestCases) {
		using namespace sw::universal;
		int nrOfFailedTests = 0;
		float x[16], y[16];
		for (int i = 0; i < 16; ++i) { x[i] = 1.0f; y[i] = 1.0f; }
		nrOfFailedTests += VerifyDotAgainstDequantized<nvfp4>(x, y, 1.0f, 1.0f, reportTestCases, "unit vectors");
		// not exactly 16: the e4m3 scale for amax 1 is 1/6 rounded, 0.171875, so 1 dequantizes to
		// 6 * 0.171875 = 1.03125, and the dequantized dot is 17.015625; dot() must give that
		for (int i = 0; i < 16; ++i) { x[i] = (i % 2 == 0) ? 1.0f : 0.0f; y[i] = (i % 2 == 0) ? 0.0f : 1.0f; }
		nrOfFailedTests += VerifyDotAgainstDequantized<nvfp4>(x, y, 1.0f, 1.0f, reportTestCases, "orthogonal");
		for (int i = 0; i < 16; ++i) { x[i] = 4.0f; y[i] = 6.0f; }
		nrOfFailedTests += VerifyDotAgainstDequantized<nvfp4>(x, y, 2.0f, 3.0f, reportTestCases, "tensor scales 2 and 3");
		for (int i = 0; i < 16; ++i) { x[i] = static_cast<float>(i + 1); y[i] = static_cast<float>(i + 1); }
		nrOfFailedTests += VerifyDotAgainstDequantized<nvfp4>(x, y, 1.0f, 1.0f, reportTestCases, "aligned 1..16");
		for (int i = 0; i < 16; ++i) { x[i] = std::sin(0.3f * static_cast<float>(i)); y[i] = std::cos(0.7f * static_cast<float>(i)); }
		nrOfFailedTests += VerifyDotAgainstDequantized<nvfp4>(x, y, 1.0f, 1.0f, reportTestCases, "sin/cos");
		nrOfFailedTests += VerifyDotAgainstDequantized<nvfp4>(x, y, 0.01f, 100.0f, reportTestCases, "sin/cos, tensor scales 0.01 and 100");
		nrOfFailedTests += VerifyDotAgainstDequantized<nvblock<e4m3_saturating, 16, e4m3_saturating>>(x, y, 1.0f, 1.0f, reportTestCases, "e4m3 elements, sin/cos");
		return nrOfFailedTests;
	}

	int VerifyNaNScale(bool reportTestCases) {
		using namespace sw::universal;
		float input[16];
		for (int i = 0; i < 16; ++i) input[i] = 1.0f;
		nvfp4 a, b;
		a.quantize(input, 1.0f);
		b.clear();
		b.setscalebits(0x7F);   // NaN scale on b
		const float result = a.dot(b, 1.0f, 1.0f);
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

	std::string test_suite  = "nvblock dot product tests";
	std::string test_tag    = "nvblock dot";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyDotProducts(reportTestCases), test_tag, "against the dequantized dot");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyDotProducts(reportTestCases), test_tag, "against the dequantized dot");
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
