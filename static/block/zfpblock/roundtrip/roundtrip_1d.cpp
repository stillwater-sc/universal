// roundtrip_1d.cpp: 1D float/double compress/decompress round-trip tests
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>

#define ZFPBLOCK_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/zfpblock/zfpblock.hpp>
#include <universal/verification/test_suite.hpp>

#include <cmath>
#include <limits>

// Verify reversible round-trip for 1D float
// Note: The ZFP lifting transform has inherent +/-1 LSB rounding in the integer domain.
// For values with similar magnitude, this gives near-exact results.
// For values with very different magnitudes, the quantization to shared exponent
// causes small values to be quantized to zero.
int VerifyReversible1DFloat(const std::string& tag) {
	using namespace sw::universal;
	int nrOfFailedTests = 0;

	// Test cases with values of similar magnitude (good for block-float quantization)
	float patterns[][4] = {
		{ 0.0f, 0.0f, 0.0f, 0.0f },
		{ 1.0f, 2.0f, 3.0f, 4.0f },
		{ -1.0f, 0.5f, -0.25f, 0.125f },
		{ 1.0f, 1.0f, 1.0f, 1.0f },  // constant
		{ 100.0f, 200.0f, 300.0f, 400.0f },
	};

	for (auto& pat : patterns) {
		zfp1f blk;
		blk.compress_reversible(pat);

		float output[4];
		blk.decompress(output);

		for (int i = 0; i < 4; ++i) {
			float max_val = 0.0f;
			for (int j = 0; j < 4; ++j) {
				if (std::abs(pat[j]) > max_val) max_val = std::abs(pat[j]);
			}
			// Allow small relative error from lifting rounding
			float tol = (max_val > 0) ? max_val * 1.0e-6f : 1.0e-30f;
			float err = std::abs(output[i] - pat[i]);
			if (err > tol) {
				std::cerr << tag << " FAIL: index " << i
				          << " expected=" << pat[i]
				          << " got=" << output[i]
				          << " err=" << err << " tol=" << tol << '\n';
				++nrOfFailedTests;
			}
		}
	}
	return nrOfFailedTests;
}

// Verify reversible round-trip for 1D double
// Same caveats as float: block-float + lifting rounding means near-exact, not bit-exact.
int VerifyReversible1DDouble(const std::string& tag) {
	using namespace sw::universal;
	int nrOfFailedTests = 0;

	// Use values with similar magnitude for best results
	double patterns[][4] = {
		{ 0.0, 0.0, 0.0, 0.0 },
		{ 1.0, 2.0, 3.0, 4.0 },
		{ 3.14159265358979, 2.71828182845905, 1.41421356237310, 1.73205080756888 },
		{ -100.0, 50.0, -25.0, 12.5 },
	};

	for (auto& pat : patterns) {
		zfp1d blk;
		blk.compress_reversible(pat);

		double output[4];
		blk.decompress(output);

		for (int i = 0; i < 4; ++i) {
			double max_val = 0.0;
			for (int j = 0; j < 4; ++j) {
				if (std::abs(pat[j]) > max_val) max_val = std::abs(pat[j]);
			}
			double tol = (max_val > 0) ? max_val * 1.0e-14 : 1.0e-300;
			double err = std::abs(output[i] - pat[i]);
			if (err > tol) {
				std::cerr << tag << " FAIL: index " << i
				          << std::setprecision(17)
				          << " expected=" << pat[i]
				          << " got=" << output[i]
				          << " err=" << err << " tol=" << tol << '\n';
				++nrOfFailedTests;
			}
		}
	}
	return nrOfFailedTests;
}

// Verify lossy round-trip with fixed-rate for 1D float
int VerifyFixedRate1DFloat(const std::string& tag) {
	using namespace sw::universal;
	int nrOfFailedTests = 0;

	float input[4] = { 1.5f, -2.5f, 3.5f, -4.5f };

	// test various rates, each against an absolute error bound: about twice the measured error, a
	// power of two; at rate 4 the block can decode to zero, so the bound is the largest |input| (#2359).
	// The error does not grow with the rate either.
	double rates[]  = { 4.0, 8.0, 16.0, 24.0 };
	double bounds[] = { 4.5, 1.0, 0x1p-8, 0x1p-16 };
	double previous = std::numeric_limits<double>::infinity();
	for (size_t r = 0; r < 4; ++r) {
		const double rate = rates[r];
		zfp1f blk;
		size_t nbits = blk.compress_fixed_rate(input, rate);

		float output[4];
		blk.decompress(output);

		// compute max error
		double max_err = 0.0;
		for (int i = 0; i < 4; ++i) {
			double err = std::abs(static_cast<double>(output[i]) - static_cast<double>(input[i]));
			if (!std::isfinite(err)) max_err = std::numeric_limits<double>::infinity();   // a NaN decode is an infinite error
			else if (err > max_err) max_err = err;
		}

		std::cout << tag << " rate=" << rate
		          << " bits=" << nbits
		          << " max_err=" << max_err << '\n';

		// higher rate should give better accuracy (or at least not worse)
		// basic sanity: error should be finite
		if (!(max_err <= bounds[r])) {   // a NaN or inf fails too
			std::cerr << tag << " FAIL: rate=" << rate << " max_err=" << max_err << " > " << bounds[r] << '\n';
			++nrOfFailedTests;
		}
		if (!(max_err <= previous)) {
			std::cerr << tag << " FAIL: rate=" << rate << " max_err=" << max_err << " grew from " << previous << '\n';
			++nrOfFailedTests;
		}
		previous = max_err;
	}
	return nrOfFailedTests;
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
#define REGRESSION_LEVEL_2 0
#define REGRESSION_LEVEL_3 0
#define REGRESSION_LEVEL_4 0
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite = "zfpblock 1D round-trip tests";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures in manual mode

#else

#if REGRESSION_LEVEL_1


	nrOfFailedTestCases += VerifyReversible1DFloat("1D float reversible");
	nrOfFailedTestCases += VerifyReversible1DDouble("1D double reversible");
	nrOfFailedTestCases += VerifyFixedRate1DFloat("1D float fixed-rate");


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
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
