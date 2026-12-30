// quantization_error.cpp: accuracy analysis comparing nvfp4 vs mxfp4 quantization
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/nvblock/nvblock.hpp>
#include <universal/number/mxfloat/mxfloat.hpp>
#include <universal/verification/test_suite.hpp>
#include <cmath>
#include <random>

// The bound each element must meet (#2358: the file measured and printed, and asserted nothing).
// An e2m1 element is off by at most half the widest gap between its values (4 to 6), so 1 in
// element units; the clamp at elem_max costs less, since the scale is within 2^-4 of
// amax / elem_max. In input units that is 1 * block_scale * tensor_scale.
constexpr float e2m1_max_half_gap = 1.0f;

// measure nvblock quantization error; returns the number of elements past the bound
template<typename NVType>
int measure_nvblock_error(const std::string& name, float range_min, float range_max, float tensor_scale = 1.0f) {
	int nrOfFailures = 0;
	constexpr size_t nBlocks = 100;
	constexpr size_t blockSize = NVType::blockSize;
	constexpr size_t nValues = nBlocks * blockSize;

	std::mt19937 rng(42);
	std::uniform_real_distribution<float> dist(range_min, range_max);

	float mse = 0.0f;
	float max_abs_err = 0.0f;
	float sum_rel_err = 0.0f;
	size_t rel_err_count = 0;

	for (size_t b = 0; b < nBlocks; ++b) {
		float input[blockSize];
		float output[blockSize];
		for (size_t i = 0; i < blockSize; ++i) {
			input[i] = dist(rng);
		}

		NVType blk;
		blk.quantize(input, tensor_scale);
		blk.dequantize(output, tensor_scale);
		const float bound = e2m1_max_half_gap * float(blk.block_scale()) * tensor_scale * (1.0f + 1e-6f);

		for (size_t i = 0; i < blockSize; ++i) {
			float err = output[i] - input[i];
			float abs_err = std::fabs(err);
			if (!(abs_err <= bound)) {
				if (nrOfFailures++ < 5) std::cerr << "  FAIL " << name << ": " << input[i] << " -> " << output[i] << ", bound " << bound << '\n';
			}
			mse += err * err;
			if (abs_err > max_abs_err) max_abs_err = abs_err;
			if (std::fabs(input[i]) > 1e-10f) {
				sum_rel_err += abs_err / std::fabs(input[i]);
				++rel_err_count;
			}
		}
	}

	mse /= static_cast<float>(nValues);
	float rmse = std::sqrt(mse);
	float avg_rel_err = (rel_err_count > 0) ? sum_rel_err / static_cast<float>(rel_err_count) : 0.0f;

	std::cout << std::setw(15) << name
		<< " | range=[" << range_min << "," << range_max << "]"
		<< " | RMSE=" << std::scientific << std::setprecision(3) << rmse
		<< " | MaxErr=" << max_abs_err
		<< " | AvgRelErr=" << std::fixed << std::setprecision(4) << avg_rel_err
		<< '\n';
	return nrOfFailures;
}

// measure mxblock quantization error for comparison; returns the number of elements past the bound
template<typename MXType>
int measure_mxblock_error(const std::string& name, float range_min, float range_max) {
	int nrOfFailures = 0;
	constexpr size_t nBlocks = 100;
	constexpr size_t blockSize = MXType::blockSize;
	constexpr size_t nValues = nBlocks * blockSize;

	std::mt19937 rng(42);
	std::uniform_real_distribution<float> dist(range_min, range_max);

	float mse = 0.0f;
	float max_abs_err = 0.0f;
	float sum_rel_err = 0.0f;
	size_t rel_err_count = 0;

	for (size_t b = 0; b < nBlocks; ++b) {
		float input[blockSize];
		float output[blockSize];
		for (size_t i = 0; i < blockSize; ++i) {
			input[i] = dist(rng);
		}

		MXType blk;
		blk.quantize(input);
		blk.dequantize(output);
		// a power-of-two scale puts amax in the element's top binade or below: an element past
		// elem_max clamps by less than one gap, and the rounding is at most the widest half gap
		const float bound = 2.0f * e2m1_max_half_gap * blk.scale().to_float() * (1.0f + 1e-6f);

		for (size_t i = 0; i < blockSize; ++i) {
			float err = output[i] - input[i];
			float abs_err = std::fabs(err);
			if (!(abs_err <= bound)) {
				if (nrOfFailures++ < 5) std::cerr << "  FAIL " << name << ": " << input[i] << " -> " << output[i] << ", bound " << bound << '\n';
			}
			mse += err * err;
			if (abs_err > max_abs_err) max_abs_err = abs_err;
			if (std::fabs(input[i]) > 1e-10f) {
				sum_rel_err += abs_err / std::fabs(input[i]);
				++rel_err_count;
			}
		}
	}

	mse /= static_cast<float>(nValues);
	float rmse = std::sqrt(mse);
	float avg_rel_err = (rel_err_count > 0) ? sum_rel_err / static_cast<float>(rel_err_count) : 0.0f;

	std::cout << std::setw(15) << name
		<< " | range=[" << range_min << "," << range_max << "]"
		<< " | RMSE=" << std::scientific << std::setprecision(3) << rmse
		<< " | MaxErr=" << max_abs_err
		<< " | AvgRelErr=" << std::fixed << std::setprecision(4) << avg_rel_err
		<< '\n';
	return nrOfFailures;
}

int main()
try {
	using namespace sw::universal;

	std::string test_suite = "nvblock quantization error analysis";
	int nrOfFailedTestCases = 0;

	std::cout << "+---------    NVFP4 vs MXFP4 Quantization Error Comparison   --------+\n";
	std::cout << "nvfp4: e2m1 elements, e4m3 block scale, block=16\n";
	std::cout << "mxfp4: e2m1 elements, e8m0 block scale, block=32\n\n";

	// Test with [-1, 1] range (typical neural network activations)
	std::cout << "--- Range [-1.0, 1.0] (typical activations) ---\n";
	nrOfFailedTestCases += measure_nvblock_error<nvfp4>("nvfp4 (e2m1)", -1.0f, 1.0f);
	nrOfFailedTestCases += measure_mxblock_error<mxfp4>("mxfp4 (e2m1)", -1.0f, 1.0f);

	std::cout << '\n';

	// Test with [-10, 10] range (larger activations)
	std::cout << "--- Range [-10.0, 10.0] (larger activations) ---\n";
	nrOfFailedTestCases += measure_nvblock_error<nvfp4>("nvfp4 (e2m1)", -10.0f, 10.0f);
	nrOfFailedTestCases += measure_mxblock_error<mxfp4>("mxfp4 (e2m1)", -10.0f, 10.0f);

	std::cout << '\n';

	// Test with [0.001, 100] range (wide dynamic range)
	std::cout << "--- Range [0.001, 100.0] (wide dynamic range) ---\n";
	nrOfFailedTestCases += measure_nvblock_error<nvfp4>("nvfp4 (e2m1)", 0.001f, 100.0f);
	nrOfFailedTestCases += measure_mxblock_error<mxfp4>("mxfp4 (e2m1)", 0.001f, 100.0f);

	std::cout << '\n';

	// Test with tensor_scale != 1 to show the two-level scaling
	std::cout << "--- Range [-1.0, 1.0] with tensor_scale=100.0 ---\n";
	nrOfFailedTestCases += measure_nvblock_error<nvfp4>("nvfp4 (ts=100)", -1.0f, 1.0f, 100.0f);
	nrOfFailedTestCases += measure_mxblock_error<mxfp4>("mxfp4 (no ts)", -1.0f, 1.0f);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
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
	std::cerr << "caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
