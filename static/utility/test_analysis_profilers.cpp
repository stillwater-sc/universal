// test_analysis_profilers.cpp: PGOOptimizer, ParetoExplorer, AlgorithmProfiler and Autotuner on
// the repros of the area-14 sweep (#2203). None of these headers had a regression test.
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include <universal/utility/pgo_energy.hpp>
#include <universal/utility/pareto_explorer.hpp>
#include <universal/utility/algorithm_profiler.hpp>
#include <universal/utility/autotuner.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	int check(bool ok, const std::string& what, bool reportTestCases) {
		if (ok) return 0;
		if (reportTestCases) std::cerr << "FAIL: " << what << '\n';
		return 1;
	}

	// PGOOptimizer::recommend answered FP32 "within budget" whenever nothing cheaper qualified
	int VerifyPgoRecommend(bool reportTestCases) {
		int nrOfFailedTests = 0;
		PGOOptimizer opt;
		const std::vector<std::pair<std::string, unsigned>> all = { {"FP16", 16}, {"FP32", 32}, {"FP64", 64} };
		{
			// 1e-12 needs 40 bits: FP64, over a budget of 1.0 (factor 2.0)
			auto r = opt.recommend(1e-12, 1.0, all);
			nrOfFailedTests += check(r.precision == "FP64" && r.meets_accuracy && !r.meets_energy_budget,
				"1e-12 at budget 1.0 -> FP64 over budget, got " + r.precision, reportTestCases);
		}
		{
			// FP32 is not a candidate
			auto r = opt.recommend(1e-3, 1.0, { {"FP16", 16}, {"FP64", 64} });
			nrOfFailedTests += check(r.precision == "FP16" && r.meets_accuracy && r.meets_energy_budget,
				"1e-3 without FP32 -> FP16, got " + r.precision, reportTestCases);
		}
		{
			// nothing meets 1e-30: the widest candidate, flagged
			auto r = opt.recommend(1e-30, 10.0, all);
			nrOfFailedTests += check(r.precision == "FP64" && !r.meets_accuracy, "1e-30 -> FP64, accuracy unmet, got " + r.precision, reportTestCases);
		}
		{
			// both met: the cheapest
			auto r = opt.recommend(1e-3, 1.0, all);
			nrOfFailedTests += check(r.precision == "FP16" && r.meets_accuracy && r.meets_energy_budget, "1e-3 -> FP16, got " + r.precision, reportTestCases);
		}
		{
			// the accuracy is met by the candidate's epsilon, not by its total bits: FP16 (16 bits
			// for 1e-4's 14) met 1e-4 with an epsilon of 9.8e-4 (#2260)
			auto r = opt.recommend(1e-4, 1.0, { {"FP16", 16}, {"FP32", 32} });
			nrOfFailedTests += check(r.precision == "FP32" && r.meets_accuracy, "1e-4 -> FP32, got " + r.precision, reportTestCases);
			auto p = opt.recommend(1e-3, 10.0, { {"posit<8,0>", 8}, {"posit<16,1>", 16} });
			nrOfFailedTests += check(p.precision == "posit<16,1>" && p.meets_accuracy, "1e-3 -> posit<16,1> (eps 2^-12), got " + p.precision, reportTestCases);
			auto b = opt.recommend(1e-2, 10.0, { {"BF16", 16} });
			nrOfFailedTests += check(b.meets_accuracy, "BF16 (eps 2^-7) meets 1e-2", reportTestCases);
			auto b3 = opt.recommend(1e-3, 10.0, { {"BF16", 16} });
			nrOfFailedTests += check(!b3.meets_accuracy, "BF16 (eps 2^-7) does not meet 1e-3", reportTestCases);
			nrOfFailedTests += check(PGOOptimizer::candidate_epsilon("cfloat<16,5>", 16) == std::ldexp(1.0, -10)
				&& PGOOptimizer::candidate_epsilon("posit<32,2>", 32) == std::ldexp(1.0, -27)
				&& PGOOptimizer::candidate_epsilon("FP64", 64) == std::ldexp(1.0, -52), "candidate epsilons", reportTestCases);
			// names that contain FLOAT take their own epsilon, not binary32's (CodeRabbit on #2260)
			nrOfFailedTests += check(PGOOptimizer::candidate_epsilon("bfloat16", 16) == std::ldexp(1.0, -7)
				&& PGOOptimizer::candidate_epsilon("float16", 16) == std::ldexp(1.0, -10)
				&& PGOOptimizer::candidate_epsilon("float64", 64) == std::ldexp(1.0, -52)
				&& PGOOptimizer::candidate_epsilon("float8_e5m2", 8) == std::ldexp(1.0, -2)
				&& PGOOptimizer::candidate_epsilon("float8_e4m3", 8) == std::ldexp(1.0, -3)
				&& PGOOptimizer::candidate_epsilon("float", 32) == std::ldexp(1.0, -23)
				&& PGOOptimizer::candidate_epsilon("TF32", 19) == std::ldexp(1.0, -10), "candidate epsilons of FLOAT names", reportTestCases);
			nrOfFailedTests += check(!opt.recommend(1e-4, 10.0, {{"bfloat16", 16}}).meets_accuracy, "bfloat16 misses 1e-4", reportTestCases);
		}
		{
			auto r = opt.recommend(1e-3, 1.0, {});
			nrOfFailedTests += check(!r.meets_accuracy && !r.meets_energy_budget && r.bit_width == 0, "no candidates -> nothing met", reportTestCases);
		}
		return nrOfFailedTests;
	}

	// ParetoExplorer: GEMM honours the budget and the shape, mixed precision never sums the 1e9
	// sentinel, and plotFrontier survives degenerate sizes
	int VerifyPareto(bool reportTestCases) {
		int nrOfFailedTests = 0;
		{
			// a budget of 0.1 returned INT16 at 0.15; posit<8,0> (0.07) meets 1e-1 within it
			auto r = recommendGEMMPrecision(256, 256, 256, 1e-1, 0.1);
			const double e = gemmEnergyFactor(r, 256, 256, 256);
			nrOfFailedTests += check(e <= 0.1, "GEMM at budget 0.1 got " + r.name + " at " + std::to_string(e), reportTestCases);
		}
		{
			// the shape enters: a skinny, memory-bound GEMM (K = 1) weighs bytes, a cube weighs FMAs
			PrecisionConfig fp32("FP32", 32, 1.2e-7, 1.0, 1.0);
			PrecisionConfig wideBytes("X", 32, 1.2e-7, 0.5, 2.0);   // cheap FMAs, expensive bytes
			nrOfFailedTests += check(gemmEnergyFactor(fp32, 64, 64, 64) == 1.0, "FP32 is 1.0", reportTestCases);
			nrOfFailedTests += check(gemmEnergyFactor(wideBytes, 1024, 1024, 1024) < 1.0 && gemmEnergyFactor(wideBytes, 1024, 1024, 1) > 1.0,
				"the GEMM energy depends on M, N, K", reportTestCases);
		}
		{
			auto r = recommendMixedPrecision("dot", 1e-19, 1.0);
			nrOfFailedTests += check(r.estimated_energy_factor < 100.0, "unmet accuracy summed the 1e9 sentinel: " + std::to_string(r.estimated_energy_factor), reportTestCases);
			nrOfFailedTests += check(r.output_precision.name != "unknown", "unmet accuracy falls back to a real type", reportTestCases);
		}
		{
			ParetoExplorer explorer;
			explorer.addConfiguration(PrecisionConfig("exact", 64, 0.0, 2.0));   // accuracy 0: log10(0) = -inf
			std::ostringstream os;
			explorer.plotFrontier(os, 60, 20);
			explorer.plotFrontier(os, 4, 0);   // width < 12 and height 0
			nrOfFailedTests += check(!os.str().empty(), "plotFrontier renders", reportTestCases);
		}
		{
			// one infinite energy: max_energy became inf and every finite point was drawn at x = 0
			ParetoExplorer explorer;
			explorer.addConfiguration(PrecisionConfig("unbounded", 16, 1e-4, std::numeric_limits<double>::infinity()));
			auto markerColumns = [](const std::string& plot) {
				std::set<std::size_t> cols;
				std::istringstream in(plot);
				std::string line;
				while (std::getline(in, line)) {
					if (line.size() < 6 || line[5] != '|') continue;   // a grid row: "High |", "     |", "Low  |"
					for (std::size_t c = 6; c < line.size(); ++c) if (line[c] != ' ') cols.insert(c - 6);
				}
				return cols.size();
			};
			std::ostringstream f, b;
			explorer.plotFrontier(f, 60, 20);
			explorer.plotBandwidth(b, 60, 15);
			nrOfFailedTests += check(markerColumns(f.str()) > 2, "plotFrontier spreads finite energies past an infinite one, columns " + std::to_string(markerColumns(f.str())), reportTestCases);
			nrOfFailedTests += check(markerColumns(b.str()) > 2, "plotBandwidth spreads finite energies past an infinite one, columns " + std::to_string(markerColumns(b.str())), reportTestCases);
		}
		return nrOfFailedTests;
	}

	// AlgorithmProfiler: 4-bit elements are packed two to a byte, not 0 bytes
	int VerifySubByteProfiles(bool reportTestCases) {
		int nrOfFailedTests = 0;
		auto g4 = AlgorithmProfiler::profileGEMM(64, 64, 64, "e2m1", 4);
		auto g8 = AlgorithmProfiler::profileGEMM(64, 64, 64, "fp8", 8);
		nrOfFailedTests += check(g4.bytes_read == g8.bytes_read / 2 && g4.bytes_read > 0, "4-bit GEMM reads half of 8-bit, got " + std::to_string(g4.bytes_read), reportTestCases);
		nrOfFailedTests += check(g4.memory_energy_pj > 0.0 && g4.ops_per_byte > 0.0, "4-bit GEMM memory energy and intensity are nonzero", reportTestCases);
		auto d4 = AlgorithmProfiler::profileDotProduct(1001, "e2m1", 4);
		nrOfFailedTests += check(d4.bytes_read == 2 * 501, "4-bit dot of 1001 reads 2 x 501 bytes, got " + std::to_string(d4.bytes_read), reportTestCases);
		auto v4 = AlgorithmProfiler::profileGEMV(10, 10, "e2m1", 4);
		nrOfFailedTests += check(v4.bytes_read == 50 + 5 && v4.bytes_written == 5, "4-bit GEMV bytes", reportTestCases);
		nrOfFailedTests += check(packedBytes(3, 4) == 2 && packedBytes(8, 1) == 1 && packedBytes(2, 32) == 8, "packedBytes rounds up", reportTestCases);
		return nrOfFailedTests;
	}

	// Autotuner: count = 1 inputs, untimed points, ulp error relative to |ref|, and an FP64 row
	// measured against a wider reference
	int VerifyAutotuner(bool reportTestCases) {
		int nrOfFailedTests = 0;
		{
			auto a = Autotuner::generateTestInputs(2.0, 5.0, 1);
			auto b = Autotuner::generateLogTestInputs(2.0, 5.0, 1);
			nrOfFailedTests += check(a.size() == 1 && a[0] == 2.0 && b.size() == 1 && b[0] == 2.0, "count = 1 gives the start value", reportTestCases);
		}
		Autotuner tuner;
		tuner.enableTiming(false);
		tuner.setAccuracyRequirement(1e-6);
		// 1/3 is inexact in double: the FP64 row has a real, tiny error against a dd reference
		auto inputs = Autotuner::generateTestInputs(1.0, 1000.0, 50);
		auto result = tuner.tuneUnaryFunction("third", [](auto x) { return x / decltype(x)(3); }, inputs);
		for (const auto& pt : result.all_points) {
			nrOfFailedTests += check(pt.execution_time_ns == 0.0, pt.precision_name + " untimed point has time 0", reportTestCases);
			// a correctly rounded division is within half an ulp of the reference's magnitude for
			// IEEE types; the old ulp error grew with |ref| up to 1000 x that
			if (pt.precision_name == "FP32" || pt.precision_name == "FP16") {
				nrOfFailedTests += check(pt.mean_ulp_error <= 1.0, pt.precision_name + " mean ulp error " + std::to_string(pt.mean_ulp_error), reportTestCases);
			}
			if (pt.precision_name == "FP64") {
				nrOfFailedTests += check(pt.relative_error > 0.0 && pt.relative_error < 2.3e-16,
					"FP64 error is measured against dd: " + std::to_string(pt.relative_error), reportTestCases);
			}
		}
		{
			// a reduction whose exact result is 0: a nonzero result has no relative error to hide behind
			Autotuner cancel;
			cancel.enableTiming(false);
			cancel.setAccuracyRequirement(1e-6);
			const double A = std::ldexp(1.0, 54), B = 33554433.0;
			std::vector<std::vector<double>> vecs{ { A, B, -A, -B } };
			auto sum = [](const auto& v) {
				using T = typename std::decay_t<decltype(v)>::value_type;
				T s(0);
				for (const auto& x : v) s += x;
				return s;
			};
			auto r = cancel.tuneReduction("cancel", sum, vecs);
			for (const auto& pt : r.all_points) {
				// dd sums to 0 exactly; double gets -1 and float -2^25
				if (pt.precision_name == "FP64" || pt.precision_name == "FP32") {
					nrOfFailedTests += check(!pt.meets_accuracy && std::isinf(pt.relative_error), pt.precision_name + "'s nonzero sum against a zero reference fails, error " + std::to_string(pt.relative_error), reportTestCases);
				}
			}
		}
		{
			// a NaN result is wrong, not exact: x^5 / x^5 in FP16 is inf / inf, whose NaN error was
			// folded with std::max and dropped, so FP16 met any accuracy (#2260)
			Autotuner nan;
			nan.enableTiming(false);
			nan.setAccuracyRequirement(1e-2);
			auto x5 = [](auto x) { auto p = x * x * x * x * x; return p / p; };
			auto u = nan.tuneUnaryFunction("x^5/x^5", x5, { 1000.0, 2000.0 });
			for (const auto& pt : u.all_points) {
				if (pt.precision_name == "FP16") {
					nrOfFailedTests += check(!pt.meets_accuracy && std::isinf(pt.relative_error), "FP16 x^5/x^5 at 1000 is NaN: error inf, got " + std::to_string(pt.relative_error), reportTestCases);
				}
				if (pt.precision_name == "FP64") {
					nrOfFailedTests += check(pt.meets_accuracy, "FP64 x^5/x^5 at 1000 is 1", reportTestCases);
				}
			}
			std::vector<std::pair<double, double>> pairs{ { 1e5, 1e5 } };
			auto bin = nan.tuneBinaryFunction("ab/ab", [](auto a, auto b) { auto p = a * b; return p / p; }, pairs);
			for (const auto& pt : bin.all_points) {
				if (pt.precision_name == "FP16") {
					nrOfFailedTests += check(!pt.meets_accuracy && std::isinf(pt.relative_error), "FP16 ab/ab at 1e5 is NaN: error inf", reportTestCases);
				}
			}
			std::vector<std::vector<double>> vecs{ { 1e5, 1e5 } };
			auto red = nan.tuneReduction("x/x", [](const auto& v) {
				using T = typename std::decay_t<decltype(v)>::value_type;
				T p = v[0] * v[1];
				return p / p;
			}, vecs);
			for (const auto& pt : red.all_points) {
				if (pt.precision_name == "FP16") {
					nrOfFailedTests += check(!pt.meets_accuracy && std::isinf(pt.relative_error), "FP16 reduction to NaN: error inf", reportTestCases);
				}
			}
		}
		if constexpr (std::numeric_limits<long double>::max_exponent > 1024) {
			// a long double reference below double's range: 1e-200 * 1e-200 = 1e-400 is nonzero,
			// and FP64's 0 has relative error 1. The double magnitude test skipped it.
			Autotuner tiny;
			tiny.enableTiming(false);
			tiny.setAccuracyRequirement(1e-6);
			std::vector<std::pair<double, double>> pairs{ { 1e-200, 1e-200 } };
			auto r = tiny.tuneBinaryFunction<long double>("tiny", [](auto a, auto b) { return a * b; }, pairs);
			for (const auto& pt : r.all_points) {
				if (pt.precision_name == "FP64") {
					nrOfFailedTests += check(!pt.meets_accuracy && pt.relative_error == 1.0, "FP64's 0 against a 1e-400 reference has relative error 1, got " + std::to_string(pt.relative_error), reportTestCases);
				}
			}
			// the ulp error too: denorm_min * 0.5 = 2^-1075 in long double, 0 in double, which is
			// half of FP64's floor ulp (eps * min = 2^-1074); the difference narrowed to 0 first
			std::vector<std::pair<double, double>> half{ { std::numeric_limits<double>::denorm_min(), 0.5 } };
			auto h = tiny.tuneBinaryFunction<long double>("half", [](auto a, auto b) { return a * b; }, half);
			for (const auto& pt : h.all_points) {
				if (pt.precision_name == "FP64") {
					nrOfFailedTests += check(pt.mean_ulp_error == 0.5, "FP64's 0 against 2^-1075 is 0.5 ulp, got " + std::to_string(pt.mean_ulp_error), reportTestCases);
				}
			}
		}
		return nrOfFailedTests;
	}

}} // namespace sw::universal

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

	std::string test_suite  = "analysis profilers";
	std::string test_tag    = "profilers";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	ParetoExplorer explorer;
	explorer.plotFrontier(std::cout);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyPgoRecommend(reportTestCases), test_tag, "PGOOptimizer recommend");
	nrOfFailedTestCases += ReportTestResult(VerifyPareto(reportTestCases), test_tag, "ParetoExplorer");
	nrOfFailedTestCases += ReportTestResult(VerifySubByteProfiles(reportTestCases), test_tag, "sub-byte profiles");
	nrOfFailedTestCases += ReportTestResult(VerifyAutotuner(reportTestCases), test_tag, "Autotuner");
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
catch (const std::runtime_error& err) {
	std::cerr << "Caught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
