// test_analysis_recommenders.cpp: the recommendations of range_analyzer, TypeAdvisor and
// PrecisionConfigGenerator, scaleTracker::clear() and precision-limit tables (#2203)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/utility/range_analyzer.hpp>
#include <universal/utility/type_advisor.hpp>
#include <universal/utility/precision_config_generator.hpp>
#include <universal/utility/pareto_explorer.hpp>
#include <universal/utility/scale_tracker.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	int check(bool ok, const std::string& what, bool reportTestCases) {
		if (ok) return 0;
		if (reportTestCases) std::cerr << "FAIL: " << what << '\n';
		return 1;
	}

	// range_analyzer::recommendPrecision picks a type whose exponent range holds the data: data
	// in [1e-300, 1e300] got "bfloat16 (cfloat<16,8>) or posit<16,2>" because the exponent bits
	// it computed were never used, and any 32-bit answer was float
	int VerifyRangeAnalyzerRecommendation(bool reportTestCases) {
		int nrOfFailedTests = 0;
		{
			range_analyzer<double> ra;
			ra.observe(1e-300); ra.observe(1.0); ra.observe(1e300);
			auto rec = ra.recommendPrecision();
			nrOfFailedTests += check(rec.min_exponent_bits == 11, "[1e-300,1e300] needs 11 exponent bits, got " + std::to_string(rec.min_exponent_bits), reportTestCases);
			nrOfFailedTests += check(rec.recommended_bits == 64 && rec.type_suggestion.find("double") != std::string::npos,
				"[1e-300,1e300] -> double, got " + rec.type_suggestion, reportTestCases);
		}
		{
			// float's range, 2^-126 .. 2^127, but past bfloat16's 16-bit precision: float
			range_analyzer<double> ra;
			ra.observe(1e-37); ra.observe(1e38);
			auto rec = ra.recommendPrecision();
			nrOfFailedTests += check(rec.min_exponent_bits == 8, "[1e-37,1e38] needs 8 exponent bits, got " + std::to_string(rec.min_exponent_bits), reportTestCases);
			nrOfFailedTests += check(rec.type_suggestion.find("cfloat<16,8,") != std::string::npos, "[1e-37,1e38] -> bfloat16, got " + rec.type_suggestion, reportTestCases);
		}
		{
			// a subnormal double: 12 exponent bits for normal coverage, but double holds it as a
			// subnormal, down to 2^-1074
			range_analyzer<double> ra;
			ra.observe(std::numeric_limits<double>::denorm_min()); ra.observe(1e300);
			auto rec = ra.recommendPrecision();
			nrOfFailedTests += check(rec.min_exponent_bits == 12, "[denorm_min,1e300] needs 12 normal exponent bits, got " + std::to_string(rec.min_exponent_bits), reportTestCases);
			nrOfFailedTests += check(rec.type_suggestion.find("double") != std::string::npos, "[denorm_min,1e300] -> double (subnormals), got " + rec.type_suggestion, reportTestCases);
		}
		{
			// a narrow span keeps the 23 fraction bits of the heuristic: float
			range_analyzer<double> ra;
			ra.observe(1.0); ra.observe(3.0);
			auto rec = ra.recommendPrecision();
			nrOfFailedTests += check(rec.type_suggestion.find("float") == 0, "[1,3] -> float, got " + rec.type_suggestion, reportTestCases);
			nrOfFailedTests += check(!rec.needs_subnormals, "[1,3] needs no subnormals", reportTestCases);
		}
		{
			// [2^-24, 2^-9]: normal doubles, but 2^-24 is a half subnormal. The suggestion must name
			// a cfloat with subnormals (cfloat<16,5> has none and flushes 2^-24 to zero), and say
			// that subnormals are needed
			range_analyzer<double> ra;
			ra.observe(std::ldexp(1.0, -24)); ra.observe(std::ldexp(1.0, -9));
			auto rec = ra.recommendPrecision();
			nrOfFailedTests += check(rec.type_suggestion.find("cfloat<16,5,uint16_t,true>") != std::string::npos, "[2^-24,2^-9] -> half with subnormals, got " + rec.type_suggestion, reportTestCases);
			nrOfFailedTests += check(rec.needs_subnormals, "[2^-24,2^-9] needs half's subnormals", reportTestCases);
		}
		{
			// the top binade is not all finite: half reaches 65504, not 65535
			range_analyzer<double> ok, over;
			ok.observe(2.0); ok.observe(65504.0);
			over.observe(2.0); over.observe(65535.0);
			nrOfFailedTests += check(ok.recommendPrecision().type_suggestion.find("half") == 0, "[2,65504] -> half, got " + ok.recommendPrecision().type_suggestion, reportTestCases);
			nrOfFailedTests += check(over.recommendPrecision().type_suggestion.find("half") != 0, "[2,65535] is past half's maxpos, got " + over.recommendPrecision().type_suggestion, reportTestCases);
		}
		{
			// a double subnormal recommended as double still needs double's subnormals
			range_analyzer<double> ra;
			ra.observe(std::numeric_limits<double>::denorm_min()); ra.observe(1e300);
			nrOfFailedTests += check(ra.recommendPrecision().needs_subnormals, "[denorm_min,1e300] needs subnormals", reportTestCases);
		}
		return nrOfFailedTests;
	}

	// TypeAdvisor's table holds the types' ranges and precision (it was typed in by hand, and five
	// entries were wrong, #2203). The table is built from numeric_limits since then, so the expected
	// values here are independent constants, not numeric_limits again (#2260).
	// tol: the relative tolerance; lns<16,8>'s epsilon() is (1 + ulp) - 1 rounded to an lns value,
	// within one step 2^(1/256) of 2^(1/256) - 1
	struct AdvisorRow { const char* name; double max, min, eps, sub, tol; };

	int VerifyTypeAdvisorTable(bool reportTestCases) {
		TypeAdvisor advisor;
		int nrOfFailedTests = 0;
		const double lnsStep = 1.0 / 256.0;   // lns<16,8>: 8 fraction bits of the exponent
		const AdvisorRow rows[] = {
			{ "half (cfloat<16,5>)",     65504.0,                   0x1p-14,   0x1p-10, 0x1p-24, 1e-14 },
			{ "bfloat16 (cfloat<16,8>)", 0x1.fep+127,               0x1p-126,  0x1p-7,  0x1p-133, 1e-14 },
			{ "float (cfloat<32,8>)",    0x1.fffffep+127,           0x1p-126,  0x1p-23, 0x1p-149, 1e-14 },
			{ "double (cfloat<64,11>)",  0x1.fffffffffffffp+1023,   0x1p-1022, 0x1p-52, 0x1p-1074, 1e-14 },
			{ "posit<8,0>",              0x1p+6,                    0x1p-6,    0x1p-5,  0x1p-6, 1e-14 },
			{ "posit<16,1>",             0x1p+28,                   0x1p-28,   0x1p-12, 0x1p-28, 1e-14 },
			{ "posit<32,2>",             0x1p+120,                  0x1p-120,  0x1p-27, 0x1p-120, 1e-14 },
			{ "posit<64,3>",             0x1p+496,                  0x1p-496,  0x1p-58, 0x1p-496, 1e-14 },
			{ "fixpnt<16,8>",            128.0 - 0x1p-8,            0x1p-8,    0x1p-8,  0x1p-8, 1e-14 },
			{ "lns<16,8>",               std::exp2(64.0 - lnsStep), std::exp2(-64.0 + lnsStep), std::exp2(lnsStep) - 1.0, std::exp2(-64.0 + lnsStep), std::exp2(lnsStep) - 1.0 },
		};
		auto close = [](double a, double b, double tol) { return std::abs(a - b) <= std::abs(b) * tol; };
		for (const auto& row : rows) {
			bool found = false;
			for (const auto& t : advisor.knownTypes()) {
				if (t.name != row.name) continue;
				found = true;
				const std::string n = row.name;
				nrOfFailedTests += check(close(t.max_value, row.max, row.tol), n + " max " + std::to_string(t.max_value), reportTestCases);
				nrOfFailedTests += check(close(t.min_positive, row.min, row.tol), n + " min", reportTestCases);
				nrOfFailedTests += check(close(t.epsilon, row.eps, row.tol), n + " epsilon " + std::to_string(t.epsilon), reportTestCases);
				nrOfFailedTests += check(close(t.min_subnormal, row.sub, row.tol), n + " smallest subnormal", reportTestCases);
			}
			nrOfFailedTests += check(found, std::string(row.name) + " is in the advisor's table", reportTestCases);
		}
		// a range past double's is clamped to double's, never inf or 0
		for (const auto& t : advisor.knownTypes()) {
			nrOfFailedTests += check(std::isfinite(t.max_value) && t.min_positive > 0.0, t.name + " range is not finite", reportTestCases);
		}
		return nrOfFailedTests;
	}

	// TypeAdvisor's range check: the largest magnitude of negative data, and data below a type's
	// denorm_min (#2260). {-1e10, -1} has maxValue() -1, so half, posit<8,0> and fixpnt<16,8> met
	// its range; 1e-50 passed for any type with subnormals.
	int VerifyTypeAdvisorRange(bool reportTestCases) {
		int nrOfFailedTests = 0;
		TypeAdvisor advisor;
		auto meets = [&](const range_analyzer<double>& ra, const std::string& name) {
			for (const auto& rec : advisor.recommend(ra)) if (rec.type.name == name) return rec.meets_range;
			return false;
		};
		{
			range_analyzer<double> ra;
			ra.observe(-1e10); ra.observe(-1.0);
			for (const char* n : { "half (cfloat<16,5>)", "posit<8,0>", "fixpnt<16,8>", "posit<16,1>" }) {
				nrOfFailedTests += check(!meets(ra, n), std::string(n) + " does not cover {-1e10, -1}", reportTestCases);
			}
			nrOfFailedTests += check(meets(ra, "float (cfloat<32,8>)"), "float covers {-1e10, -1}", reportTestCases);
		}
		{
			range_analyzer<double> ra;
			ra.observe(1e-50); ra.observe(1.0);
			for (const char* n : { "half (cfloat<16,5>)", "bfloat16 (cfloat<16,8>)", "float (cfloat<32,8>)" }) {
				nrOfFailedTests += check(!meets(ra, n), std::string(n) + " does not cover 1e-50", reportTestCases);
			}
			nrOfFailedTests += check(meets(ra, "double (cfloat<64,11>)"), "double covers 1e-50", reportTestCases);
		}
		{
			// a subnormal of float itself is covered by float's subnormals
			range_analyzer<double> ra;
			ra.observe(1e-40); ra.observe(1.0);
			nrOfFailedTests += check(meets(ra, "float (cfloat<32,8>)"), "float covers 1e-40 with its subnormals", reportTestCases);
			nrOfFailedTests += check(!meets(ra, "posit<32,2>"), "posit<32,2> (minpos 2^-120) does not cover 1e-40", reportTestCases);
		}
		return nrOfFailedTests;
	}

	// recommendMixedPrecision under a tight energy budget: the compute type was the budget's
	// choice, posit<8,0> at 0.031, and the input guard copied it into the inputs (#2260)
	int VerifyMixedPrecisionBudget(bool reportTestCases) {
		int nrOfFailedTests = 0;
		for (double budget : { 0.05, 0.2, 0.45 }) {
			auto r = recommendMixedPrecision("gemm", 1e-7, budget);
			nrOfFailedTests += check(r.compute_precision.relative_accuracy <= 1e-5,
				"budget " + std::to_string(budget) + ": compute " + r.compute_precision.name + " meets 100x the accuracy", reportTestCases);
			nrOfFailedTests += check(r.input_precision.relative_accuracy <= 1e-5,
				"budget " + std::to_string(budget) + ": input " + r.input_precision.name + " meets 100x the accuracy", reportTestCases);
		}
		// a loose accuracy keeps the budget's cheap compute type
		auto loose = recommendMixedPrecision("gemm", 1e-1, 0.05);
		nrOfFailedTests += check(loose.compute_precision.relative_accuracy > 1e-3,
			"a loose accuracy keeps a cheap compute type, got " + loose.compute_precision.name, reportTestCases);
		return nrOfFailedTests;
	}

	// PrecisionConfigGenerator: "no type qualifies" is not float
	int VerifyConfigGeneratorFallbacks(bool reportTestCases) {
		int nrOfFailedTests = 0;
		{
			// no type has 1e-17 accuracy (posit<64,3> is 3.5e-18, and the accumulator asks 1e-20):
			// the accumulator was float under a posit<64,3> output
			PrecisionConfigGenerator gen;
			gen.setAccuracyRequirement(1e-17);
			auto cfg = gen.generateConfig();
			nrOfFailedTests += check(cfg.output_type == "sw::universal::posit<64,3>", "1e-17 output is posit<64,3>, got " + cfg.output_type, reportTestCases);
			nrOfFailedTests += check(cfg.accumulator_type == "sw::universal::posit<64,3>", "1e-17 accumulator is the most accurate type, got " + cfg.accumulator_type, reportTestCases);
			nrOfFailedTests += check(cfg.meets_accuracy, "posit<64,3> meets 1e-17", reportTestCases);
		}
		{
			// 1e-19: nothing meets it, and the config says so
			PrecisionConfigGenerator gen;
			gen.setAccuracyRequirement(1e-19);
			auto cfg = gen.generateConfig();
			nrOfFailedTests += check(!cfg.meets_accuracy, "1e-19 is reported as unmet", reportTestCases);
			nrOfFailedTests += check(cfg.output_type != "float", "1e-19 output is not float", reportTestCases);
		}
		{
			// an energy budget below every type: flagged over budget (it was float at 1.169). The
			// compute and input roles still meet their guard, 100x the 1e-7 accuracy: the budget's
			// own choice, posit<8,0> at 0.125, is refused for both
			PrecisionConfigGenerator gen;
			gen.setEnergyBudget(0.05);
			auto cfg = gen.generateConfig();
			nrOfFailedTests += check(!cfg.meets_energy_budget, "0.05 budget is reported as unmet", reportTestCases);
			nrOfFailedTests += check(cfg.compute_type != "sw::universal::posit<8,0>", "0.05 budget compute meets the accuracy guard, got " + cfg.compute_type, reportTestCases);
			nrOfFailedTests += check(cfg.input_type != "sw::universal::posit<8,0>", "0.05 budget input meets the input accuracy guard, got " + cfg.input_type, reportTestCases);
			// a budget whose choice meets the guard keeps it: 1e-1 accuracy, guard 10
			PrecisionConfigGenerator loose;
			loose.setEnergyBudget(0.05);
			loose.setAccuracyRequirement(1e-1);
			auto lc = loose.generateConfig();
			nrOfFailedTests += check(lc.compute_type == "sw::universal::posit<8,0>", "a loose accuracy keeps the cheapest compute type, got " + lc.compute_type, reportTestCases);
		}
		{
			// a default-constructed config is float, whose 1.2e-7 misses its own 1e-7 requirement
			MixedPrecisionConfig def;
			nrOfFailedTests += check(!def.meets_accuracy, "a default MixedPrecisionConfig does not claim to meet 1e-7 with float", reportTestCases);
		}
		{
			// the default request is met
			PrecisionConfigGenerator gen;
			auto cfg = gen.generateConfig();
			nrOfFailedTests += check(cfg.meets_accuracy && cfg.meets_energy_budget, "the default config meets its requirements: " + cfg.rationale, reportTestCases);
		}
		return nrOfFailedTests;
	}

	// scaleTracker::clear() zeroes the counts and keeps the bins: it emptied the vector, so the
	// next incr() wrote out of bounds, and the underflow and overflow counts survived
	int VerifyScaleTrackerClear(bool reportTestCases) {
		int nrOfFailedTests = 0;
		scaleTracker t(-4, 4);
		t.incr(-10); t.incr(0); t.incr(0); t.incr(3); t.incr(10);
		nrOfFailedTests += check(t.count(0) == 2 && t.count(3) == 1 && t.underflowCount() == 1 && t.overflowCount() == 1, "counts before clear", reportTestCases);
		t.clear();
		nrOfFailedTests += check(t.bins() == 9, "clear keeps the 9 bins, has " + std::to_string(t.bins()), reportTestCases);
		nrOfFailedTests += check(t.count(0) == 0 && t.underflowCount() == 0 && t.overflowCount() == 0, "clear zeroes every count", reportTestCases);
		t.incr(0); t.incr(-4); t.incr(4);
		nrOfFailedTests += check(t.count(0) == 1 && t.count(-4) == 1 && t.count(4) == 1, "incr after clear counts again", reportTestCases);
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

	std::string test_suite  = "analysis recommenders";
	std::string test_tag    = "recommenders";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	PrecisionConfigGenerator gen;
	gen.setEnergyBudget(0.05);
	gen.report(std::cout);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyRangeAnalyzerRecommendation(reportTestCases), test_tag, "range_analyzer recommendation");
	nrOfFailedTestCases += ReportTestResult(VerifyTypeAdvisorTable(reportTestCases), test_tag, "TypeAdvisor table");
	nrOfFailedTestCases += ReportTestResult(VerifyTypeAdvisorRange(reportTestCases), test_tag, "TypeAdvisor range of negative and tiny data");
	nrOfFailedTestCases += ReportTestResult(VerifyMixedPrecisionBudget(reportTestCases), test_tag, "recommendMixedPrecision under a budget");
	nrOfFailedTestCases += ReportTestResult(VerifyConfigGeneratorFallbacks(reportTestCases), test_tag, "config generator fallbacks");
	nrOfFailedTestCases += ReportTestResult(VerifyScaleTrackerClear(reportTestCases), test_tag, "scaleTracker clear");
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
