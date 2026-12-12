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

	// TypeAdvisor's table agrees with numeric_limits (it was typed in by hand, and five entries
	// were wrong)
	template<typename T>
	int VerifyAdvisorRow(const TypeAdvisor& advisor, const std::string& name, bool reportTestCases) {
		for (const auto& t : advisor.knownTypes()) {
			if (t.name != name) continue;
			using L = std::numeric_limits<T>;
			int nrOfFailedTests = 0;
			nrOfFailedTests += check(t.max_value == double(L::max()), name + " max " + std::to_string(t.max_value), reportTestCases);
			nrOfFailedTests += check(t.min_positive == double(L::min()), name + " min " + std::to_string(t.min_positive), reportTestCases);
			nrOfFailedTests += check(t.epsilon == double(L::epsilon()), name + " epsilon " + std::to_string(t.epsilon), reportTestCases);
			return nrOfFailedTests;
		}
		return check(false, name + " is not in the advisor's table", reportTestCases);
	}

	int VerifyTypeAdvisorTable(bool reportTestCases) {
		TypeAdvisor advisor;
		int nrOfFailedTests = 0;
		nrOfFailedTests += VerifyAdvisorRow<posit<8, 0>>(advisor, "posit<8,0>", reportTestCases);
		nrOfFailedTests += VerifyAdvisorRow<posit<32, 2>>(advisor, "posit<32,2>", reportTestCases);
		nrOfFailedTests += VerifyAdvisorRow<posit<64, 3>>(advisor, "posit<64,3>", reportTestCases);
		nrOfFailedTests += VerifyAdvisorRow<lns<16, 8>>(advisor, "lns<16,8>", reportTestCases);
		nrOfFailedTests += VerifyAdvisorRow<cfloat<16, 5, std::uint16_t, true, false, false>>(advisor, "half (cfloat<16,5>)", reportTestCases);
		nrOfFailedTests += VerifyAdvisorRow<double>(advisor, "double (cfloat<64,11>)", reportTestCases);
		// a range past double's is clamped to double's, never inf or 0
		for (const auto& t : advisor.knownTypes()) {
			nrOfFailedTests += check(std::isfinite(t.max_value) && t.min_positive > 0.0, t.name + " range is not finite", reportTestCases);
		}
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
