// classify.cpp: test suite runner for classification functions specialized for logarithmic floats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <universal/number/lns/lns.hpp>
#include <universal/verification/lns_test_suite_mathlib.hpp>

bool isdenorm(float f) {
	return (std::fpclassify(f) == FP_SUBNORMAL);
}
bool isdenorm(double d) {
	return (std::fpclassify(d) == FP_SUBNORMAL);
}

// classification, numeric_limits, min/max, abs and the truncations decide from the encoding, without a
// double (#2150): on lns<32,8> fpclassify(maxpos) was FP_INFINITE, min(minpos, maxpos) was 0, ceil(minpos)
// was 0, abs(NaN) was 0, and numeric_limits said has_quiet_NaN = false and round_toward_zero
template<typename Lns>
int VerifyClassifyAndLimits(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	auto check = [&](bool ok, const char* what) {
		if (!ok) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL " << type_tag(Lns()) << ' ' << what << '\n'; }
	};
	Lns nan;
	nan.setnan();
	const Lns zero(0), one(1), minpos(SpecificValue::minpos), maxpos(SpecificValue::maxpos), minneg(SpecificValue::minneg), maxneg(SpecificValue::maxneg);
	// classification
	check(fpclassify(nan) == FP_NAN && fpclassify(zero) == FP_ZERO, "fpclassify NaN, zero");
	check(fpclassify(maxpos) == FP_NORMAL && fpclassify(minpos) == FP_NORMAL && fpclassify(maxneg) == FP_NORMAL, "fpclassify of the extremes is FP_NORMAL");
	check(isnormal(minpos) && isnormal(maxpos) && !isnormal(zero) && !isnormal(nan), "isnormal");
	check(isfinite(maxpos) && isfinite(zero) && !isfinite(nan) && !isinf(maxpos), "isfinite, isinf");
	check(isnan(nan) && !isnan(zero) && iszero(zero) && !iszero(minpos), "isnan, iszero");
	// numeric_limits
	using limits = std::numeric_limits<Lns>;
	check(limits::has_quiet_NaN && limits::quiet_NaN().isnan(), "has_quiet_NaN and quiet_NaN()");
	check(limits::round_style == std::round_to_nearest, "round_style is round_to_nearest");
	check(limits::min() == minpos && limits::max() == maxpos && limits::lowest() == maxneg, "min, max, lowest");
	check(limits::epsilon() > zero && one + limits::epsilon() > one, "epsilon");
	// min and max compare encodings; a NaN gives the other operand, in either position
	check(min(minpos, maxpos) == minpos && max(minpos, maxpos) == maxpos, "min/max of minpos and maxpos");
	check(min(maxneg, minneg) == maxneg && max(maxneg, minneg) == minneg, "min/max of the negatives");
	check(min(nan, one) == one && min(one, nan) == one && max(nan, one) == one && max(one, nan) == one, "min/max with a NaN");
	check(min(minneg, minpos) == minneg && max(zero, minneg) == zero, "min/max across zero");
	// abs
	check(abs(nan).isnan() && abs(maxneg) == maxpos && abs(minneg) == minpos && abs(zero) == zero, "abs");
	// truncations at the extremes
	check(ceil(minpos) == one && floor(minpos).iszero() && trunc(minpos).iszero() && round(minpos).iszero(), "truncations of minpos");
	check(floor(minneg) == -one && ceil(minneg).iszero(), "truncations of minneg");
	check(trunc(maxpos) == maxpos && floor(maxneg) == maxneg, "truncations of maxpos, maxneg");
	check(round(Lns(0.5)) == one && round(Lns(-0.5)) == -one, "round(+-1/2) is +-1");
	check(trunc(nan).isnan() && trunc(zero).iszero(), "truncations of NaN and zero");
	return nrOfFailedTestCases;
}

#define MANUAL_TESTING 0
// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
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

	std::string test_suite  = "lns<> mathlib classification validation";
	std::string test_tag    = "classify";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING


	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

	constexpr double MY_DBL_MIN = 2.2250738585072014e-308; // minpos value

	constexpr unsigned nbits = 32;
	constexpr unsigned rbits = 8;
	using bt = uint32_t;
	using Number = lns<nbits, rbits, bt>;
	Number cnan; cnan.setnan();
	Number cinf; cinf.setinf(false);
	Number czero(0);
	Number cminpos(SpecificValue::minpos);
	Number cone(1);

	std::cout << type_tag(double()) << '\n' << std::boolalpha
		<< "isnormal(NaN) = " << std::isnormal(NAN) << '\n'
		<< "isnormal(Inf) = " << std::isnormal(INFINITY) << '\n'
		<< "isnormal(0.0) = " << std::isnormal(0.0) << '\n'
		<< "isnormal(DBL_MIN/2.0) = " << std::isnormal(MY_DBL_MIN / 2.0) << '\n'
		<< "isnormal(1.0) = " << std::isnormal(1.0) << '\n';
	std::cout << '\n' << type_tag(czero) << '\n' << std::boolalpha
		<< "isnormal(NaR) = " << isnormal(cnan) << '\n'
		<< "isnormal(Inf) = " << isnormal(cinf) << '\n'
		<< "isnormal(0.0) = " << isnormal(czero) << '\n'
		<< "isnormal(cminpos) = " << isnormal(cminpos) << '\n'
		<< "isnormal(1.0) = " << isnormal(cone) << '\n';

	std::cout << '\n' << type_tag(double()) << '\n' << std::boolalpha
		<< "isdenorm(NaN) = " << isdenorm(NAN) << '\n'
		<< "isdenorm(Inf) = " << isdenorm(INFINITY) << '\n'
		<< "isdenorm(0.0) = " << isdenorm(0.0) << '\n'
		<< "isdenorm(DBL_MIN/2.0) = " << isdenorm(MY_DBL_MIN / 2.0) << "  " << to_binary(MY_DBL_MIN / 2.0) << '\n'
		<< "isdenorm(1.0) = " << isdenorm(1.0) << '\n';
#ifdef NOW
	std::cout << '\n' << type_tag(czero) << '\n' << std::boolalpha
		<< "isdenorm(NaN) = " << isdenorm(cnan) << '\n'
		<< "isdenorm(Inf) = " << isdenorm(cinf) << '\n'
		<< "isdenorm(0.0) = " << isdenorm(czero) << '\n'
		<< "isdenorm(cminpos) = " << isdenorm(cminpos) << "  " << to_binary(cminpos) << '\n'
		<< "isdenorm(1.0) = " << isdenorm(cone) << '\n';
#endif

	std::cout << '\n' << type_tag(double()) << '\n' << std::boolalpha
		<< "isfinite(NaN) = " << std::isfinite(NAN) << '\n'
		<< "isfinite(Inf) = " << std::isfinite(INFINITY) << '\n'
		<< "isfinite(0.0) = " << std::isfinite(0.0) << '\n'
		<< "isfinite(DBL_MIN/2.0) = " << std::isfinite(MY_DBL_MIN / 2.0) << '\n'
		<< "isfinite(1.0) = " << std::isfinite(1.0) << '\n';
	std::cout << '\n' << type_tag(czero) << '\n' << std::boolalpha
		<< "isfinite(NaN) = " << isfinite(cnan) << '\n'
		<< "isfinite(Inf) = " << isfinite(cinf) << '\n'
		<< "isfinite(0.0) = " << isfinite(czero) << '\n'
		<< "isfinite(cminpos) = " << isfinite(cminpos) << '\n'
		<< "isfinite(1.0) = " << isfinite(cone) << '\n';

	std::cout << '\n' << type_tag(double()) << '\n' << std::boolalpha
		<< "isinf(NaN) = " << std::isinf(NAN) << '\n'
		<< "isinf(Inf) = " << std::isinf(INFINITY) << '\n'
		<< "isinf(0.0) = " << std::isinf(0.0) << '\n'
		<< "isinf(DBL_MIN/2.0) = " << std::isinf(MY_DBL_MIN / 2.0) << '\n'
		<< "isinf(1.0) = " << std::isinf(1.0) << '\n';
	std::cout << '\n' << type_tag(czero) << '\n' << std::boolalpha
		<< "isinf(NaN) = " << isinf(cnan) << '\n'
		<< "isinf(Inf) = " << isinf(cinf) << '\n'
		<< "isinf(0.0) = " << isinf(czero) << '\n'
		<< "isinf(cminpos) = " << isinf(cminpos) << '\n'
		<< "isinf(1.0) = " << isinf(cone) << '\n';

	std::cout << '\n' << type_tag(double()) << '\n' << std::boolalpha
		<< "isnan(NaN) = " << std::isnan(NAN) << '\n'
		<< "isnan(Inf) = " << std::isnan(INFINITY) << '\n'
		<< "isnan(0.0) = " << std::isnan(0.0) << '\n'
		<< "isnan(DBL_MIN/2.0) = " << std::isnan(MY_DBL_MIN / 2.0) << '\n'
		<< "isnan(1.0) = " << std::isnan(1.0) << '\n';
	std::cout << '\n' << type_tag(czero) << '\n' << std::boolalpha
		<< "isnan(NaN) = " << isnan(cnan) << '\n'
		<< "isnan(Inf) = " << isnan(cinf) << '\n'
		<< "isnan(0.0) = " << isnan(czero) << '\n'
		<< "isnan(cminpos) = " << isnan(cminpos) << '\n'
		<< "isnan(1.0) = " << isnan(cone) << '\n';

	std::cout << '\n';

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyClassifyAndLimits< lns<8, 3, std::uint8_t> >(reportTestCases), "lns<8,3>", "classify");
	nrOfFailedTestCases += ReportTestResult(VerifyClassifyAndLimits< lns<16, 8, std::uint16_t> >(reportTestCases), "lns<16,8>", "classify");
	nrOfFailedTestCases += ReportTestResult(VerifyClassifyAndLimits< lns<32, 8, std::uint32_t> >(reportTestCases), "lns<32,8>", "classify");
	nrOfFailedTestCases += ReportTestResult(VerifyClassifyAndLimits< lns<80, 40, std::uint32_t> >(reportTestCases), "lns<80,40>", "classify");
	{
		// lns<2,0> holds 0, +-1 and NaN: minpos and minneg are +-1, not the zero and NaN patterns (#2150)
		using L2 = lns<2, 0, std::uint8_t>;
		const L2 mp(SpecificValue::minpos), mn(SpecificValue::minneg);
		if (!(mp == L2(1)) || !(mn == L2(-1)) || mp.iszero() || mn.isnan()) nrOfFailedTestCases += ReportTestResult(1, "lns<2,0>", "minpos/minneg");
	}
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
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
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
