// numeric_limits.cpp: std::numeric_limits for unum2 (#2075)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <universal/number/unum2/unum2.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

	template<typename L> struct lattice_values;
	template<int... exacts> struct lattice_values<lattice<exacts...>> { static constexpr int values[] = { exacts... }; };

	// every member of numeric_limits<unum2<L>> against the lattice's exacts: largest is e_k, gap the
	// distance from 1 to e_2 (0 when 1 is the only exact)
	template<typename L>
	int VerifyNumericLimits(int largest, int gap, int digits, bool reportTestCases) {
		using U = unum2<L>;
		using limits = std::numeric_limits<U>;
		int fails = 0;
		auto check = [&](bool ok, const std::string& what) {
			if (!ok) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; }
		};
		check(limits::is_specialized && limits::is_signed && !limits::is_integer && !limits::is_exact && limits::radix == 2, "kind");
		check(limits::min() == U::from(1.0 / largest), "min() is the smallest positive exact, 1/e_k");
		check(limits::max() == U::from(static_cast<double>(largest)), "max() is the largest exact, e_k");
		check(limits::lowest() == U::from(-static_cast<double>(largest)) && limits::lowest() == -limits::max(), "lowest() is -e_k");
		check(limits::denorm_min() == limits::min(), "denorm_min() is min()");
		check(limits::infinity() == U::from(INFINITY), "infinity() is the projective point");
		check(limits::quiet_NaN() == U::empty() && limits::signaling_NaN() == U::empty(), "NaN is the empty SORN");
		if (gap > 0) {
			check(limits::epsilon() == U::from(static_cast<double>(gap)), "epsilon() holds the gap above 1");
			check(limits::round_error() == U::from(gap / 2.0), "round_error() holds half the gap");
		}
		else {
			check(limits::epsilon() == limits::infinity(), "epsilon() of a lattice with only 1 is infinity()");
		}
		check(limits::digits == digits, "digits");
		// the exponents bracket 1/e_k and e_k
		check(std::ldexp(1.0, limits::min_exponent - 1) <= 1.0 / largest && 1.0 / largest < std::ldexp(1.0, limits::min_exponent), "min_exponent");
		check(std::ldexp(1.0, limits::max_exponent - 1) <= largest && largest < std::ldexp(1.0, limits::max_exponent), "max_exponent");
		check(std::pow(10.0, limits::max_exponent10) <= largest && largest < std::pow(10.0, limits::max_exponent10 + 1), "max_exponent10");
		check(std::pow(10.0, limits::min_exponent10 - 1) < 1.0 / largest && 1.0 / largest <= std::pow(10.0, limits::min_exponent10), "min_exponent10");
		check(limits::has_infinity && limits::has_quiet_NaN && !limits::has_signaling_NaN && limits::has_denorm == std::denorm_absent, "special values");
		check(limits::is_bounded && !limits::is_modulo && !limits::is_iec559 && !limits::traps, "properties");
		check(limits::round_style == std::round_indeterminate, "round_style: a conversion encloses");
		// max_digits10 significant digits tell every two adjacent exacts and their reciprocals apart
		auto text = [](double v) { std::ostringstream os; os << std::setprecision(limits::max_digits10) << v; return os.str(); };
		const int count = static_cast<int>(sizeof(lattice_values<L>::values) / sizeof(int));
		for (int i = 1; i < count; ++i) {
			const double a = lattice_values<L>::values[i - 1], b = lattice_values<L>::values[i];
			check(text(a) != text(b) && text(1.0 / a) != text(1.0 / b), "max_digits10 separates adjacent exacts");
		}
		return fails;
	}

}}  // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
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

	std::string test_suite  = "unum2 numeric_limits";
	std::string test_tag    = "numeric_limits";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyNumericLimits<linear_5bit>(4, 1, 1, true), "unum2<linear_5bit>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	// the lattice requires 1 as its first exact, so every lattice holds 1; lattice<1> holds nothing finite
	// above it, and lattice<1, 3> has a gap of 2 above it, which no binary digit resolves
	nrOfFailedTestCases += ReportTestResult(VerifyNumericLimits<linear_5bit>(4, 1, 1, reportTestCases), "unum2<linear_5bit>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNumericLimits<linear_8bit>(32, 1, 1, reportTestCases), "unum2<linear_8bit>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNumericLimits<lattice<1>>(1, 0, 0, reportTestCases), "unum2<lattice<1>>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNumericLimits<lattice<1, 3>>(3, 2, 0, reportTestCases), "unum2<lattice<1,3>>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNumericLimits<lattice<1, 2, 4, 8>>(8, 1, 1, reportTestCases), "unum2<lattice<1,2,4,8>>", test_tag);
	// a nonuniform lattice: 100 and 101 need three significant digits, which the gap above 1 does not show
	nrOfFailedTestCases += ReportTestResult(VerifyNumericLimits<lattice<1, 2, 100, 101>>(101, 1, 1, reportTestCases), "unum2<lattice<1,2,100,101>>", test_tag);
	static_assert(std::numeric_limits<unum2<linear_8bit>>::max_exponent == 6, "32 < 2^6");
	static_assert(std::numeric_limits<unum2<linear_8bit>>::min_exponent == -4, "2^-5 = 1/32");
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
