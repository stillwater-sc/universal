// divide_by_zero_and_wide.cpp: dfixpnt x / 0 without the throw, and arithmetic past 8 digits (#2152)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// the throw off (the default): x / 0 takes the fixpnt rule
#include <universal/number/dfixpnt/dfixpnt.hpp>
#include <random>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// x / 0 with the throw off follows the fixpnt rule (#1894): Saturate gives maxpos or maxneg by the
	// dividend's sign, Modulo gives 0, and nothing is printed. It returned x unchanged and wrote a
	// line to stderr.
	template<DecimalEncoding E>
	int VerifyDivideByZero() {
		int fails = 0;
		using S = dfixpnt<4, 2, E, false>;
		using M = dfixpnt<4, 2, E, true>;
		const S sz(0), sa(1.5), sb(-2.25);
		if (!(sa / sz == S(SpecificValue::maxpos)) || !(sb / sz == S(SpecificValue::maxneg))) ++fails;
		const M mz(0), ma(1.5), mb(-2.25);
		if (!(ma / mz).iszero() || !(mb / mz).iszero()) ++fails;
		return fails;
	}

	// + - * / of a 12-digit dfixpnt with 4 fraction digits against exact integer arithmetic on the
	// values scaled by 10^4: the arithmetic tests stopped at ndigits 8
	inline int VerifyWideArithmetic(unsigned samples) {
		using D = dfixpnt<12, 4, DecimalEncoding::BCD, false>;
		int fails = 0;
		std::mt19937_64 rng(2152u);
		auto toD = [](long long scaled) {
			D d;
			const bool neg = scaled < 0;
			unsigned long long m = static_cast<unsigned long long>(neg ? -scaled : scaled);
			std::string text = std::to_string(m / 10000ull) + "." + std::to_string(10000ull + m % 10000ull).substr(1);
			d.assign(neg ? "-" + text : text);
			return d;
		};
		for (unsigned t = 0; t < samples; ++t) {
			const long long x = static_cast<long long>(rng() % 2000000000ull) - 1000000000ll;   // |x| < 10^5 in value
			long long y = static_cast<long long>(rng() % 2000000ull) - 1000000ll;               // |y| < 10^2 in value
			if (y == 0) y = 1;
			const D a = toD(x), b = toD(y);
			if (!(a + b == toD(x + y)) || !(a - b == toD(x - y))) { ++fails; continue; }
			// product: x y / 10^4, rounded half away from zero
			const long long p = x * y;
			const long long pq = (p >= 0) ? (p + 5000) / 10000 : -((-p + 5000) / 10000);
			if (!(a * b == toD(pq))) ++fails;
			// quotient: x 10^4 / y, rounded half away from zero
			const long long num = x * 10000;
			const long long q = (num / y) + ((2 * (num % y >= 0 ? num % y : -(num % y)) >= (y >= 0 ? y : -y)) ? ((num >= 0) == (y >= 0) ? 1 : -1) : 0);
			if (!(a / b == toD(q))) ++fails;
		}
		return fails;
	}

} }  // namespace sw::universal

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

	std::string test_suite  = "dfixpnt division by zero without the throw, and wide arithmetic";
	std::string test_tag    = "divide by zero";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyDivideByZero<DecimalEncoding::BCD>(), "dfixpnt<4,2,BCD>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyDivideByZero<DecimalEncoding::BCD>(), "dfixpnt<4,2,BCD>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyDivideByZero<DecimalEncoding::BID>(), "dfixpnt<4,2,BID>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyDivideByZero<DecimalEncoding::DPD>(), "dfixpnt<4,2,DPD>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyWideArithmetic(2000), "dfixpnt<12,4,BCD>", "+ - * / against exact integers");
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
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Uncaught universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Uncaught universal internal exception: " << err.what() << std::endl;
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
