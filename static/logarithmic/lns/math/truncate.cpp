// truncate.cpp: test suite runner for truncation functions trunc, round, floor, and ceil
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
// use default number system library configuration
#include <universal/number/lns/lns.hpp>
#include <universal/verification/lns_test_suite_mathlib.hpp>

namespace sw { namespace universal {

// trunc, floor, ceil and round of every encoding against the double reference: the layouts' values are
// exact enough in double that its truncations are right, and none is within 2^-40 of an integer it is not
template<typename TestType>
int VerifyTruncations(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	for (uint64_t i = 0; i < (uint64_t(1) << TestType::nbits); ++i) {
		TestType a;
		a.setbits(i);
		if (a.isnan()) continue;
		const double d = double(a);
		const bool ok = (trunc(a) == TestType(std::trunc(d))) && (floor(a) == TestType(std::floor(d)))
		             && (ceil(a) == TestType(std::ceil(d))) && (round(a) == TestType(std::round(d)));
		if (!ok) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) std::cerr << "FAIL truncations of " << to_binary(a) << " : " << d << '\n';
		}
	}
	return nrOfFailedTestCases;
}

// past double's range and at the extremes: through double, ceil(minpos) on lns<32,8> was 0 and every value
// past 2^1024 was lost
template<typename TestType>
int VerifyTruncationsPastDouble(bool reportTestCases) {
	int nrOfFailedTestCases = 0;
	auto check = [&](bool ok, const char* what) { if (!ok) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL " << type_tag(TestType()) << ' ' << what << '\n'; } };
	const TestType one(1), minpos(SpecificValue::minpos), maxpos(SpecificValue::maxpos), big = ldexp(one, 2000);
	check(ceil(minpos) == one && floor(-minpos) == -one && trunc(minpos).iszero() && round(minpos).iszero(), "minpos");
	check(trunc(big) == big && floor(-big) == -big && ceil(maxpos) == maxpos, "values past 2^1024 are integers");
	check(trunc(TestType(1234.75)) == TestType(1234) && floor(TestType(-1234.75)) == TestType(-1235) && round(TestType(1234.75)) == TestType(1235), "1234.75");
	check(ceil(TestType(4)) == TestType(4) && floor(TestType(-4)) == TestType(-4), "an exact power of two is its own ceil and floor");
	{
		// lns<70,63>: the exponent field of 2 is 2^63, past int64; the truncations returned x unchanged
		using W = lns<70, 63, std::uint8_t>;
		check(floor(W(2.5)) == W(2) && trunc(W(-3.75)) == W(-3) && ceil(W(2)) == W(2) && round(W(2.5)) == W(3), "lns<70,63> truncations past an int64 exponent field");
	}
	return nrOfFailedTestCases;
}

template<typename TestType>
int VerifyFloor(bool reportTestCases) {
	using namespace sw::universal;
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_VALUES = (1ull << nbits);
	int nrOfFailedTestCases = 0;

	TestType a;
	for (size_t i = 0; i < NR_VALUES; ++i) {
		a.setbits(i);
		TestType l1 = floor(a);
		// generate the reference
		float f = float(a);         // we can stay with floats as the state space NR_VALUES is always going to be small to be practical (nbits < 16)
		float ff = std::floor(f);
		TestType l2 = ff;
		if (l1 != l2) {
			if (a.isnan() || l1.isnan()) continue;
			std::cout << to_binary(a) << " : " << a << '\n';
			std::cout << "floor(" << f << ") = " << l2 << " vs result " << l1 << '\n';
			++nrOfFailedTestCases;
			if (reportTestCases) ReportOneInputFunctionError("floor", "floor", a, l1, l2);
		}
	}
	return nrOfFailedTestCases;
}

template<typename TestType>
int VerifyCeil(bool reportTestCases) {
	using namespace sw::universal;
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_VALUES = (1ull << nbits);
	int nrOfFailedTestCases = 0;

	TestType a;
	for (size_t i = 0; i < NR_VALUES; ++i) {
		a.setbits(i);
		TestType l1 = ceil(a);
		// generate the reference
		float f = float(a);
		float cf = std::ceil(f);
		TestType l2 = cf;
		if (l1 != l2) {
			if (a.isnan() || l1.isnan()) continue;
			std::cout << to_binary(a) << " : " << a << '\n';
			std::cout << "ceil(" << f << ") = " << l2 << " vs result " << l1 << '\n';
			++nrOfFailedTestCases;
			if (reportTestCases) ReportOneInputFunctionError("ceil", "ceil", a, l1, l2);
		}
	}
	return nrOfFailedTestCases;
}

} }   // namespace sw::universal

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

	std::string test_suite  = "lnsfloat<> mathlib truncation validation";
	std::string test_tag    = "truncation";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	// generate individual testcases to hand trace/debug

	nrOfFailedTestCases += ReportTestResult(VerifyFloor< lns<8, 2, uint8_t> >(reportTestCases), "floor", "lns<8,2>");
	nrOfFailedTestCases += ReportTestResult(VerifyCeil < lns<8, 2, uint8_t> >(reportTestCases), "ceil ", "lns<8,2>");
	// all four against double, from the exponent field without a double (#2150)
	nrOfFailedTestCases += ReportTestResult(VerifyTruncations< lns<12, 5, uint16_t> >(reportTestCases), "trunc/floor/ceil/round", "lns<12,5>");
	nrOfFailedTestCases += ReportTestResult(VerifyTruncations< lns<11, 1, uint8_t> >(reportTestCases), "trunc/floor/ceil/round", "lns<11,1>");
	nrOfFailedTestCases += ReportTestResult(VerifyTruncationsPastDouble< lns<32, 8, uint32_t> >(reportTestCases), "truncations past double", "lns<32,8>");
	nrOfFailedTestCases += ReportTestResult(VerifyTruncationsPastDouble< lns<80, 40, uint16_t> >(reportTestCases), "truncations past double", "lns<80,40>");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;  // ignore failures in manual testing mode
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyFloor< lns<8, 2, uint8_t> >(reportTestCases), "floor", "lns<8,2>");
	nrOfFailedTestCases += ReportTestResult(VerifyCeil < lns<8, 2, uint8_t> >(reportTestCases), "ceil ", "lns<8,2>");
	// all four against double, from the exponent field without a double (#2150)
	nrOfFailedTestCases += ReportTestResult(VerifyTruncations< lns<12, 5, uint16_t> >(reportTestCases), "trunc/floor/ceil/round", "lns<12,5>");
	nrOfFailedTestCases += ReportTestResult(VerifyTruncations< lns<11, 1, uint8_t> >(reportTestCases), "trunc/floor/ceil/round", "lns<11,1>");
	nrOfFailedTestCases += ReportTestResult(VerifyTruncationsPastDouble< lns<32, 8, uint32_t> >(reportTestCases), "truncations past double", "lns<32,8>");
	nrOfFailedTestCases += ReportTestResult(VerifyTruncationsPastDouble< lns<80, 40, uint16_t> >(reportTestCases), "truncations past double", "lns<80,40>");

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
