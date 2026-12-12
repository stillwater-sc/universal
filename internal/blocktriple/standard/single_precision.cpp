// single_precision.cpp: test suite runner for single precision blocktriples
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <random>
#include <cmath>
// a blocktriple<23> carries the significand of an IEEE-754 single; cfloat<32,8> normalizes into it
// and rounds the result back, so the round trip must reproduce native float arithmetic
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	using Single = cfloat<32, 8, uint32_t, true, false, false>;

	// one operation in the blocktriple<23> layout of the operator, rounded once into a single
	template<BlockTripleOperator op>
	float BlockTripleOp(float lhs, float rhs) {
		Single a(lhs), b(rhs), c;
		blocktriple<23, op, uint32_t> _a, _b, _c;
		if constexpr (op == BlockTripleOperator::ADD) {
			a.normalizeAddition(_a); b.normalizeAddition(_b); _c.add(_a, _b);
		}
		else if constexpr (op == BlockTripleOperator::MUL) {
			a.normalizeMultiplication(_a); b.normalizeMultiplication(_b); _c.mul(_a, _b);
		}
		else if constexpr (op == BlockTripleOperator::DIV) {
			a.normalizeDivision(_a); b.normalizeDivision(_b); _c.div(_a, _b);
		}
		convert(_c, c);
		return float(c);
	}

	// random normal operands over 2^-60 .. 2^60, against native float arithmetic
	template<BlockTripleOperator op>
	int VerifySinglePrecision(bool reportTestCases, int nrOfRandoms, std::uint64_t seed) {
		std::mt19937_64 rng(seed);
		std::uniform_real_distribution<float> significand(-1.0f, 1.0f);
		std::uniform_int_distribution<int> exponent(-60, 60);
		int nrOfFailedTestCases = 0;
		for (int i = 0; i < nrOfRandoms; ++i) {
			float lhs = std::ldexp(significand(rng), exponent(rng));
			float rhs = std::ldexp(significand(rng), exponent(rng));
			if (lhs == 0.0f || rhs == 0.0f) continue;
			float ref{ 0.0f };
			const char* opname = "";
			if constexpr (op == BlockTripleOperator::ADD) { ref = lhs + rhs; opname = " + "; }
			if constexpr (op == BlockTripleOperator::MUL) { ref = lhs * rhs; opname = " * "; }
			if constexpr (op == BlockTripleOperator::DIV) { ref = lhs / rhs; opname = " / "; }
			float result = BlockTripleOp<op>(lhs, rhs);
			if (result != ref) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cout << "FAIL: " << lhs << opname << rhs << " = " << result << " reference " << ref << '\n';
			}
		}
		return nrOfFailedTestCases;
	}

	// operations whose results are exact, ties, or cancel completely
	int VerifySinglePrecisionCases(bool reportTestCases) {
		struct Case { float lhs, rhs, sum, product, quotient; };
		const Case cases[] = {
			{ 1.5f, 2.5f, 4.0f, 3.75f, 0.6f },
			{ 1.0f, -1.0f, 0.0f, -1.0f, -1.0f },
			{ 1.0f, 0x1p-24f, 1.0f, 0x1p-24f, 0x1p24f },                       // the sum is a tie: to even
			{ 1.0f, 0x1.000002p-24f, 0x1.000002p0f, 0x1.000002p-24f, 0x1.fffffcp23f }, // just past the tie: up
			{ 0x1.fffffep0f, 0x1p-24f, 2.0f, 0x1.fffffep-24f, 0x1.fffffep24f },  // a tie that rounds up, carrying
		};
		int nrOfFailedTestCases = 0;
		for (const auto& c : cases) {
			float sum = BlockTripleOp<BlockTripleOperator::ADD>(c.lhs, c.rhs);
			float product = BlockTripleOp<BlockTripleOperator::MUL>(c.lhs, c.rhs);
			float quotient = BlockTripleOp<BlockTripleOperator::DIV>(c.lhs, c.rhs);
			if (sum != c.sum || sum != c.lhs + c.rhs) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cout << "FAIL: " << c.lhs << " + " << c.rhs << " = " << sum << " reference " << c.sum << '\n';
			}
			if (product != c.product || product != c.lhs * c.rhs) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cout << "FAIL: " << c.lhs << " * " << c.rhs << " = " << product << " reference " << c.product << '\n';
			}
			if (quotient != c.quotient || quotient != c.lhs / c.rhs) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cout << "FAIL: " << c.lhs << " / " << c.rhs << " = " << quotient << " reference " << c.quotient << '\n';
			}
		}
		return nrOfFailedTestCases;
	}

}}  // namespace sw::universal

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

	std::string test_suite  = "Standard single-precision blocktriple<23> configuration tests";
	std::string test_tag    = "blocktriple<23>";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	std::cout << std::setprecision(9);
	std::cout << "1.5 + 2.5 = " << BlockTripleOp<BlockTripleOperator::ADD>(1.5f, 2.5f) << '\n';
	std::cout << "1.5 * 2.5 = " << BlockTripleOp<BlockTripleOperator::MUL>(1.5f, 2.5f) << '\n';
	std::cout << "1.5 / 2.5 = " << BlockTripleOp<BlockTripleOperator::DIV>(1.5f, 2.5f) << '\n';

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecisionCases(reportTestCases), test_tag, "exact and tie cases");
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::ADD>(reportTestCases, 10000, 1), test_tag, "addition      ");
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::MUL>(reportTestCases, 10000, 2), test_tag, "multiplication");
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::DIV>(reportTestCases, 10000, 3), test_tag, "division      ");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::ADD>(reportTestCases, 100000, 4), test_tag, "addition      ");
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::MUL>(reportTestCases, 100000, 5), test_tag, "multiplication");
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::DIV>(reportTestCases, 100000, 6), test_tag, "division      ");
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::ADD>(reportTestCases, 10000000, 7), test_tag, "addition      ");
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::MUL>(reportTestCases, 10000000, 8), test_tag, "multiplication");
	nrOfFailedTestCases += ReportTestResult(VerifySinglePrecision<BlockTripleOperator::DIV>(reportTestCases, 10000000, 9), test_tag, "division      ");
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << std::endl;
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
