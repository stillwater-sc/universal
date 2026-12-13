// comparison.cpp: test suite runner for logic comparisons on adaptive precision decimal integers
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <iostream>
#include <iomanip>
#include <string>
#include <cmath>
#include <limits>
#include <random>

// minimum set of include files to reflect source code dependencies
#include <universal/number/edecimal/edecimal.hpp>
#include <universal/verification/test_suite.hpp>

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

namespace sw { namespace universal {

	// every relation between edecimals, and between an edecimal and a long, against native long long
	inline int VerifySmallComparisons(long long range, bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		for (long long i = -range; i <= range; ++i) {
			for (long long j = -range; j <= range; ++j) {
				const edecimal a(i), b(j);
				bool ok = ((a == b) == (i == j)) && ((a != b) == (i != j)) && ((a < b) == (i < j))
				       && ((a <= b) == (i <= j)) && ((a > b) == (i > j)) && ((a >= b) == (i >= j));
				const long lj = static_cast<long>(j), li = static_cast<long>(i);
				ok = ok && ((a == lj) == (i == j)) && ((a != lj) == (i != j)) && ((a < lj) == (i < j))
				        && ((a <= lj) == (i <= j)) && ((a > lj) == (i > j)) && ((a >= lj) == (i >= j));
				ok = ok && ((li == b) == (i == j)) && ((li != b) == (i != j)) && ((li < b) == (i < j))
				        && ((li <= b) == (i <= j)) && ((li > b) == (i > j)) && ((li >= b) == (i >= j));
				if (!ok) {
					++nrOfFailedTestCases;
					if (reportTestCases) std::cerr << "FAIL: comparing " << i << " and " << j << '\n';
				}
			}
		}
		return nrOfFailedTestCases;
	}

	// a random signed decimal of 1 to maxDigits digits, no leading zero
	inline std::string RandomDecimal(std::mt19937_64& rng, unsigned maxDigits) {
		const unsigned nrDigits = 1u + static_cast<unsigned>(rng() % maxDigits);
		std::string s;
		for (unsigned i = 0; i < nrDigits; ++i) {
			const unsigned lo = (i == 0 && nrDigits > 1) ? 1u : 0u;
			s.push_back(static_cast<char>('0' + lo + static_cast<unsigned>(rng() % (10u - lo))));
		}
		if (s != "0" && (rng() & 1u)) s.insert(s.begin(), '-');
		return s;
	}

	// the order of two decimal strings: sign, then length, then the digits
	inline int CompareDecimalStrings(const std::string& a, const std::string& b) {
		const bool an = (a[0] == '-'), bn = (b[0] == '-');
		if (an != bn) return an ? -1 : 1;
		const std::string ma = an ? a.substr(1) : a, mb = bn ? b.substr(1) : b;
		int c = (ma.size() != mb.size()) ? (ma.size() < mb.size() ? -1 : 1) : ma.compare(mb);
		c = (c < 0) ? -1 : (c > 0 ? 1 : 0);
		return an ? -c : c;
	}

	// operands past 64 bits, against the order of their decimal strings; a pair often shares a
	// length, and every fifth one shares its leading digits too, so the comparison reaches the low digits
	inline int VerifyLargeComparisons(int nrOfRandoms, unsigned maxDigits, std::uint64_t seed, bool reportTestCases) {
		std::mt19937_64 rng(seed);
		int nrOfFailedTestCases = 0;
		for (int k = 0; k < nrOfRandoms; ++k) {
			std::string sa = RandomDecimal(rng, maxDigits), sb = RandomDecimal(rng, maxDigits);
			if (k % 5 == 0) {   // the same number with its last digit changed: "-5" may become "-0", still ordered right
				sb = sa;
				char& last = sb.back();
				last = static_cast<char>('0' + (last - '0' + 1 + static_cast<int>(rng() % 9)) % 10);
			}
			edecimal a, b;
			a.parse(sa);
			b.parse(sb);
			const int c = CompareDecimalStrings(sa, sb);
			const bool ok = ((a == b) == (c == 0)) && ((a != b) == (c != 0)) && ((a < b) == (c < 0))
			             && ((a <= b) == (c <= 0)) && ((a > b) == (c > 0)) && ((a >= b) == (c >= 0));
			if (!ok) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL: comparing " << sa << " and " << sb << '\n';
			}
		}
		return nrOfFailedTestCases;
	}

	// a zero is a zero whatever its sign or its history
	inline int VerifyZeroComparisons(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		const edecimal zero(0);
		edecimal parsed;
		parsed.parse("-0");
		const edecimal negated = -zero;
		const edecimal cancelled = edecimal(5) + edecimal(-5);
		edecimal leading;
		leading.parse("000123");
		for (const edecimal& z : { parsed, negated, cancelled }) {
			if (!(z == zero) || z != zero || z < zero || z > zero || !(z <= zero) || !(z >= zero) || !(z == 0l)) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL: " << z << " does not compare equal to 0\n";
			}
		}
		if (!(leading == edecimal(123))) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cerr << "FAIL: 000123 != 123\n";
		}
		return nrOfFailedTestCases;
	}

}}  // namespace sw::universal

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "adaptive precision decimal integer validation";
	std::string test_tag    = "comparison";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyZeroComparisons(reportTestCases), "edecimal", "zero");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySmallComparisons(64, reportTestCases), "edecimal", "[-64, 64] vs native");
	nrOfFailedTestCases += ReportTestResult(VerifyLargeComparisons(2000, 60, 1, reportTestCases), "edecimal", "up to 60 digits");
	nrOfFailedTestCases += ReportTestResult(VerifyZeroComparisons(reportTestCases), "edecimal", "zero");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifySmallComparisons(256, reportTestCases), "edecimal", "[-256, 256] vs native");
	nrOfFailedTestCases += ReportTestResult(VerifyLargeComparisons(20000, 200, 2, reportTestCases), "edecimal", "up to 200 digits");
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
#endif  // MANUAL_TESTING

	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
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
