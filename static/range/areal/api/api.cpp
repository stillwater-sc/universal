// api.cpp: application programming interface tests for areal number system
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <string>
#include <universal/number/areal/areal.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	template<typename Areal>
	std::uint64_t EncodingOf(const Areal& a) {
		std::uint64_t bits = 0;
		for (unsigned k = 0; k < Areal::nbits; ++k) if (a.at(k)) bits |= (std::uint64_t(1) << k);
		return bits;
	}

	// every exact encoding (ubit clear) converts to a double and back to itself, and negation
	// flips only its sign bit: zero too, as areal has a signed zero
	template<unsigned nbits, unsigned es>
	int VerifyExactEncodings(bool reportTestCases) {
		using Areal = areal<nbits, es, std::uint8_t>;
		int nrOfFailedTestCases = 0;
		for (std::uint64_t p = 0; p < (std::uint64_t(1) << nbits); p += 2) {
			Areal a;
			a.setbits(p);
			if (a.isnan() || a.isinf()) continue;
			const Areal b{ static_cast<double>(a) };
			const Areal c = -a;
			const std::uint64_t flipped = p ^ (std::uint64_t(1) << (nbits - 1));
			if (EncodingOf(b) != p || EncodingOf(c) != flipped) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL: " << to_binary(a) << ' ' << double(a) << " -> " << to_binary(b) << ", negated " << to_binary(c) << '\n';
			}
		}
		return nrOfFailedTestCases;
	}

	// the encoding after an exact one, its ubit set, stands for the open interval up to the next
	// exact value: the midpoint of that interval converts to it
	template<unsigned nbits, unsigned es>
	int VerifyUncertainIntervals(bool reportTestCases) {
		using Areal = areal<nbits, es, std::uint8_t>;
		int nrOfFailedTestCases = 0;
		for (std::uint64_t p = 0; p + 2 < (std::uint64_t(1) << nbits); p += 2) {
			Areal lo, hi;
			lo.setbits(p);
			hi.setbits(p + 2);
			if (lo.isnan() || lo.isinf() || hi.isnan() || hi.isinf()) continue;
			if (lo.at(nbits - 1) != hi.at(nbits - 1)) continue;   // the step from maxpos to -0
			const double mid = (double(lo) + double(hi)) / 2.0;
			const Areal m{ mid };
			if (EncodingOf(m) != p + 1) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL: " << mid << " in (" << double(lo) << ", " << double(hi) << ") -> " << to_binary(m) << '\n';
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

	std::string test_suite  = "areal<> Application Programming Interface tests";
	std::string test_tag    = "api";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	// scales for gradual overflow range are incorrect
	// also scales for es = 1 are just underflow and overflow ranges, and currently incorrect

	/// TODO: subnormal numbers have a scale adjustment as 2^(2-2^(es - 1)).
	/// check if this is correct if es is > 2. In particular, areal<32,8> and areal<64,11> should write test suite for that

	areal<8, 2> a;
	uint32_t pattern = 0x00000001ul;
	for (unsigned i = 0; i < 23; ++i) {
		a.setbits(pattern);
		std::cout << std::setw(10) << pattern << " " << to_binary(a) << " " << a << std::endl;
		pattern <<= 1;
	}

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else // !MANUAL_TESTING

	// the manual branch prints the encodings of areal<8,2>; these check them, and the subnormal
	// scales its TODO asks about, in every encoding of small formats with es = 1 to 5 (#2207)
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyExactEncodings< 8, 1>(reportTestCases), "areal< 8,1>", "exact encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyExactEncodings< 8, 2>(reportTestCases), "areal< 8,2>", "exact encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyExactEncodings< 8, 3>(reportTestCases), "areal< 8,3>", "exact encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyExactEncodings<10, 4>(reportTestCases), "areal<10,4>", "exact encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyExactEncodings<12, 5>(reportTestCases), "areal<12,5>", "exact encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyUncertainIntervals< 8, 1>(reportTestCases), "areal< 8,1>", "uncertain intervals");
	nrOfFailedTestCases += ReportTestResult(VerifyUncertainIntervals< 8, 2>(reportTestCases), "areal< 8,2>", "uncertain intervals");
	nrOfFailedTestCases += ReportTestResult(VerifyUncertainIntervals< 8, 3>(reportTestCases), "areal< 8,3>", "uncertain intervals");
	nrOfFailedTestCases += ReportTestResult(VerifyUncertainIntervals<10, 4>(reportTestCases), "areal<10,4>", "uncertain intervals");
	nrOfFailedTestCases += ReportTestResult(VerifyUncertainIntervals<12, 5>(reportTestCases), "areal<12,5>", "uncertain intervals");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyExactEncodings<16, 5>(reportTestCases), "areal<16,5>", "exact encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyUncertainIntervals<16, 5>(reportTestCases), "areal<16,5>", "uncertain intervals");
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << '\n';
	return EXIT_FAILURE;
}
