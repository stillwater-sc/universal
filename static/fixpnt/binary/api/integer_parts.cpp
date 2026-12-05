// integer_parts.cpp: fixpnt integer() and fraction(), and comparisons with integers (#2152)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cstdint>
#include <limits>
#include <random>
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

	// integer() + fraction() == x for every encoding, fraction() in [0, 1) when the type has integer bits,
	// and with nbits == rbits the split the type can hold: integer() = 0, fraction() = x in [-1/2, 1/2)
	template<unsigned nbits, unsigned rbits, bool arithmetic>
	int VerifyIntegerParts(bool reportTestCases) {
		using F = fixpnt<nbits, rbits, arithmetic, std::uint8_t>;
		int fails = 0;
		for (uint64_t i = 0; i < (uint64_t(1) << nbits); ++i) {
			F x;
			x.setbits(i);
			const F ip = x.integer(), fp = x.fraction();
			bool ok = true;
			if constexpr (nbits > rbits) {
				ok = (double(ip) + double(fp) == double(x)) && double(fp) >= 0.0 && double(fp) < 1.0 && double(ip) == std::floor(double(x));
			}
			else {
				ok = ip.iszero() && fp == x && double(fp) >= -0.5 && double(fp) < 0.5;
			}
			if (!ok) {
				++fails;
				if (reportTestCases && fails < 10) std::cerr << "FAIL: " << type_tag(x) << ' ' << to_binary(x) << " integer " << ip << " fraction " << fp << '\n';
			}
		}
		return fails;
	}

	// fixpnt < > == <= >= against an integer, inside and outside the fixpnt's own integer range: the
	// fast path (the integer converts exactly) and the widened path must agree with the comparison
	// of the exact values in double
	template<unsigned nbits, unsigned rbits, bool arithmetic>
	int VerifyIntegerComparisons(bool reportTestCases) {
		using F = fixpnt<nbits, rbits, arithmetic, std::uint8_t>;
		int fails = 0;
		std::mt19937_64 rng(2152u + nbits);
		for (int t = 0; t < 4000; ++t) {
			F x;
			x.setbits(rng());
			const double dx = double(x);
			for (long long v : { 0ll, 1ll, -1ll, 3ll, -7ll, 127ll, -128ll, 128ll, -129ll, 100000ll, -100000ll,
			                     static_cast<long long>(rng() % 512) - 256 }) {
				const int iv = static_cast<int>(v);
				const double dv = static_cast<double>(v);
				const bool ok = ((x < iv) == (dx < dv)) && ((x > iv) == (dx > dv)) && ((x == iv) == (dx == dv))
				             && ((x <= iv) == (dx <= dv)) && ((x >= iv) == (dx >= dv));
				if (!ok) {
					++fails;
					if (reportTestCases && fails < 10) std::cerr << "FAIL: " << type_tag(x) << ' ' << dx << " against " << v << '\n';
				}
			}
			const unsigned uv = static_cast<unsigned>(rng() % 300);
			if (((x < uv) != (dx < static_cast<double>(uv))) || ((x == uv) != (dx == static_cast<double>(uv)))) ++fails;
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

	std::string test_suite  = "fixpnt integer and fraction parts, integer comparisons";
	std::string test_tag    = "integer parts";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerParts<8, 8, Modulo>(true)), "fixpnt<8,8>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerParts<8, 8, Modulo>(reportTestCases)), "fixpnt<8,8,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerParts<8, 8, Saturate>(reportTestCases)), "fixpnt<8,8,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerParts<8, 4, Modulo>(reportTestCases)), "fixpnt<8,4,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerParts<10, 7, Saturate>(reportTestCases)), "fixpnt<10,7,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerComparisons<16, 8, Saturate>(reportTestCases)), "fixpnt<16,8,Saturate>", "integer comparisons");
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerComparisons<16, 8, Modulo>(reportTestCases)), "fixpnt<16,8,Modulo>", "integer comparisons");
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerComparisons<12, 10, Modulo>(reportTestCases)), "fixpnt<12,10,Modulo>", "integer comparisons");
	nrOfFailedTestCases += ReportTestResult((VerifyIntegerComparisons<40, 20, Saturate>(reportTestCases)), "fixpnt<40,20,Saturate>", "integer comparisons");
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
catch (const std::runtime_error& err) {
	std::cerr << "Uncaught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
