// sat_subnormal_conversion.cpp: conversion of IEEE-754 subnormals to saturating fixed-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A float subnormal is m 2^-149 and a double subnormal is m 2^-1074, for 0 < m < 2^23 (2^52). A
// fixpnt with 149 (1074) fraction bits holds each one exactly: its raw encoding is m. With fewer
// fraction bits the conversion rounds m to nearest, ties to even, once. This test printed "TODO" and
// checked nothing (#2369); the expected values are built from m with integer operations, not by a
// conversion.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdint>
#include <limits>

#define FIXPNT_THROW_SaturateMETIC_EXCEPTION 0
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_suite.hpp>

/*
IEEE-754 float:  exponent 0x00,  fraction != 0: (-1)^sign * 0.fraction * 2^-126,  minpos 2^-149
IEEE-754 double: exponent 0x000, fraction != 0: (-1)^sign * 0.fraction * 2^-1022, minpos 2^-1074
*/

namespace sw { namespace universal {

	// m >> s, rounded to nearest, ties to even
	inline std::uint64_t rne_shift(std::uint64_t m, unsigned s) {
		if (s == 0) return m;
		if (s >= 64) return 0;
		const std::uint64_t q = m >> s, r = m & ((std::uint64_t(1) << s) - 1u), half = std::uint64_t(1) << (s - 1);
		return (r > half || (r == half && (q & 1u))) ? q + 1u : q;
	}

	// m 2^-P into fixpnt<nbits, rbits> (rbits <= P): the raw value is m >> (P - rbits), rounded once
	template<unsigned nbits, unsigned rbits, typename Real, unsigned P>
	int VerifySubnormals(bool reportTestCases, std::uint64_t mmax, std::uint64_t stride) {
		using T = fixpnt<nbits, rbits, Saturate, std::uint32_t>;
		int fails = 0;
		for (std::uint64_t m = 1; m < mmax; m += stride) {
			const Real v = std::ldexp(static_cast<Real>(m), -static_cast<int>(P));   // exact: a subnormal
			T expected;
			expected.setbits(rne_shift(m, P - rbits));
			const T a(v), b(-v);
			T c;
			c = v;
			if (!(a == expected) || !(c == expected) || !(b == -expected)) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << type_tag(a) << " (" << std::setprecision(17) << v << ") = " << to_binary(a) << ", expected " << to_binary(expected) << '\n';
				if (fails > 10) return fails;
			}
			// exact formats convert back to the subnormal
			if (rbits == P && (static_cast<Real>(a) != v || static_cast<Real>(b) != -v)) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << type_tag(a) << " round trip of " << v << '\n';
			}
		}
		return fails;
	}

}} // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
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

	std::string test_suite  = "Fixed-point saturating subnormal conversion";
	std::string test_tag    = "conversion of IEEE-754 subnormals";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	constexpr std::uint64_t fsub = std::uint64_t(1) << 23, dsub = std::uint64_t(1) << 52;

#if MANUAL_TESTING
	nrOfFailedTestCases += VerifySubnormals<151, 149, float, 149>(true, 64, 1);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	// float: exact, and rounded to 9, 20 and 22 bits fewer (the ties at every m with a half below)
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<151, 149, float, 149>(reportTestCases, fsub, 997), "fixpnt<151,149>", "float subnormals, exact");
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<151, 149, float, 149>(reportTestCases, 4096, 1), "fixpnt<151,149>", "float subnormals, exact");
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<142, 140, float, 149>(reportTestCases, 8192, 1), "fixpnt<142,140>", "float subnormals, rounded");
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<131, 129, float, 149>(reportTestCases, fsub, 4093), "fixpnt<131,129>", "float subnormals, rounded");
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<129, 127, float, 149>(reportTestCases, fsub, 4093), "fixpnt<129,127>", "float subnormals, rounded");
	// double: exact and rounded
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<1076, 1074, double, 1074>(reportTestCases, dsub, (dsub >> 10) + 7), "fixpnt<1076,1074>", "double subnormals, exact");
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<1076, 1074, double, 1074>(reportTestCases, 256, 1), "fixpnt<1076,1074>", "double subnormals, exact");
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<1060, 1058, double, 1074>(reportTestCases, 1u << 18, 1), "fixpnt<1060,1058>", "double subnormals, rounded");
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<1040, 1030, double, 1074>(reportTestCases, dsub, (dsub >> 12) + 3), "fixpnt<1040,1030>", "double subnormals, rounded");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<151, 149, float, 149>(reportTestCases, fsub, 1), "fixpnt<151,149>", "float subnormals, all");
	nrOfFailedTestCases += ReportTestResult(VerifySubnormals<140, 137, float, 149>(reportTestCases, fsub, 1), "fixpnt<140,137>", "float subnormals, all rounded");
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
catch (const sw::universal::fixpnt_arithmetic_exception& err) {
	std::cerr << "Uncaught fixpnt arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::fixpnt_internal_exception& err) {
	std::cerr << "Uncaught fixpnt internal exception: " << err.what() << std::endl;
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
