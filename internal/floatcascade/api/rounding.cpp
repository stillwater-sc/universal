// rounding.cpp: functional tests for rounding using floatcascade types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <sstream>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <random>

#include <universal/internal/floatcascade/floatcascade.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw::universal {
    // report helper to interpret rounding decision encoding
    std::string roundingDecision(int roundingDirection) {
	    std::stringstream ss;
	    ss << (roundingDirection == 0 ? "tie" : (roundingDirection > 0 ? "up" : "down"));
	    return ss.str();
    }

    // to_double rounds the expansion's exact value once, to nearest even. The tail decides a tie of
    // the leading pair: plain double addition rounded the tail first, so {1, 2^-53, 2^-200} went to
    // 1 instead of 1 + 2^-52 (#2205; these were empty stubs)
    template<size_t N>
    int ValidateSpecialRoundingCases(bool reportTestCases) {
	    static_assert(N >= 3, "a tie needs a tail below the leading pair");
	    int nrTestFailures = 0;
	    const double half = 0x1p-53;   // half an ulp of 1
	    auto check = [&](const std::array<double, N>& c, double expected, const char* what) {
		    const floatcascade<N> v(c);
		    const double got = v.to_double();
		    // == cannot tell -0 from +0: a zero must also carry the expected sign
		    if (got != expected || std::signbit(got) != std::signbit(expected)) {
			    ++nrTestFailures;
			    if (reportTestCases) std::cerr << "FAIL: floatcascade<" << N << "> " << what << ": " << got << " expected " << expected << '\n';
		    }
	    };
	    std::array<double, N> c{};
	    c[0] = 1.0; c[1] = half;                        check(c, 1.0, "1 + 2^-53 is a tie, to even");
	    c[N - 1] = 0x1p-200;                            check(c, 1.0 + 0x1p-52, "1 + 2^-53 + 2^-200 is above the tie");
	    c[N - 1] = -0x1p-200;                           check(c, 1.0, "1 + 2^-53 - 2^-200 is below the tie");
	    c = {}; c[0] = 1.0 + 0x1p-52; c[1] = half;      check(c, 1.0 + 0x1p-51, "(1 + 2^-52) + 2^-53 is a tie, to even");
	    c[N - 1] = -0x1p-300;                           check(c, 1.0 + 0x1p-52, "(1 + 2^-52) + 2^-53 - 2^-300 is below the tie");
	    c = {}; c[0] = -1.0; c[1] = -half; c[N - 1] = -0x1p-150; check(c, -1.0 - 0x1p-52, "-(1 + 2^-53 + 2^-150) is below the tie");
	    c = {}; c[0] = -0.0;                            check(c, -0.0, "-0 stays -0");
	    return nrTestFailures;
    }

    // the components need not be ordered or nonoverlapping: to_double rounds their exact sum. Summing
    // the tail with round-to-odd assumed ordered limbs, so {1, -1, 2^-54, 0} converted to 2^-53 (#2205)
    int ValidateUnorderedComponents(bool reportTestCases) {
	    int nrTestFailures = 0;
	    auto check = [&](const std::array<double, 4>& c, double expected, const char* what) {
		    const double got = floatcascade<4>(c).to_double();
		    if (got != expected || std::signbit(got) != std::signbit(expected)) {
			    ++nrTestFailures;
			    if (reportTestCases) std::cerr << "FAIL: floatcascade<4> " << what << ": " << got << " expected " << expected << '\n';
		    }
	    };
	    check({ 1.0, -1.0, 0x1p-54, 0.0 }, 0x1p-54, "{1, -1, 2^-54} cancels to 2^-54");
	    check({ 1e16, 1.0, -1e16, 0x1p-60 }, 1.0, "{1e16, 1, -1e16, 2^-60} is 1 + 2^-60");
	    check({ 1.0, 1.0, 0x1p-52, 0.0 }, 2.0, "{1, 1, 2^-52} is a tie at 2, to even");
	    check({ 1.0, 1.0, 0x1p-52, 0x1p-300 }, 2.0 + 0x1p-51, "{1, 1, 2^-52, 2^-300} is above the tie");
	    check({ 0x1p-200, 0x1p-53, 0.0, 1.0 }, 1.0 + 0x1p-52, "ascending {2^-200, 2^-53, 0, 1} is above the tie");
	    // a partial sum that overflows must not end the sum: the components cancel back into range
	    check({ 0x1p1023, 0x1p1023, -0x1p1023, 0.0 }, 0x1p1023, "{2^1023, 2^1023, -2^1023} is 2^1023");
	    check({ 0x1p1023, 0x1p1023, -0x1p1023, -0x1p1023 }, 0.0, "{2^1023, 2^1023, -2^1023, -2^1023} is 0");
	    {
		    const double dmin = std::numeric_limits<double>::denorm_min();
		    // cancelled large parts leave a subnormal tail: exact, low bits included
		    const floatcascade<5> c(std::array<double, 5>{ 0x1p1023, 0x1p1023, -0x1p1023, -0x1p1023, 3 * dmin });
		    if (c.to_double() != 3 * dmin) {
			    ++nrTestFailures;
			    if (reportTestCases) std::cerr << "FAIL: floatcascade<5> {2^1023, 2^1023, -2^1023, -2^1023, 3 denorm_min} is " << c.to_double() << '\n';
		    }
		    // max plus half its ulp is a tie, rounded to even: infinity; a tail below the tie keeps max
		    const double maxd = (std::numeric_limits<double>::max)();
		    check({ maxd, 0x1p1023, -0x1p1023, 0x1p970 }, std::numeric_limits<double>::infinity(), "max + 2^970 (a tie) is inf");
		    check({ maxd, 0x1p970, -dmin, 0.0 }, maxd, "max + 2^970 - denorm_min is below the tie: max");
		    check({ -maxd, -0x1p970, 0.0, 0.0 }, -std::numeric_limits<double>::infinity(), "-(max + 2^970) is -inf");
		    // the low part's size matters, not only its sign: -16 dmin + dmin leaves the sum below the tie
		    check({ maxd, 0x1p970, -16 * dmin, dmin }, maxd, "max + 2^970 - 15 dmin is below the tie: max");
		    check({ maxd, 0x1p970, -16 * dmin, 17 * dmin }, std::numeric_limits<double>::infinity(), "max + 2^970 + dmin is above the tie: inf");
		    check({ -maxd, -0x1p970, 16 * dmin, -dmin }, -maxd, "-(max + 2^970 - 15 dmin) is -max");
		    check({ maxd, -0x1p970, 0x1p1023, -0x1p1023 - 0x1p971 }, maxd - 0x1p971, "{max, -2^970, ...}: the tie below max, to even");
		    check({ 0x1p1023, 0x1p1023, -0x1p1022, 0.0 }, 0x1p1023 + 0x1p1022, "{2^1023, 2^1023, -2^1022} is 1.5 * 2^1023");
		    check({ maxd, maxd, -maxd, 0.0 }, maxd, "{max, max, -max} is max");
		    // wide cascades: the scale must grow with the number of components, or the scaled sum
		    // overflows again; a fixed factor 16 covered at most 16 components
		    {
			    std::array<double, 64> w{};
			    for (size_t k = 0; k < 32; ++k) { w[k] = 0x1p1023; w[32 + k] = -0x1p1023; }
			    const double z = floatcascade<64>(w).to_double();
			    w[63] = 0.0; w[62] = 3 * dmin;
			    const double t = floatcascade<64>(w).to_double();   // 32 up, 30 down: 2^1024, then a tail
			    w = {};
			    for (size_t k = 0; k < 32; ++k) { w[k] = 0x1p1023; w[32 + k] = -0x1p1023; }
			    w[0] = 0x1p1000;                                      // 31 up, 32 down, plus 2^1000
			    const double u = floatcascade<64>(w).to_double();
			    if (z != 0.0 || t != std::numeric_limits<double>::infinity() || u != -0x1p1023 + 0x1p1000) {
				    ++nrTestFailures;
				    if (reportTestCases) std::cerr << "FAIL: floatcascade<64> sums of +/-2^1023: " << z << ", " << t << ", " << u << '\n';
			    }
		    }
		    // the large parts cancel but leave partials below them: a zero top partial must not read as
		    // an exact cancellation of everything
		    check({ -0x1p1023, -15 * dmin, 0x1p968, 0x1p1023 }, 0x1p968, "{-2^1023, -15 dmin, 2^968, 2^1023} is 2^968");
	    }
	    // an infinity decides the sum: the finite components must not overflow to the other infinity first
	    const double inf = std::numeric_limits<double>::infinity();
	    check({ 0x1p1023, 0x1p1023, -inf, 0.0 }, -inf, "{2^1023, 2^1023, -inf} is -inf");
	    check({ -0x1p1023, -0x1p1023, 1.0, inf }, inf, "{-2^1023, -2^1023, 1, inf} is +inf");
	    if (!std::isnan(floatcascade<4>(std::array<double, 4>{ inf, 1.0, -inf, 0.0 }).to_double())) {
		    ++nrTestFailures;
		    if (reportTestCases) std::cerr << "FAIL: floatcascade<4> {inf, 1, -inf} is not NaN\n";
	    }
	    if (!std::isnan(floatcascade<4>(std::array<double, 4>{ 1.0, std::numeric_limits<double>::quiet_NaN(), inf, 0.0 }).to_double())) {
		    ++nrTestFailures;
		    if (reportTestCases) std::cerr << "FAIL: floatcascade<4> {1, NaN, inf} is not NaN\n";
	    }

	    // the sum does not depend on the order of the components
	    std::mt19937_64 rng(2205);
	    std::uniform_real_distribution<double> mant(-2.0, 2.0);
	    std::uniform_int_distribution<int> expo(-60, 0);
	    int mismatches = 0;
	    for (int i = 0; i < 5000; ++i) {
		    std::array<double, 4> c{};
		    for (double& v : c) v = std::ldexp(mant(rng), expo(rng));
		    if (i % 2 == 0) c[1] = -c[0] + std::ldexp(mant(rng), expo(rng) - 50);   // near-cancellation
		    std::array<double, 4> q = c;
		    std::sort(q.begin(), q.end());
		    const double reference = floatcascade<4>(q).to_double();
		    do {
			    const double got = floatcascade<4>(q).to_double();
			    if (got != reference) { ++mismatches; break; }
		    } while (std::next_permutation(q.begin(), q.end()));
	    }
	    // near overflow, with tails down to a few units of 2^-1074: some orders of the same components
	    // overflow a partial sum and some do not, so the scaled path must agree with the plain one
	    {
		    const double maxd = (std::numeric_limits<double>::max)();
		    const double dmin = std::numeric_limits<double>::denorm_min();
		    std::uniform_int_distribution<int> small(-20, 20);
		    for (int i = 0; i < 3000; ++i) {
			    std::array<double, 4> c{};
			    const double sgn = (rng() & 1) ? 1.0 : -1.0;
			    c[0] = sgn * ((rng() & 1) ? maxd : 0x1p1023);
			    c[1] = -sgn * 0x1p1023;
			    c[2] = sgn * std::ldexp(1.0, 968 + int(rng() % 4)) * ((rng() & 1) ? 1.0 : -1.0);
			    c[3] = small(rng) * dmin;
			    std::array<double, 4> q = c;
			    std::sort(q.begin(), q.end());
			    const double reference = floatcascade<4>(q).to_double();
			    do {
				    const double got = floatcascade<4>(q).to_double();
				    if (got != reference) { ++mismatches; break; }
			    } while (std::next_permutation(q.begin(), q.end()));
		    }
	    }
	    if (mismatches > 0) {
		    nrTestFailures += mismatches;
		    if (reportTestCases) std::cerr << "FAIL: floatcascade<4>::to_double depends on the order of the components in " << mismatches << " of 8000 cases\n";
	    }
	    return nrTestFailures;
    }

    // random expansions whose exact value is known: e0 + e1 rounds once, and a tail that is not a tie
    // with a smaller third component cannot move it, so the reference is the double sum of the first
    // two when that sum is exact or not a tie; a tie is decided by the sign of the third
    template<size_t N>
    int ValidateRounding(bool reportTestCases) {
	    int nrTestFailures = 0;
	    std::mt19937_64 rng(2205);
	    std::uniform_real_distribution<double> mant(1.0, 2.0);
	    std::uniform_int_distribution<int> expo(-60, 60);
	    for (int i = 0; i < 20000; ++i) {
		    const double e0 = std::ldexp(mant(rng), expo(rng));
		    const int u = std::ilogb(e0) - 52;                          // e0's last place
		    // e1 at most half an ulp of e0, often exactly half (a tie)
		    const double e1 = (i % 3 == 0) ? std::ldexp((rng() & 1) ? 1.0 : -1.0, u - 1)
		                                   : std::ldexp(mant(rng) - 1.0, u - 1) * ((rng() & 1) ? 1.0 : -1.0);
		    std::array<double, N> c{};
		    c[0] = e0; c[1] = e1;
		    const double third = (N > 2) ? std::ldexp(mant(rng), u - 60) * ((rng() & 1) ? 1.0 : -1.0) : 0.0;
		    if constexpr (N > 2) c[2] = third;
		    double expected = e0 + e1;
		    const bool tie = (std::abs(e1) == std::ldexp(1.0, u - 1));
		    if (tie && N > 2) {
			    // the third component breaks the tie: away from e0 when it has e1's sign
			    const double up = std::nextafter(e0, (e1 > 0.0) ? INFINITY : -INFINITY);
			    expected = ((third > 0.0) == (e1 > 0.0)) ? up : e0;
		    }
		    const double got = floatcascade<N>(c).to_double();
		    if (got != expected) {
			    ++nrTestFailures;
			    if (reportTestCases && nrTestFailures < 10) std::cerr << "FAIL: floatcascade<" << N << ">(" << e0 << ", " << e1 << ", " << third << ") = " << got << " expected " << expected << '\n';
		    }
	    }
	    return nrTestFailures;
    }

}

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
	
	std::string test_suite  = "floatcascade rounding validation";
	std::string test_tag    = "rounding";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	//nrOfFailedTestCases += ValidateAny(reportTestCases);

	// basic algorithm
	//     ...


	nrOfFailedTestCases += ReportTestResult(ValidateSpecialRoundingCases<3>(reportTestCases), test_tag, "special rounding cases");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(ValidateSpecialRoundingCases<3>(reportTestCases), test_tag, "to_double ties, 3 components");
	nrOfFailedTestCases += ReportTestResult(ValidateSpecialRoundingCases<4>(reportTestCases), test_tag, "to_double ties, 4 components");
	nrOfFailedTestCases += ReportTestResult(ValidateSpecialRoundingCases<5>(reportTestCases), test_tag, "to_double ties, 5 components");
	nrOfFailedTestCases += ReportTestResult(ValidateRounding<2>(reportTestCases), test_tag, "to_double of random pairs");
	nrOfFailedTestCases += ReportTestResult(ValidateRounding<3>(reportTestCases), test_tag, "to_double of random triples");
	nrOfFailedTestCases += ReportTestResult(ValidateRounding<4>(reportTestCases), test_tag, "to_double of random quadruples");
	nrOfFailedTestCases += ReportTestResult(ValidateUnorderedComponents(reportTestCases), test_tag, "to_double of unordered components");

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
