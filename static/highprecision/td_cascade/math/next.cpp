// next.cpp: test suite runner for nextafter/nextbefore functions for triple-double cascade (td_cascade) floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <limits>
#include <string>
#include <universal/number/td_cascade/td_cascade.hpp>
#include <universal/verification/test_suite.hpp>

// nextafter steps one unit of the last limb: strictly toward the target, undone by a step back,
// the target itself for equal operands, the smallest double from zero, and NaN for a NaN (#2205). It did not exist for this type (#2238)
template<typename Real>
int VerifyNextAfter(bool reportTestCases) {
	int nrOfFailedTests = 0;
	auto fail = [&](const std::string& what, const Real& x) {
		++nrOfFailedTests;
		if (reportTestCases) std::cerr << "FAIL: " << what << " at " << x << '\n';
	};
	const double inf = std::numeric_limits<double>::infinity();
	const Real up(inf), down(-inf);
	const Real values[] = { Real(1.0), Real(-1.0), Real(0.1), Real(3.0) / Real(7.0), Real(1.0e300), Real(-2.5e-300),
	                        Real(1.0) + Real(std::ldexp(1.0, -80)), Real(-1024.0) - Real(std::ldexp(1.0, -70)),
	                        // a last limb of half an ulp of the one above: the step carries into it
	                        Real(1.0, std::ldexp(1.0, -60), std::ldexp(1.0, -113)), Real(-1.0, -std::ldexp(1.0, -60), -std::ldexp(1.0, -113)),
	                        // summed, so the limbs are normalized: a step can carry through every one
	                        Real(1.0 + std::ldexp(1.0, -52)) + Real(std::ldexp(1.0, -53)) + Real(std::ldexp(1.0, -106)),
	                        // a zero last limb
	                        Real(1.0) + Real(std::ldexp(1.0, -60)) };
	for (const Real& x : values) {
		const Real a = nextafter(x, up), b = nextafter(x, down);
		if (!(a > x)) fail("nextafter(x, +inf) is not above x", x);
		if (!(b < x)) fail("nextafter(x, -inf) is not below x", x);
		if (!(nextafter(a, down) == x)) fail("a step up and back does not return x", x);
		if (!(nextafter(b, up) == x)) fail("a step down and back does not return x", x);
		if (!(nextafter(x, x) == x)) fail("nextafter(x, x) is not x", x);
		if (!(nextafter(x, a) == a)) fail("nextafter(x, next) is not next", x);
		if (!(nexttoward(x, up) == a) || !(nexttoward(x, down) == b)) fail("nexttoward differs from nextafter", x);
	}
	{
		// every lower limb an exact half-ulp tie: the step carries and clears them, and above x the
		// values are then as dense as the subnormals ((1 + 2^-52, -(2^-53 - 2^-106), t) for any tiny
		// t), so no step size round-trips. The step moves strictly up, and the step back stays in
		// (x, a): it never skips over x.
		const Real x(1.0, std::ldexp(1.0, -53), std::ldexp(1.0, -106));
		const Real a = nextafter(x, up), back = nextafter(a, down);
		if (!(a > x)) fail("nextafter(x, +inf) is not above x", x);
		if (!(x < back && back < a)) fail("the step back from a carry across tie limbs leaves (x, a)", x);
	}
	const Real zero(0.0);
	const Real tiny(std::numeric_limits<double>::denorm_min());
	if (!(nextafter(zero, Real(1.0)) == tiny)) fail("nextafter(0, 1) is not the smallest double", zero);
	if (!(nextafter(zero, Real(-1.0)) == -tiny)) fail("nextafter(0, -1) is not minus the smallest double", zero);
	// a step to zero keeps the sign of the side it comes from, as std::nextafter does
	{
		const Real fromBelow = nextafter(-tiny, Real(1.0)), fromAbove = nextafter(tiny, Real(-1.0));
		if (!fromBelow.iszero() || !std::signbit(double(fromBelow))) fail("nextafter(-denorm_min, 1) is not -0", -tiny);
		if (!fromAbove.iszero() || std::signbit(double(fromAbove))) fail("nextafter(denorm_min, -1) is not +0", tiny);
	}
	// past max() is infinity, a clean one: the low limb's residual made it (inf, -inf), which read as NaN
	const Real top = nextafter((std::numeric_limits<Real>::max)(), up);
	if (!top.isinf() || !(top > Real(0.0)) || !std::isinf(double(top))) fail("nextafter(max, +inf) is not +inf", top);
	const Real bottom = nextafter(std::numeric_limits<Real>::lowest(), down);
	if (!bottom.isinf() || !(bottom < Real(0.0)) || !std::isinf(double(bottom))) fail("nextafter(lowest, -inf) is not -inf", bottom);
	// a step from an infinity toward the finite range is the finite extreme, and back out is the
	// infinity again (#2259)
	if (!(nextafter(up, down) == (std::numeric_limits<Real>::max)())) fail("nextafter(+inf, -inf) is not max()", up);
	if (!(nextafter(down, up) == std::numeric_limits<Real>::lowest())) fail("nextafter(-inf, +inf) is not lowest()", down);
	if (!(nexttoward(up, down) == (std::numeric_limits<Real>::max)())) fail("nexttoward(+inf, -inf) is not max()", up);
	if (!(nexttoward(down, up) == std::numeric_limits<Real>::lowest())) fail("nexttoward(-inf, +inf) is not lowest()", down);
	if (!(nextafter(up, Real(0.0)) == (std::numeric_limits<Real>::max)())) fail("nextafter(+inf, 0) is not max()", up);
	if (!nextafter(up, up).isinf() || !nextafter(down, down).isinf()) fail("nextafter(inf, inf) is not inf", up);
	const Real nan(std::numeric_limits<double>::quiet_NaN());
	if (!nextafter(nan, Real(1.0)).isnan()) fail("nextafter(NaN, 1) is not NaN", nan);
	if (!nextafter(Real(1.0), nan).isnan()) fail("nextafter(1, NaN) is not NaN", Real(1.0));
	return nrOfFailedTests;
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

	std::string test_suite  = "triple-double cascade mathlib nextafter/nextbefore function validation";
	std::string test_tag    = "nextafter/nextbefore";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyNextAfter<td_cascade>(true), "td_cascade", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors
#else

	nrOfFailedTestCases += ReportTestResult(VerifyNextAfter<td_cascade>(reportTestCases), "td_cascade", test_tag);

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
