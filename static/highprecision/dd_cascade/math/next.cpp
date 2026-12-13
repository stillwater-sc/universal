// next.cpp: test suite runner for nextafter/nextbefore functions for double-double cascade (dd_cascade) floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <limits>
#include <universal/number/dd_cascade/dd_cascade.hpp>
#include <universal/verification/test_suite.hpp>

// generate specific test case
template<typename Ty>
void GenerateTestCase(Ty fa, Ty fb) {
	unsigned precision = 25;
	unsigned width = 30;
	Ty fref;
	sw::universal::dd_cascade a, b, ref, v;
	a = fa;
	b = fb;
	fref = std::nextafter(fa, fb);
	ref = fref;
	v = sw::universal::nextafter(a, b);
	auto oldPrec = std::cout.precision();
	std::cout << std::setprecision(precision);
	std::cout << " -> nextafter(" << fa << "," << fb << ") = " << std::setw(width) << fref << std::endl;
	std::cout << " -> nextafter( " << a << "," << b << ")  = " << v << '\n' << to_binary(v) << '\n';
	std::cout << to_binary(ref) << "\n -> reference\n";
	std::cout << (ref == v ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(oldPrec);
}

// nextafter steps one unit of the last limb: strictly toward the target, undone by a step back,
// the target itself for equal operands, the smallest double from zero, and NaN for a NaN (#2205)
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
	                        // a low limb of half an ulp of the high one: the step carries into the high limb
	                        Real(1.0) + Real(std::ldexp(1.0, -53)), Real(-1.0) - Real(std::ldexp(1.0, -53)),
	                        Real(1.0 + std::ldexp(1.0, -52)) + Real(std::ldexp(1.0, -53)) };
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
	const Real zero(0.0);
	const Real tiny(std::numeric_limits<double>::denorm_min());
	if (!(nextafter(zero, Real(1.0)) == tiny)) fail("nextafter(0, 1) is not the smallest double", zero);
	if (!(nextafter(zero, Real(-1.0)) == -tiny)) fail("nextafter(0, -1) is not minus the smallest double", zero);
	// a step to zero keeps the sign of the side it comes from, as std::nextafter does
	if (!std::signbit(double(Real(-0.0)))) fail("double(-0) is not -0", Real(-0.0));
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

	std::string test_suite  = "double-double cascade mathlib nextafter/nextbefore function validation";
	std::string test_tag    = "nextafter/nextbefore";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	auto defaultPrecision = std::cout.precision();

	GenerateTestCase(1.0, 2.0);


	//nrOfFailedTestCases += ReportTestResult(VerifyNextFunction<dd_cascade>("Manual Testing", reportTestCases), "dd_cascade", test_tag);

	std::cout << std::setprecision(defaultPrecision);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors
#else

	nrOfFailedTestCases += ReportTestResult(VerifyNextAfter<dd_cascade>(reportTestCases), "dd_cascade", test_tag);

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
