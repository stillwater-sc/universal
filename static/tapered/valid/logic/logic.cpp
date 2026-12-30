// logic.cpp: comparisons, sign and hull of valid intervals
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The orderings are the certain ones: x < y when every member of x is below every member of y,
// and x <= y when every member is at or below, sup(x) <= inf(y) (the user's decision on #2336).
// NaR and an unbounded end that matters are unordered. == compares the encodings.
#include <universal/utility/directives.hpp>
#include <cstdlib>
#include <iostream>
#include <string>
#include <universal/number/valid/valid.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using Posit = sw::universal::posit<7, 1>;
using Poxel = sw::universal::poxel<8, 1>;
using Valid = sw::universal::valid<7, 1>;

int expect(bool ok, const char* what, bool report) {
	if (ok) return 0;
	if (report) std::cerr << "FAIL: " << what << '\n';
	return 1;
}

int VerifyEquality(bool report) {
	int f = 0;
	const Valid a(Posit(1), Posit(2)), same(Posit(1), Posit(2)), differentlyOpen(Posit(1), Posit(2), true, false);
	f += expect(a == same, "structural equality", report);
	f += expect(a != differentlyOpen, "openness participates in equality", report);
	f += expect(Valid::nar() == Valid::nar() && Valid(1) != Valid::nar(), "== compares the encodings, NaR included", report);
	return f;
}

int VerifyCertainlyLess(bool report) {
	using sw::universal::SpecificValue;
	int f = 0;
	const Valid a(Posit(1), Posit(2)), b(Posit(3), Posit(4)), touching(Posit(2), Posit(3)), touchingOpen(Posit(2), Posit(3), true, false);
	f += expect(a < b, "disjoint interval less-than ordering", report);
	f += expect(b > a, "disjoint interval greater-than ordering", report);
	f += expect(!(a < touching), "closed touching intervals are not strictly ordered", report);
	f += expect(a < touchingOpen, "an excluded touching point is strictly ordered", report);
	// every element of the left below every element of the right (#2080)
	const Valid overlapping(Posit(1.5), Posit(3)), nested(Posit(1.25), Posit(1.75)), aOpenAbove(Posit(1), Posit(2), false, true);
	f += expect(!(a < overlapping) && !(overlapping < a), "overlapping intervals are unordered", report);
	f += expect(!(a < nested) && !(nested < a), "nested intervals are unordered", report);
	f += expect(aOpenAbove < touching, "an open upper end touching a closed lower end is ordered", report);
	f += expect(aOpenAbove < touchingOpen, "two open ends touching are ordered", report);
	f += expect(Valid(1) < Valid(2) && !(Valid(2) < Valid(1)) && !(Valid(1) < Valid(1)), "exact points order as their values", report);
	f += expect(Valid(-2) < Valid(Posit(-1), Posit(0)), "a negative point below an interval up to zero", report);
	f += expect(!(Valid(0) < Valid(Posit(0), Posit(1))), "a point at a closed lower end is not below it", report);
	f += expect(Valid(0) < Valid(Posit(0), Posit(1), true, false), "a point at an open lower end is below it", report);
	f += expect(!(Valid::nar() < a) && !(a < Valid::nar()), "NaR intervals are unordered", report);
	const Valid positiveUnbounded(Poxel(Posit(1)), Poxel(SpecificValue::infpos)), negativeUnbounded(Poxel(SpecificValue::infneg), Poxel(Posit(-1)));
	f += expect(!(positiveUnbounded < b), "positive infinity upper bound is unordered", report);
	f += expect(!(a < negativeUnbounded), "negative infinity lower bound is unordered", report);
	f += expect(negativeUnbounded < a && a < Valid(Poxel(Posit(3)), Poxel(SpecificValue::infpos)), "an unbounded end that does not matter is ordered", report);
	return f;
}

// sup(x) <= inf(y), openness respected (#2336): until then <= was < || ==, so a point at an
// interval's closed lower end was not <= it, and an interval was <= itself
int VerifyCertainlyLessOrEqual(bool report) {
	using sw::universal::SpecificValue;
	int f = 0;
	const Valid a(Posit(1), Posit(2)), same(Posit(1), Posit(2)), b(Posit(3), Posit(4)), touching(Posit(2), Posit(3));
	const Valid overlapping(Posit(1.5), Posit(3)), differentlyOpen(Posit(1), Posit(2), true, false);
	f += expect(Valid(1) <= Valid(Posit(1), Posit(2)), "a point at a closed lower end is <= the interval", report);
	f += expect(Valid(Posit(1), Posit(2)) >= Valid(1), ">= of the same pair", report);
	f += expect(a <= touching && touching >= a, "closed intervals that touch are <=", report);
	f += expect(Valid(Posit(1), Posit(2), false, true) <= touching, "an open upper end touching a closed lower end is <=", report);
	f += expect(a <= Valid(Posit(2), Posit(3), true, false), "a closed upper end touching an open lower end is <=", report);
	f += expect(!(a <= same) && !(a >= same), "an interval of width is not <= itself", report);
	f += expect(Valid(1) <= Valid(1) && Valid(1) >= Valid(1), "a point is <= and >= itself", report);
	f += expect(Valid(1) <= Valid(2) && !(Valid(2) <= Valid(1)), "points order as their values", report);
	f += expect(a <= b && !(b <= a), "disjoint intervals", report);
	f += expect(!(a <= overlapping) && !(overlapping <= a), "overlapping intervals are unordered", report);
	f += expect(!(a <= differentlyOpen) && !(differentlyOpen <= a), "nested ends of different openness are unordered", report);
	f += expect(!(Valid::nar() <= a) && !(a <= Valid::nar()) && !(Valid::nar() <= Valid::nar()), "NaR is unordered, itself included", report);
	f += expect(!(Valid::nar() >= Valid::nar()), "NaR is not >= itself", report);
	const Valid positiveUnbounded(Poxel(Posit(1)), Poxel(SpecificValue::infpos));
	f += expect(!(positiveUnbounded <= positiveUnbounded) && !(positiveUnbounded <= b), "an unbounded upper end is not <=", report);
	f += expect(a <= Valid(Poxel(Posit(2)), Poxel(SpecificValue::infpos)), "an unbounded end that does not matter", report);
	// x <= y is x < y wherever the ends do not touch
	const Valid samples[] = { a, b, touching, overlapping, differentlyOpen, Valid(1), Valid(2), Valid(0.1), Valid(-3), Valid(Posit(-1), Posit(1)) };
	for (const Valid& x : samples)
		for (const Valid& y : samples)
			if (x < y) f += expect(x <= y, "x < y implies x <= y", report);
	return f;
}

int VerifySignAndHull(bool report) {
	using sw::universal::valid_sign;
	int f = 0;
	const Valid nar = Valid::nar(), a(Posit(1), Posit(2)), b(Posit(3), Posit(4));
	f += expect(nar.sign() == valid_sign::undecidable, "NaR sign is undecidable", report);
	f += expect(Valid(0).sign() == valid_sign::zero, "exact zero sign", report);
	f += expect(Valid(Posit(1), Posit(2)).sign() == valid_sign::positive, "positive interval sign", report);
	f += expect(Valid(Posit(-2), Posit(-1)).sign() == valid_sign::negative, "negative interval sign", report);
	f += expect(Valid(Posit(-1), Posit(1)).sign() == valid_sign::undecidable, "cross-zero interval sign", report);
	f += expect(Valid(Posit(0), Posit(1)).sign() == valid_sign::undecidable, "zero-touching interval sign", report);
	f += expect(hull(nar, a).isnar() && hull(a, nar).isnar(), "hull with a NaR input is NaR (#2360)", report);
	f += expect(hull(Valid::empty(), a) == a && hull(a, Valid::empty()) == a, "hull ignores the empty set", report);
	f += expect(hull(nar, Valid::empty()).isnar() && hull(Valid::empty(), nar).isnar(), "hull of NaR and the empty set is NaR", report);
	f += expect(hull(a, b) == Valid(Posit(1), Posit(4)), "hull spans both intervals", report);
	return f;
}

}  // anonymous namespace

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
	std::string test_suite  = "valid logic";
	std::string test_tag    = "logic";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyCertainlyLessOrEqual(true), "valid<7,1>", "<= >=");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyEquality(reportTestCases), "valid<7,1>", "== !=");
	nrOfFailedTestCases += ReportTestResult(VerifyCertainlyLess(reportTestCases), "valid<7,1>", "< >");
	nrOfFailedTestCases += ReportTestResult(VerifyCertainlyLessOrEqual(reportTestCases), "valid<7,1>", "<= >=");
	nrOfFailedTestCases += ReportTestResult(VerifySignAndHull(reportTestCases), "valid<7,1>", "sign and hull");
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime error: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
