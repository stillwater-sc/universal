// api.cpp: construction, bounds, membership, printing and traits of the valid interval type
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A valid is a pair of poxels: a lattice point (an even key) or the open tile between two (an odd
// key) at each end. It is trivially constructible since #2336, like posit and cfloat: a default
// constructed valid holds no value, and valid{} or valid(0) is zero.
#include <universal/utility/directives.hpp>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <sstream>
#include <string>
#include <type_traits>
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

template<typename T>
std::string text(const T& v) {
	std::ostringstream s;
	s << v;
	return s.str();
}

int VerifyConstruction(bool report) {
	int f = 0;
	static_assert(std::is_trivially_default_constructible_v<Valid>, "valid is trivially default constructible (#2336)");
	static_assert(std::is_trivially_copyable_v<Valid>, "valid is trivially copyable");
	const Valid zero{};
	f += expect(zero.isexact() && zero.iszero(), "value initialization is exact zero", report);
	f += expect(zero.lb() == Poxel(Posit(0)) && zero.ub() == Poxel(Posit(0)), "zero bounds", report);
	f += expect(Valid(0) == zero, "valid(0) is valid{}", report);

	const Valid one(Posit(1));
	f += expect(one.isexact(), "posit construction is exact", report);
	f += expect(one.lb() == Poxel(Posit(1)) && one.ub() == Poxel(Posit(1)), "point bounds", report);

	const Valid inexact(0.1);
	f += expect(inexact.isinterval(), "inexact native construction creates an interval", report);
	f += expect(inexact.lower_open() && inexact.upper_open(), "rounded native bounds are open", report);
	f += expect(inexact.lower<long double>() < 0.1L, "native lower enclosure", report);
	f += expect(inexact.upper<long double>() > 0.1L, "native upper enclosure", report);

	const Valid range(Posit(1), Posit(2), true, false);
	f += expect(range.lower<double>() == 1.0 && range.upper<double>() == 2.0, "explicit bounds", report);
	f += expect(range.lubit() && !range.uubit(), "explicit openness", report);

	Valid upperOpen{};
	upperOpen.setinterval(Posit(1), Posit(2), false, true);
	f += expect(upperOpen.lower_closed() && upperOpen.upper_open(), "setinterval upper openness", report);
	f += expect(upperOpen.ub().key() == Poxel(Posit(2)).key() - 1, "setinterval decrements upper poxel key", report);
	f += expect(!upperOpen.contains(2.0), "upper-open endpoint is excluded", report);

	f += expect((one + 2).isexact() && (2 + one).lb() == Poxel(Posit(3)), "native addition operators", report);
	f += expect((one * 3).isexact() && (3 * one).lb() == Poxel(Posit(3)), "native multiplication operators", report);

	// an upper end below the lower one wraps through +-inf (#2001: it was NaR)
	const Valid wrapped(Posit(2), Posit(1));
	f += expect(!wrapped.isnar() && wrapped.contains_infinity() && wrapped.contains(5) && wrapped.contains(-5) && wrapped.contains(1) && !wrapped.contains(1.5), "reversed bounds wrap through inf", report);
	// 0.101 and 0.1 share one tile, so the run from one to the other goes all the way around
	f += expect(Valid(0.101, 0.1).isfull() && Valid(0.75, 1.25).contains_infinity() == false, "reversed native bounds in one tile are the whole circle", report);
	const Valid nativeWrapped(1.25, 0.75);
	f += expect(nativeWrapped.contains(0.75) && nativeWrapped.contains(1.25) && nativeWrapped.contains(-100) && !nativeWrapped.contains(1.0), "reversed native bounds wrap, from the tile of each", report);
	f += expect(Valid(-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()).isfull(), "[-inf, inf] is the whole circle", report);
	f += expect(!Valid(-1, 1u).isnar() && !Valid(-1, 1u).contains_infinity(), "mixed-sign integral bounds preserve ordering", report);
	f += expect(Valid(1u, -1).contains_infinity() && Valid(1u, -1).contains(-1) && !Valid(1u, -1).contains(0), "reversed mixed-sign integral bounds wrap", report);
	{
		// an integer and a float compared exactly: 2^53 + 1 rounds to 2^53 where long double is
		// double (MSVC), which made the reversed pair one tile. Both lie past maxpos of posit<7,1>,
		// in the tile (maxpos, inf).
		using V7 = sw::universal::valid<7, 1>;
		f += expect(V7(9007199254740993ULL, 9007199254740992.0).isfull(), "a reversed integer and float in one tile are the whole circle", report);
		f += expect(V7(9007199254740992.0, 9007199254740993ULL).tiles() == 1u, "an ordered float and integer in one tile are that tile", report);
		f += expect(V7(-9007199254740993LL, -9007199254740992.0).tiles() == 1u && V7(-9007199254740992.0, -9007199254740993LL).isfull(), "negative integer and float ends", report);
		f += expect(V7(3, 2.5).contains_infinity() && V7(2.5, 3).tiles() == V7(2.5, 3.0).tiles() && V7(2, 2.0).isexact(), "integer and float ends of different and equal value", report);
		f += expect(V7(1, std::numeric_limits<double>::infinity()).hi_key() == V7::kinf && V7(-std::numeric_limits<double>::infinity(), 1).lo_key() == V7::kinf, "integer and infinite ends", report);
	}
	{
		// a posit or poxel NaR is never a member, though its tile key is that of +-inf (#2001)
		using V7 = sw::universal::valid<7, 1>;
		const V7::poxel_type narTile(sw::universal::SpecificValue::nar);
		const V7::posit_type narPosit(sw::universal::SpecificValue::nar);
		f += expect(!V7::full().contains(narTile) && !V7::infinity().contains(narTile) && !V7::full().contains(narPosit) && !V7::infinity().contains(narPosit), "a NaR is not a member of a set that holds inf", report);
		f += expect(V7::infinity().contains(std::numeric_limits<double>::infinity()) && V7::full().contains(V7::posit_type(1)), "infinities and posits are still members", report);
	}
	const Valid nativeOverflow(1.0, 1.0e300);
	f += expect(!nativeOverflow.isnar() && nativeOverflow.upper_open(), "native overflow has an unbounded upper poxel", report);

	f += expect(Valid::nar().isnar(), "valid::nar constructs NaR", report);
	{
		// setnar() and a failed setinterval() on a default-constructed valid write whole ends: the
		// members are trivial, and a bit-setting setnar() read their indeterminate limbs
		sw::universal::valid<79, 2, std::uint32_t> wide;
		wide.setnar();
		f += expect(wide.isnar(), "setnar on a default-constructed valid<79,2>", report);
		sw::universal::valid<79, 2, std::uint32_t> reversed;
		reversed.setinterval(sw::universal::posit<79, 2, std::uint32_t>(2), sw::universal::posit<79, 2, std::uint32_t>(1));
		f += expect(!reversed.isnar() && reversed.contains_infinity() && reversed.contains(2) && reversed.contains(1) && !reversed.contains(1.5), "a reversed setinterval on a default-constructed valid<79,2> wraps", report);
	}
	Poxel narPxl(sw::universal::SpecificValue::nar);
	f += expect(Valid(narPxl, Poxel(Posit(1))).isnar(), "NaR poxel bound forms NaR", report);
	f += expect(Valid(Poxel(Posit(2)), Poxel(Posit(1))) == Valid(Posit(2), Posit(1)), "reversed poxel keys wrap, as posits do", report);
	return f;
}

// contains(v): the value's own tile lies between the ends, for every arithmetic type (#2336). It
// compared through long double, so a float that rounds onto an end was taken as a member of an
// interval that excludes it, and an int read as a double missed an unbounded end tile.
int VerifyContains(bool report) {
	using sw::universal::SpecificValue;
	int f = 0;
	const Valid a(Posit(0.5), Posit(0.75));
	f += expect(!a.contains(0) && !a.contains(0.0f) && !a.contains(0.0L), "[0.5, 0.75] does not contain 0", report);
	f += expect(a.contains(0.625f) && a.contains(0.625) && a.contains(0.625L), "[0.5, 0.75] contains 0.625, as float, double, long double", report);
	const Valid toEnd(Poxel(Posit(1)), Poxel(SpecificValue::infpos));
	f += expect(toEnd.contains(100) && toEnd.contains(100000) && toEnd.contains(1.0e30f) && toEnd.contains(1.0e300L), "[1, inf) contains 100 and far beyond", report);
	f += expect(!toEnd.contains(-1) && !toEnd.contains(0u), "[1, inf) excludes -1 and 0", report);
	f += expect(!toEnd.contains(std::numeric_limits<double>::infinity()) && !toEnd.contains(std::nan("")), "inf and NaN are not members", report);
	f += expect(!Valid::nar().contains(0.0) && !Valid::nar().contains(0), "NaR contains no values", report);
	// valid<31,2>: an end just above 1 that a float rounds onto
	using V32 = sw::universal::valid<31, 2>;
	const V32 justAbove(1.0 + std::ldexp(1.0, -26), 2.0);
	f += expect(!justAbove.contains(1.0f) && !justAbove.contains(1) && !justAbove.contains(1.0), "[1 + 2^-26, 2] excludes 1", report);
	f += expect(justAbove.contains(1.5f) && justAbove.contains(2), "[1 + 2^-26, 2] contains 1.5 and 2", report);
	f += expect(!Valid(Posit(1), Posit(2), true, false).contains(1) && Valid(Posit(1), Posit(2), true, false).contains(2), "open and closed ends with int", report);
	return f;
}

// lower() and upper() round outward into the target type (#2336): they rounded to nearest, so
// upper<double>() of valid<63,2> just above 1 was 1, an end below the interval
int VerifyDirectedBounds(bool report) {
	using sw::universal::SpecificValue;
	int f = 0;
	using V64 = sw::universal::valid<63, 2>;
	sw::universal::posit<63, 2> justAbove(1.0);
	++justAbove;
	const V64 v(justAbove, justAbove);
	f += expect(v.upper<double>() > 1.0 && v.upper<float>() > 1.0f, "upper<double, float> above 1 for 1 + 2^-60", report);
	f += expect(v.lower<double>() == 1.0 && v.lower<float>() == 1.0f, "lower<double, float> at or below", report);
	f += expect(v.upper<long double>() > 1.0L && v.lower<long double>() >= 1.0L, "long double bounds of 1 + 2^-60", report);
	const V64 third = V64(1) / V64(3);
	// against the neighbors of 1/3 in each type, exact on every platform (long double is double on
	// MSVC): 1.0f / 3 rounds above 1/3, 1.0 / 3 below it
	const float  fAbove = 1.0f / 3.0f, fBelow = std::nextafter(fAbove, 0.0f);
	const double dBelow = 1.0 / 3.0,   dAbove = std::nextafter(dBelow, 1.0);
	f += expect(third.lower<float>() <= fBelow && third.upper<float>() >= fAbove, "float bounds enclose 1/3", report);
	f += expect(third.lower<double>() <= dBelow && third.upper<double>() >= dAbove, "double bounds enclose 1/3", report);
	const Valid rational(Posit(1.5), Posit(2.5));
	f += expect(rational.lower<int>() == 1 && rational.upper<int>() == 3, "int bounds round outward: [1.5, 2.5] -> [1, 3]", report);
	const Valid toEnd(Poxel(Posit(1)), Poxel(SpecificValue::infpos));
	f += expect(toEnd.upper<int>() == INT_MAX && std::isinf(toEnd.upper<double>()), "an unbounded end is INT_MAX for int, inf for double", report);
	const Valid fromEnd(Poxel(SpecificValue::infneg), Poxel(Posit(-1)));
	f += expect(fromEnd.lower<int>() == INT_MIN && fromEnd.lower<double>() < 0.0 && std::isinf(fromEnd.lower<double>()), "an unbounded lower end", report);
	f += expect(std::isnan(Valid::nar().lower<double>()) && std::isnan(Valid::nar().upper<double>()), "NaR native bounds are NaN", report);
	return f;
}

int VerifyPrinting(bool report) {
	int f = 0;
	const Valid range(Posit(1), Posit(2), true, false);
	f += expect(text(range).front() == '(' && text(range).back() == ']', "interval stream formatting", report);
	f += expect(text(Valid(Posit(1))) == "1", "exact stream formatting", report);
	f += expect(text(Valid::nar()) == "[nar]", "NaR stream formatting", report);
	// one open tile prints once (#2336): it printed ((1024, inf), (1024, inf))
	f += expect(text(Valid(1.0e300)) == "(1024, inf)", "valid<7,1>(1e300) prints (1024, inf)", report);
	f += expect(text(Valid(0.1)) == text(Valid(0.1).lb()), "an open tile prints as one poxel", report);

	using LargePoxel = sw::universal::poxel<80, 2, std::uint32_t>;
	using LargeValid = sw::universal::valid<79, 2, std::uint32_t>;
	const LargePoxel largestPxl(sw::universal::SpecificValue::maxpos);
	f += expect(text(LargeValid(largestPxl)) == text(largestPxl), "exact stream preserves poxel endpoint text", report);

	f += expect(sw::universal::type_tag(range) == "valid<7,1>", "type tag", report);
	const std::string bits = sw::universal::to_binary(range);
	f += expect(!bits.empty() && bits.front() == '(' && bits.back() == ']', "binary interval formatting", report);
	return f;
}

int VerifyLimits(bool report) {
	int f = 0;
	using L = std::numeric_limits<Valid>;
	f += expect(L::is_specialized && !L::is_exact && L::has_infinity && L::has_quiet_NaN, "traits", report);
	f += expect(L::round_style == std::round_indeterminate, "round_style is indeterminate: outward enclosure (#2336)", report);
	f += expect(L::quiet_NaN().isnar() && L::signaling_NaN().isnar(), "quiet_NaN and signaling_NaN are NaR", report);
	f += expect(L::max() == Valid(Posit(sw::universal::SpecificValue::maxpos)) && L::min() == Valid(Posit(sw::universal::SpecificValue::minpos)), "max and min", report);
	f += expect(L::lowest() == -L::max() && L::infinity() == Valid::infinity() && L::infinity().isinf(), "lowest, infinity (the point at +-inf, #2001)", report);
	f += expect(L::epsilon() == Valid(std::numeric_limits<Posit>::epsilon()) && L::digits == std::numeric_limits<Posit>::digits, "epsilon and digits follow the posit", report);
	return f;
}

// wider and multi-limb configurations
int VerifyWideConfigurations(bool report) {
	int f = 0;
	using V16 = sw::universal::valid<95, 2, std::uint16_t>;
	const V16 a(1.5), b(2.25);
	f += expect((a + b).isexact() && (a + b).lower<double>() == 3.75, "valid<95,2,uint16_t> exact addition", report);
	f += expect((a * b).isexact() && (a * b).lower<double>() == 3.375, "valid<95,2,uint16_t> exact product", report);
	const V16 third = V16(1) / V16(3);
	// narrower than long double: its 1/3 lies outside, and contains is exact (#2336)
	f += expect(third.isinterval() && (third * V16(3)).contains(1), "valid<95,2,uint16_t> 3 (1/3) encloses 1", report);
	f += expect(third.upper<double>() - third.lower<double>() < 1.0e-15, "valid<95,2,uint16_t> 1/3 is narrow", report);
	using V128 = sw::universal::valid<127, 2, std::uint32_t>;
	f += expect((V128(7) - V128(7)).iszero() && V128(-2) < V128(3), "valid<127,2>", report);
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
	std::string test_suite  = "valid API";
	std::string test_tag    = "api";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyContains(true), "valid", "contains");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyConstruction(reportTestCases), "valid<7,1>", "construction");
	nrOfFailedTestCases += ReportTestResult(VerifyContains(reportTestCases), "valid", "contains");
	nrOfFailedTestCases += ReportTestResult(VerifyDirectedBounds(reportTestCases), "valid", "lower, upper");
	nrOfFailedTestCases += ReportTestResult(VerifyPrinting(reportTestCases), "valid", "printing");
	nrOfFailedTestCases += ReportTestResult(VerifyLimits(reportTestCases), "valid<7,1>", "numeric_limits");
	nrOfFailedTestCases += ReportTestResult(VerifyWideConfigurations(reportTestCases), "valid", "wide configurations");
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
