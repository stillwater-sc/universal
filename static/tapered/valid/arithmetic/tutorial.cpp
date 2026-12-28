// tutorial.cpp: the classic numerical traps, each enclosed by a valid
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Rump's polynomial, the Muller-Kahan recurrence, a near-singular matrix, the BBP tail, Griewank's
// function and the quadratic formula: the enclosure holds the exact answer, and where the floating
// answer is wrong the valid says so by its width or an undecidable sign.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <universal/number/valid/valid.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

template<typename Valid>
bool contains(const Valid& v, long double x) {
	return v.contains(x);
}

template<typename V>
V rump() {
	const V a(77617), b(33096);
	const V b2 = b * b, b4 = b2 * b2, b6 = b4 * b2, b8 = b4 * b4, a2 = a * a;
	return V(333.75) * b6 + a2 * (V(11) * a2 * b2 - b6 - V(121) * b4 - V(2)) + V(5.5) * b8 + a / (V(2) * b);
}

template<typename V>
V bbp_tail() {
	V sum(0), factor(1);
	for (int k = 15; k <= 40; ++k) {
		sum += factor * (V(4) / V(8 * k + 1) - V(2) / V(8 * k + 4) - V(1) / V(8 * k + 5) - V(1) / V(8 * k + 6));
		factor /= V(16);
	}
	V scale(1);
	for (int k = 0; k < 15; ++k)
		scale /= V(16);
	const V                      remainder = factor * V(4) / V(8 * 41 + 1) * V(16) / V(15);
	const typename V::poxel_type zeroPxl(0);
	const V                      remainderRange(zeroPxl, remainder.ub());
	return scale * (sum + remainderRange);
}

int VerifyPoxelConversions(bool report) {
	using namespace sw::universal;
	int f = 0;
	auto check = [&](bool ok, const char* what) { if (!ok) { ++f; if (report) std::cerr << "FAIL: " << what << '\n'; } };
	using Poxel8 = poxel<8, 1>;
	using V32    = valid<31, 2, std::uint32_t>;

	// A single poxel is not an enclosure after sticky arithmetic.
	const Poxel8 pxl = Poxel8(1) / Poxel8(3);
	check(pxl.ubit(), "poxel third is open");
	check(to_valid(pxl).lb() == pxl && to_valid(pxl).ub() == pxl, "manual poxel conversion");
	check(add_valid(Poxel8(1), pxl) == to_valid(Poxel8(1)) + to_valid(pxl), "poxel addition to valid");
	check(add_valid(Poxel8(1), pxl) == Poxel8(1) + to_valid(pxl), "mixed poxel and valid addition");
	check(sub_valid(Poxel8(1), pxl) == to_valid(Poxel8(1)) - to_valid(pxl), "poxel subtraction to valid");
	check(mul_valid(Poxel8(3), pxl) == to_valid(Poxel8(3)) * to_valid(pxl), "poxel multiplication to valid");
	check(div_valid(Poxel8(1), pxl) == to_valid(Poxel8(1)) / to_valid(pxl), "poxel division to valid");
	check(contains(mul_valid(Poxel8(3), pxl), 1.0L), "valid multiplication retains exact one");
	const V32 broad = V32(1) / V32(0.001, 0.002);
	check(contains(broad, 500.0L) && contains(broad, 1000.0L), "reciprocal widens across poxels");
	check(broad.lb() != broad.ub(), "reciprocal needs two poxel bounds");
	return f;
}

int VerifyTraps(bool report) {
	using namespace sw::universal;
	int f = 0;
	auto check = [&](bool ok, const char* what) { if (!ok) { ++f; if (report) std::cerr << "FAIL: " << what << '\n'; } };
	using V32 = valid<31, 2, std::uint32_t>;
	using V64 = valid<63, 2, std::uint64_t>;

	// 1. Rump's polynomial: the 32-bit enclosure cannot determine the sign.
	const V32 r = rump<V32>();
	check(contains(r, -54767.0L / 66192.0L), "Rump exact result enclosed");
	check(r.sign() == valid_sign::undecidable, "Rump sign undecidable");

	// 2. Muller-Kahan: uncertainty widens rather than converging falsely to 100.
	V32 x0 = V32(11) / V32(2), x1 = V32(61) / V32(11);
	for (int n = 1; n < 15; ++n) {
		V32 next = V32(111) - (V32(1130) - V32(3000) / x0) / x1;
		x0       = x1;
		x1       = next;
	}
	const long double exact14 = (std::pow(6.0L, 15) + std::pow(5.0L, 15)) / (std::pow(6.0L, 14) + std::pow(5.0L, 14));
	check(contains(x0, exact14), "Muller-Kahan exact iterate enclosed");

	// 3. Near-singular matrix: the first determinant is provably positive.
	const V64 phi  = V64(161803398875.0) / V64(1.0e11);
	const V64 phi1 = V64(61803398875.0) / V64(1.0e11);
	check((phi * phi1 - V64(1)).sign() == valid_sign::positive, "golden-ratio matrix determinant positive");

	// 4. BBP tail: the extended posit regime preserves a strictly positive bound.
	const auto tail = bbp_tail<valid<15, 3>>();
	check(tail.sign() == valid_sign::positive, "BBP tail is positive");
	check(tail.upper<long double>() < 1.0e-16L, "BBP tail upper bound");

	// 5. Griewank: the enclosing cosine recovers the small positive sign.
	const V64 x(1.0e-8);
	const V64 g = V64(1) - cos(x) * cos(x) - (x * x + x * x) / V64(4000);
	check(g.sign() == valid_sign::positive, "Griewank sign positive");

	// 6. Quadratic: stable algebra avoids the cancellation of the direct formula.
	using V16 = valid<15, 2>;
	const V16 a(3), b(100), c(2);
	const V16 root   = sqrt(b * b - V16(4) * a * c);
	const V16 direct = (-b + root) / (V16(2) * a);
	const V16 stable = (V16(2) * c) / (-b - root);
	check(contains(direct, -0.0200120144216363534L), "direct quadratic root enclosed");
	check(contains(stable, -0.0200120144216363534L), "stable quadratic root enclosed");
	check(stable.sign() == valid_sign::negative, "stable quadratic root sign");
	check(stable.ub().key() - stable.lb().key() < direct.ub().key() - direct.lb().key(),
	      "stable formula spans fewer poxels");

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
	std::string test_suite  = "valid tutorial";
	std::string test_tag    = "tutorial";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyTraps(true), "valid", "numerical traps");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyPoxelConversions(reportTestCases), "poxel<8,1>", "poxel to valid");
	nrOfFailedTestCases += ReportTestResult(VerifyTraps(reportTestCases), "valid", "numerical traps");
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
