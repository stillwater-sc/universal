// tile_oracle.cpp: the tightest-tile oracle against bpoxel's own exact-operand arithmetic
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The oracle (tile_oracle.hpp) computes in exact dyadics and outward-rounded dyadic intervals,
// and finds the tile of a value by bisection over the lattice.  It shares no code with the tile
// arithmetic, whose contract -- an operation on exact tiles returns the tile that contains the
// exact result -- the bpoxel arithmetic suite verifies exhaustively.  So the two must agree on
// every pair of exact tiles: + - * / and sqrt (#2376).  The oracle's exact_value for a bpoxel
// decodes the bposit fields itself, so the lattice check also crosses the bpoxel's lower().
#include <universal/utility/directives.hpp>
#include <cmath>
#include <string>
#include <universal/number/bpoxel/bpoxel.hpp>
#include <universal/utility/tile_oracle.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using namespace sw::universal;
namespace orc = sw::universal::oracle;

// the oracle's tile for an interval, refining the working precision until it is one tile
template<typename Tile, typename F>
tile_interval<Tile> resolve(F f) {
	tile_interval<Tile> b;
	for (int P = 32; P <= 1024; P *= 2) {
		b = orc::box<Tile>(f(P));
		if (b.isnan() || b.lo_key() == b.hi_key()) break;
	}
	return b;
}

// every lattice point decodes exactly (against double, which holds them) and locates to its key;
// every open tile's midpoint locates to the open key
template<typename Tile>
int VerifyLattice(const std::string& tag, bool reportTestCases) {
	using T = tile_traits<Tile>;
	int nrOfFailedTests = 0;
	for (std::int64_t k = -T::kmax + 1; k < T::kmax; ++k) {
		const tile_interval<Tile> x = tile_interval<Tile>::from_keys(k, k);
		const double lo = x.template lower<double>(), hi = x.template upper<double>();
		bool ok = true;
		if ((k & 1) == 0) {
			ok = orc::compare(orc::lattice_point<Tile>(k), orc::from_double(lo)) == 0 && orc::locate<Tile>(orc::from_double(lo)) == k;
		}
		else {
			ok = orc::locate<Tile>(orc::from_double((lo + hi) / 2)) == k;
		}
		if (!ok) {
			++nrOfFailedTests;
			if (reportTestCases && nrOfFailedTests < 5) std::cerr << tag << " lattice key " << k << " FAIL\n";
		}
	}
	return nrOfFailedTests;
}

// + - * / on every pair of exact tiles, and sqrt on every exact tile
template<typename Tile>
int VerifyArithmetic(const std::string& tag, bool reportTestCases) {
	using T = tile_traits<Tile>;
	using I = tile_interval<Tile>;
	int nrOfFailedTests = 0;
	auto check = [&](const Tile& expected, const I& got, const std::string& what) {
		const std::int64_t k = std::clamp(T::key(expected), -T::kmax, T::kmax);
		if (got.isnan() || got.lo_key() != k || got.hi_key() != k) {
			++nrOfFailedTests;
			if (reportTestCases && nrOfFailedTests < 8) std::cerr << tag << " " << what << ": oracle " << got.str() << ", tile " << expected << '\n';
		}
	};
	for (std::int64_t i = -T::kmax + 1; i < T::kmax; i += 2) {
		const Tile a = T::tile(i);
		const orc::interval A = orc::point(orc::lattice_point<Tile>(i));
		if (i >= 0) check(tile_sqrt(a), resolve<Tile>([&](int P) { return orc::sqrt(A, P); }), "sqrt " + std::to_string(i));
		for (std::int64_t j = -T::kmax + 1; j < T::kmax; j += 2) {
			const Tile b = T::tile(j);
			const orc::interval B = orc::point(orc::lattice_point<Tile>(j));
			const std::string ij = std::to_string(i) + " " + std::to_string(j);
			check(a + b, orc::box<Tile>(orc::add(A, B)), "add " + ij);
			check(a - b, orc::box<Tile>(orc::sub(A, B)), "sub " + ij);
			check(a * b, orc::box<Tile>(orc::mul(A, B)), "mul " + ij);
			if (j != 0) check(a / b, resolve<Tile>([&](int P) { return orc::div(A, B, P); }), "div " + ij);
		}
	}
	return nrOfFailedTests;
}

}  // namespace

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

	std::string test_suite  = "bpoxel tile oracle";
	std::string test_tag    = "tile oracle";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<bpoxel<8, 2, 0, std::uint8_t>>("bpoxel<8,2,0>", reportTestCases), test_tag, "exact-operand arithmetic");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyLattice<bpoxel<9, 2, 2, std::uint16_t>>("bpoxel<9,2,2>", reportTestCases), test_tag, "bpoxel<9,2,2> lattice");
	nrOfFailedTestCases += ReportTestResult(VerifyLattice<bpoxel17>("bpoxel17", reportTestCases), test_tag, "bpoxel17 lattice");
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<bpoxel<8, 2, 0, std::uint8_t>>("bpoxel<8,2,0>", reportTestCases), test_tag, "bpoxel<8,2,0> arithmetic");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<bpoxel<9, 2, 2, std::uint16_t>>("bpoxel<9,2,2>", reportTestCases), test_tag, "bpoxel<9,2,2> arithmetic");
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<bpoxel<10, 3, 1, std::uint16_t>>("bpoxel<10,3,1>", reportTestCases), test_tag, "bpoxel<10,3,1> arithmetic");
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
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
