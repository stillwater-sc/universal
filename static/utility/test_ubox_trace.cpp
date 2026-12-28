// test_ubox_trace.cpp: regression tests for the ubox trace recorder
//
// ubox_trace (include/sw/universal/utility/ubox_trace.hpp) records one box per step for each
// named series of an enclosure computation. The contracts pinned here:
//   - the reference series() returns stays valid when later series are added: the series
//     lived in a vector, and push_back reallocated it under earlier references (#2203)
//   - make_ubox counts the tiles of an interval without overflow: for
//     tile_interval<areal<64,11>>::entire() the count hi - lo + 1 overflowed (it came out -5,
//     UBSan) and now saturates at the largest long long (#2203)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

#include <universal/number/areal/areal.hpp>
#include <universal/number/valid/valid.hpp>
#include <universal/utility/tile_interval.hpp>
#include <universal/utility/ubox_trace.hpp>
#include <universal/verification/test_suite.hpp>

// set to 1 to run the exploratory walk-through instead of the regression suite
#define MANUAL_TESTING 0

namespace {

	using namespace sw::universal;

	int expect_true(bool actual, const std::string& what, bool reportTestCases) {
		if (actual) return 0;
		if (reportTestCases) std::cout << "    FAIL " << what << '\n';
		return 1;
	}

	int VerifySeriesReferencesAreStable(bool reportTestCases) {
		int fails = 0;
		ubox_trace t("stability");
		t.step("x", 1.0L);
		ubox_series& first = t.series("first");
		const ubox_series* where = &first;
		for (int i = 0; i < 64; ++i) t.series("s" + std::to_string(i));
		fails += expect_true(&t.series("first") == where, "series(\"first\") still refers to the same series", reportTestCases);
		ubox_box b;
		b.lo = 1.0L; b.hi = 1.0L; b.exact = true;
		first.record(b);   // through the reference taken before the 64 insertions
		fails += expect_true(t.series("first").boxes.size() == 1u, "a box recorded through the early reference lands in the series", reportTestCases);
		return fails;
	}

	int VerifyTileCount(bool reportTestCases) {
		int fails = 0;
		{
			using I = tile_interval<areal<64, 11>>;
			const ubox_box b = make_ubox(I::entire());
			fails += expect_true(b.tiles == std::numeric_limits<long long>::max(),
				"entire() of areal<64,11> saturates the tile count, got " + std::to_string(b.tiles), reportTestCases);
		}
		{
			using I = tile_interval<areal<16, 5>>;
			const I x = I::from_keys(10, 12);
			fails += expect_true(make_ubox(x).tiles == 3, "keys 10..12 are 3 tiles, got " + std::to_string(make_ubox(x).tiles), reportTestCases);
			const I e = I::entire();
			const long long want = static_cast<long long>(e.hi_key()) - static_cast<long long>(e.lo_key()) + 1;
			fails += expect_true(make_ubox(e).tiles == want, "entire() of areal<16,5> counts every tile", reportTestCases);
		}
		{
			// valid counts its own tiles (#2001): a run through +-inf, the empty set, and the wide
			// count of valid<63,2>, which is an integer<> rather than a native integer
			using V = valid<7, 1>;
			const V w = V::from_keys(V::kmax - 1, -V::kmax + 1);   // 2 tiles, inf, 2 tiles
			fails += expect_true(make_ubox(w).tiles == 5, "a run through inf counts its tiles, got " + std::to_string(make_ubox(w).tiles), reportTestCases);
			using W = valid<63, 2>;
			fails += expect_true(make_ubox(W::empty()).tiles == 0, "the empty valid<63,2> has 0 tiles, got " + std::to_string(make_ubox(W::empty()).tiles), reportTestCases);
			fails += expect_true(make_ubox(W::full()).tiles == std::numeric_limits<long long>::max(), "the whole circle of valid<63,2> saturates the tile count", reportTestCases);
			fails += expect_true(make_ubox(W(1.0)).tiles == 1, "a point of valid<63,2> is 1 tile", reportTestCases);
		}
		return fails;
	}

}  // anonymous namespace

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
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

	std::string test_suite  = "ubox_trace recorder";
	std::string test_tag    = "ubox_trace";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += VerifyTileCount(true);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;  // ignore failures
#else  // !MANUAL_TESTING

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySeriesReferencesAreStable(reportTestCases), test_tag, "series references stay valid");
	nrOfFailedTestCases += ReportTestResult(VerifyTileCount(reportTestCases), test_tag, "tile count without overflow");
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
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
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
