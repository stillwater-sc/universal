// api.cpp: application programming interface of the bpoxel
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A bpoxel<nbits, rs, es> is a bposit<nbits - 1, rs, es> plus an uncertainty bit (#2376): an
// even pattern is the exact b-posit value, an odd one the open interval to the next.  The
// bounded regime bounds every tile between minpos and maxpos to a relative width of
// 2^-fbitsmin, the bounded tile a bvalid is built from (#1632).
#include <universal/utility/directives.hpp>
#define BPOXEL_THROW_ARITHMETIC_EXCEPTION 1
#include <universal/number/bpoxel/bpoxel.hpp>
#include <universal/number/bposit/bposit.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

int expect(bool ok, const char* what, bool report) {
	if (ok) return 0;
	if (report) std::cerr << "FAIL: " << what << '\n';
	return 1;
}

// bpoxel<9,2,2> is the bposit<8,2,2> lattice plus a ubit: maxpos 240, minpos 2^-8 (1 + 2^-3)
using X9 = sw::universal::bpoxel<9, 2, 2, std::uint16_t>;

}  // anonymous namespace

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

	std::string test_suite  = "bpoxel API";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	{
		X9 x(0.1);
		std::cout << type_tag(x) << " : " << to_binary(x) << " : " << to_interval(x) << '\n';
	}
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else
#if REGRESSION_LEVEL_1
	std::cout << "+-----------------  a tile is a point or the open interval above it\n";
	{
		int f = 0;
		bpoxel17 one(1), three(3);
		bpoxel17 third = one / three;
		std::cout << "1/3     : " << to_binary(third) << " : " << to_interval(third) << '\n';
		std::cout << "1/3 * 3 : " << to_binary(third * three) << " : " << to_interval(third * three) << '\n';
		f += expect(one.isexact() && !third.isexact(), "1 is exact, 1/3 is an open tile", reportTestCases);
		f += expect(third.lower<double>() < 1.0 / 3.0 && 1.0 / 3.0 < third.upper<double>(), "the open tile contains 1/3", reportTestCases);
		f += expect(!(third * three).isexact(), "the ubit is sticky: (1/3) * 3 stays open", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bpoxel17", "points and open tiles");
	}

	std::cout << "+-----------------  constexpr construction\n";
	{
		int f = 0;
		constexpr bpoxel33 cx_42(42);
		constexpr bpoxel33 cx_neg_42(-42);
		constexpr X9       cx_sat_pos(1000);   // above maxpos: the (maxpos, inf) tile
		constexpr X9       cx_sat_neg(-1000);
		static_assert(cx_42.isexact() && !cx_42.isneg(), "constexpr bpoxel33(42) is an exact positive tile");
		static_assert(cx_neg_42 == -cx_42, "constexpr negation");
		static_assert(cx_sat_pos == X9(SpecificValue::infpos) && cx_sat_neg == X9(SpecificValue::infneg), "constexpr saturation to the end tiles");
		f += expect(cx_42 == bpoxel33(42.0) && cx_neg_42 == bpoxel33(-42.0), "constexpr integer construction matches the double path", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bpoxel", "constexpr construction");
	}

	std::cout << "+-----------------  type tag, is_bpoxel trait, to_binary, to_interval\n";
	{
		int f = 0;
		X9 x9{1};
		std::cout << type_tag(x9) << " : " << to_binary(x9) << " : " << to_interval(x9) << '\n';
		x9 = 0.1;
		std::cout << type_tag(x9) << " : " << to_binary(x9) << " : " << to_interval(x9) << '\n';
		f += expect(type_tag(bpoxel17{}) == "bpoxel< 17, 6, 5, uint32_t>", "type_tag", reportTestCases);
		f += expect(is_bpoxel<bpoxel17> && !is_bpoxel<double> && !is_bpoxel<bposit16>, "is_bpoxel trait", reportTestCases);
		f += expect(to_binary(X9(1.0)) == "0b0.10.00.000|0", "to_binary of 1.0", reportTestCases);
		f += expect(to_interval(X9(0.1)) == "(0.09375, 0.1015625)", "to_interval of 0.1", reportTestCases);
		f += expect(to_interval(X9(SpecificValue::infpos)) == "(240, inf)" && to_interval(X9(SpecificValue::infneg)) == "(-inf, -240)", "to_interval of the end tiles", reportTestCases);

		// a 60-fraction-bit lattice: decimal where long double holds it (x86 80-bit), exact
		// hexfloat where it does not; either way the two ends of the tile above 1.0 differ
		using W = bpoxel<64, 2, 0, std::uint64_t>;
		W w(1);
		++w;
		const std::string wide = to_interval(w);
		std::cout << type_tag(w) << " : " << wide << '\n';
		const bool hex = (wide == "(0x1.000000000000000p+0, 0x1.000000000000001p+0)");
		const bool dec = (wide == "(1, 1.0000000000000000009)");
		f += expect(hex || dec, "to_interval of a 60-fraction-bit tile keeps both lattice points apart", reportTestCases);
		if (!(hex || dec) && reportTestCases) std::cerr << "  got " << wide << '\n';
		nrOfFailedTestCases += ReportTestResult(f, "bpoxel", "type tag and text");
	}

	std::cout << "+-----------------  bpoxel<9,2,2> construction and special tiles\n";
	{
		int f = 0;
		const X9 a(3), b(3.0f), c(3.0), d(3.0l);
		f += expect(a == b && b == c && c == d && a.isexact(), "construction from int, float, double, long double", reportTestCases);
		f += expect(X9(SpecificValue::maxpos).upper<double>() == 240.0 && X9(SpecificValue::minpos).lower<double>() == 0.00439453125, "maxpos and minpos of the bposit<8,2,2> lattice", reportTestCases);
		f += expect(X9(SpecificValue::infpos).upper<double>() == INFINITY && X9(SpecificValue::infneg).lower<double>() == -INFINITY, "the end tiles", reportTestCases);
		f += expect(X9(SpecificValue::nar).isnar() && X9(SpecificValue::zero).iszero(), "nar and zero", reportTestCases);
		// minpos = 2^minscale (1 + 2^-fbitsmin): 2^minscale itself is not a lattice point
		const X9 bottom(std::ldexp(1.0, X9::minscale));
		f += expect(!bottom.isexact() && bottom.lower<double>() == 0.0 && bottom.upper<double>() == 0.00439453125, "2^minscale is in the (0, minpos) tile", reportTestCases);
		X9 one(1);
		++one;
		f += expect(!one.isexact() && one.lower<double>() == 1.0 && one.upper<double>() == 1.125, "++ steps from 1.0 to the open tile above it", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bpoxel<9,2,2>", "construction and special tiles");
	}

	std::cout << "+-----------------  bposit interoperation\n";
	{
		int f = 0;
		const bposit16 p(0.1);                           // rounds to nearest
		const bpoxel17 x(p);                             // the exact tile at the b-posit's value
		const bpoxel17 y(0.1);                           // the open tile that contains 0.1
		std::cout << "bposit16(0.1) : " << double(p) << " -> " << to_interval(x) << ";  bpoxel17(0.1) : " << to_interval(y) << '\n';
		f += expect(x.isexact() && x.lower<double>() == double(p), "a bposit is the exact tile at its value", reportTestCases);
		f += expect(bposit16(x) == p, "and converts back", reportTestCases);
		bpoxel17 up(y);
		++up;                                            // the exact tile that ends y's open tile
		f += expect(!y.isexact() && (bposit16(y) == p || up == x), "the bposit's rounding of 0.1 is an end of 0.1's open tile", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bpoxel17", "bposit interoperation");
	}

	{
		int f = 0;
		using L = std::numeric_limits<bpoxel17>;
		f += expect(L::epsilon().isexact() && double(L::epsilon()) == std::ldexp(1.0, -8), "epsilon is the exact lattice gap above 1.0, 2^-fbits", reportTestCases);
		f += expect(!L::has_infinity && L::quiet_NaN().isnar() && L::round_style == std::round_toward_neg_infinity, "no infinity; values are stored as their tile's lower end", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bpoxel17", "numeric_limits");
	}

	std::cout << "+-----------------  arithmetic exceptions\n";
	{
		int f = 0;
		bool threw = false;
		try { bpoxel17 x = bpoxel17(1) / bpoxel17(0); (void)x; } catch (const bpoxel_divide_by_zero&) { threw = true; }
		f += expect(threw, "division by zero throws", reportTestCases);
		threw = false;
		try { bpoxel17 x = bpoxel17(1) / bpoxel17(SpecificValue::minpos).operator--(); (void)x; } catch (const bpoxel_divide_by_zero&) { threw = true; }
		f += expect(threw, "division by the (0, minpos) tile throws like division by zero", reportTestCases);
		threw = false;
		try { bpoxel17 x = bpoxel17(SpecificValue::nar) + bpoxel17(1); (void)x; } catch (const bpoxel_operand_is_nar&) { threw = true; }
		f += expect(threw, "a NaR operand throws", reportTestCases);
		nrOfFailedTestCases += ReportTestResult(f, "bpoxel17", "arithmetic exceptions");
	}
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception: " << err.what() << std::endl;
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
