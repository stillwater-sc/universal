// limits.cpp: numeric_limits, ulp, stepping, special values, integer casts and constructors of dbns (#2151)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <limits>
#include <string>
#include <universal/number/dbns/dbns.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	template<typename Dbns>
	int VerifyDbnsApi(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL " << type_tag(Dbns()) << ' ' << what << '\n'; }
		};
		using limits = std::numeric_limits<Dbns>;
		const Dbns zero(0), one(1), maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos), maxneg(SpecificValue::maxneg);
		Dbns nan;
		nan.setnan();

		// numeric_limits: exponents from the range, epsilon the gap above 1, round to nearest, quiet NaN
		check(limits::min_exponent == static_cast<int>(2 - static_cast<int64_t>(Dbns::MAX_A)), "min_exponent: minpos = 2^(min_exponent - 1)");
		const double Lmax = maxpos.log2abs();   // in the log domain: maxpos can be past double's range
		check(static_cast<double>(limits::max_exponent - 1) <= Lmax && Lmax < static_cast<double>(limits::max_exponent), "max_exponent: maxpos in [2^(max_exponent - 1), 2^max_exponent)");
		const Dbns eps = limits::epsilon();
		check(eps > zero && eps < one, "epsilon in (0, 1)");
		check(limits::round_style == std::round_to_nearest && limits::has_quiet_NaN && limits::quiet_NaN().isnan(), "round_style, has_quiet_NaN");

		// ulp: never negative, positive at maxpos
		check(ulp(maxpos) > zero && !ulp(minpos).isnan() && ulp(minpos) >= zero && ulp(nan).isnan(), "ulp");

		// NaN: comparisons with a NaN double, abs, and no -0
		const double dnan = std::numeric_limits<double>::quiet_NaN();
		check(!(one <= dnan) && !(one >= dnan) && !(one < dnan) && !(one > dnan) && !(one == dnan), "comparisons with a NaN double are false");
		check(abs(nan).isnan() && abs(maxneg) == maxpos, "abs");
		Dbns z(0);
		z.setsign(true);
		check(z.iszero() && !z.isnan(), "setsign(true) on zero leaves zero, not NaN");

		// mixed arithmetic with double, and the unsigned and char constructors
		check(one + 1.0 == Dbns(2) && Dbns(5u) == Dbns(5) && Dbns(static_cast<unsigned char>(3)) == Dbns(3) && Dbns('\x02') == Dbns(2), "dbns + double, unsigned and char constructors");

		// integer casts: the #2104 rule
		check(int(nan) == std::numeric_limits<int>::min() && (unsigned)(nan) == std::numeric_limits<unsigned>::max(), "NaN casts to the integer NaR");
		check(int(Dbns(3)) == 3 && int(Dbns(-3)) == -3 && int(Dbns(0.5)) == 0, "truncation toward zero");
		if constexpr (Dbns::max_exponent > 32) {
			check(int(maxpos) == std::numeric_limits<int>::max() && int(maxneg) == -std::numeric_limits<int>::max(), "saturation to +-max()");
		}

		// the string constructor parses its text
		check(Dbns(std::string("3")) == Dbns(3) && Dbns(std::string("3 ")) == Dbns(3) && Dbns(std::string("abc")).isnan() && Dbns(std::string("3junk")).isnan() && Dbns(std::string("   ")).isnan() && Dbns(std::string("3\0junk", 6)).isnan(), "string constructor rejects trailing text, blanks and text after a NUL");
		return nrOfFailedTestCases;
	}

	// ++ and -- step the encoding with a carry across every limb and wrap within nbits
	template<typename Dbns>
	int VerifyStepping(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		const uint64_t mask = (Dbns::nbits >= 64) ? ~uint64_t(0) : ((uint64_t(1) << Dbns::nbits) - 1u);
		for (uint64_t v : { uint64_t(0), uint64_t(0xFF), uint64_t(0xFFFF), uint64_t(0x00FFFF), uint64_t(0x7F), mask, mask - 1u, uint64_t(0x100) }) {
			v &= mask;
			Dbns x, up, dn;
			x.setbits(v);
			up = x; ++up;
			dn = x; --dn;
			Dbns eu, ed;
			eu.setbits((v + 1u) & mask);
			ed.setbits((v - 1u) & mask);
			for (unsigned i = 0; i < Dbns::nbits; ++i) {
				if (up.at(i) != eu.at(i) || dn.at(i) != ed.at(i)) {
					++nrOfFailedTestCases;
					if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << " step at " << v << '\n';
					break;
				}
			}
		}
		return nrOfFailedTestCases;
	}

} }  // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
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

	std::string test_suite  = "dbns limits, ulp, stepping, special values";
	std::string test_tag    = "api";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyDbnsApi< dbns<8, 3> >(reportTestCases), "dbns<8,3>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyDbnsApi< dbns<8, 3> >(reportTestCases), "dbns<8,3>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyDbnsApi< dbns<16, 5, std::uint16_t> >(reportTestCases), "dbns<16,5>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyDbnsApi< dbns<24, 8, std::uint8_t> >(reportTestCases), "dbns<24,8>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyStepping< dbns<24, 8, std::uint8_t> >(reportTestCases), "dbns<24,8,uint8_t>", "++/--");
	nrOfFailedTestCases += ReportTestResult(VerifyStepping< dbns<7, 3, std::uint8_t> >(reportTestCases), "dbns<7,3>", "++/--");
	nrOfFailedTestCases += ReportTestResult(VerifyStepping< dbns<40, 12, std::uint16_t> >(reportTestCases), "dbns<40,12,uint16_t>", "++/--");
	{
		// epsilon() in a constant expression for a layout with a million second exponents: the search is
		// O(log MAX_B), where a scan of every b passed GCC's constexpr loop limit
		constexpr dbns<53, 20, std::uint32_t> wideEps = std::numeric_limits< dbns<53, 20, std::uint32_t> >::epsilon();
		if (!(double(wideEps) > 0.0 && double(wideEps) < 1.0e-3)) nrOfFailedTestCases += ReportTestResult(1, "dbns<53,20>", "constexpr epsilon");
	}
	{
		// conversion to double rounds to nearest whatever efloat's rounding mode, and leaves efloat's flags
		// alone: 3^41 is inexact in double and took the mode's direction
		using D = dbns<16, 9, std::uint16_t>;
		D x;
		x.setExponentPair(0, 41, false);
		const uint32_t flags = get_efloat_exceptions();   // before any conversion
		const double nearest = double(x);
		const RoundingMode saved = efloat_rounding_mode;
		efloat_rounding_mode = RoundingMode::RoundTowardPositive;
		const double up = double(x);
		efloat_rounding_mode = RoundingMode::RoundTowardNegative;
		const double down = double(x);
		efloat_rounding_mode = saved;
		if (up != nearest || down != nearest || get_efloat_exceptions() != flags) nrOfFailedTestCases += ReportTestResult(1, "dbns<16,9>", "conversion independent of efloat's rounding mode");
	}
	{
		// epsilon of dbns<8,3> is 9/8 - 1: 3^2 / 2^3 is the nearest value above 1
		const double e = double(std::numeric_limits< dbns<8, 3> >::epsilon());
		if (!(e > 0.12 && e < 0.13)) nrOfFailedTestCases += ReportTestResult(1, "dbns<8,3>", "epsilon is 1/8");
	}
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
