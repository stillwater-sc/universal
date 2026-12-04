// next.cpp: test suite runner for ULP functions nextafter, nextforward
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/verification/test_suite_mathlib.hpp>

namespace sw { namespace universal {

	// nextafter steps in value order (#2150): toward maxpos the result is the next larger value, toward
	// maxneg the next smaller one, and the two steps undo each other. A raw step on the encoding ran a
	// negative value away from zero (nextafter(-1, 0) was -1.00271 on lns<16,8>) and crossed from zero
	// onto the NaN pattern. Every encoding for nbits <= 16, a sample past that.
	template<typename Lns>
	int VerifyLnsNextafterAt(const Lns& x, bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		const Lns maxpos(SpecificValue::maxpos), maxneg(SpecificValue::maxneg);
		const Lns up = nextafter(x, maxpos), dn = nextafter(x, maxneg);
		auto fail = [&](const char* what) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cerr << "FAIL nextafter " << what << " at " << to_binary(x) << " : up " << to_binary(up) << " down " << to_binary(dn) << '\n';
		};
		if (up.isnan() || dn.isnan()) fail("is NaN");
		if (x == maxpos) { if (!(up == x)) fail("stays at maxpos"); }
		else {
			if (!(x < up)) fail("toward maxpos is larger");
			if (!(nextafter(up, maxneg) == x)) fail("toward maxpos then back is x");
		}
		if (x == maxneg) { if (!(dn == x)) fail("stays at maxneg"); }
		else {
			if (!(dn < x)) fail("toward maxneg is smaller");
			if (!(nextafter(dn, maxpos) == x)) fail("toward maxneg then back is x");
		}
		if (!(nextafter(x, x) == x)) fail("toward itself is x");
		Lns nan;
		nan.setnan();
		if (!nextafter(x, nan).isnan() || !nextafter(nan, x).isnan()) fail("with a NaN is NaN");
		return nrOfFailedTestCases;
	}

	template<typename Lns>
	int VerifyLnsNextafter(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		if constexpr (Lns::nbits <= 16) {
			for (uint64_t i = 0; i < (uint64_t(1) << Lns::nbits); ++i) {
				Lns x;
				x.setbits(i);
				if (x.isnan()) continue;
				nrOfFailedTestCases += VerifyLnsNextafterAt(x, reportTestCases);
			}
		}
		else {
			const double samples[] = { 0.0, 1.0, -1.0, 0.5, -0.5, 3.0, -3.0, 1.0e-6, -1.0e-6, 1.0e6, -1.0e6 };
			for (double v : samples) nrOfFailedTestCases += VerifyLnsNextafterAt(Lns(v), reportTestCases);
			const Lns specials[] = { Lns(SpecificValue::minpos), Lns(SpecificValue::minneg), Lns(SpecificValue::maxpos), Lns(SpecificValue::maxneg) };
			for (const Lns& v : specials) nrOfFailedTestCases += VerifyLnsNextafterAt(v, reportTestCases);
		}
		// through zero: minneg -> 0 -> minpos, and back
		const Lns zero(0), minpos(SpecificValue::minpos), minneg(SpecificValue::minneg), one(1);
		if (!(nextafter(minneg, one) == zero) || !(nextafter(zero, one) == minpos) || !(nextafter(minpos, -one) == zero) || !(nextafter(zero, -one) == minneg)) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cerr << "FAIL nextafter through zero\n";
		}
		// the issue's case: nextafter(-1, 0) has a magnitude below 1
		const Lns m1 = nextafter(-one, zero);
		if (!(m1 > -one) || !(m1 < zero)) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL nextafter(-1, 0)\n"; }
		return nrOfFailedTestCases;
	}

	// nexttoward takes a target of another layout, compared exactly; it could not be instantiated (#2150)
	template<typename Lns, typename Target>
	int VerifyNexttoward(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		const Lns half(0.5), two(2.0), one(1.0);
		const Target tone(1.0);
		Lns up = half, dn = two;
		++up;
		--dn;
		if (!(nexttoward(half, tone) == up)) ++nrOfFailedTestCases;
		if (!(nexttoward(two, tone) == dn)) ++nrOfFailedTestCases;
		if (!(nexttoward(one, tone) == one)) ++nrOfFailedTestCases;   // equal values: x
		Target tnan;
		tnan.setnan();
		if (!nexttoward(one, tnan).isnan()) ++nrOfFailedTestCases;
		if (reportTestCases && nrOfFailedTestCases) std::cerr << "FAIL nexttoward " << type_tag(Lns()) << " toward " << type_tag(Target()) << '\n';
		return nrOfFailedTestCases;
	}

} } // namespace sw::universal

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

	std::string test_suite  = "lns<> nextafter/toward validation";
	std::string test_tag    = "nextafter/toward";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	// generate individual testcases to hand trace/debug

	nrOfFailedTestCases += ReportTestResult(VerifyLnsNextafter< lns< 16, 5, std::uint16_t> >(reportTestCases), "lns< 16, 5>", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyLnsNextafter< lns<  8, 2, std::uint8_t > >(reportTestCases), "lns<  8, 2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyLnsNextafter< lns< 16, 8, std::uint8_t > >(reportTestCases), "lns< 16, 8>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyLnsNextafter< lns< 80,40, std::uint32_t> >(reportTestCases), "lns< 80,40>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyNexttoward< lns< 16, 5, std::uint16_t>, lns<32, 8, std::uint32_t> >(reportTestCases)), "lns< 16, 5> toward lns<32,8>", "nexttoward");
	nrOfFailedTestCases += ReportTestResult((VerifyNexttoward< lns< 32, 8, std::uint32_t>, lns<12, 3, std::uint8_t> >(reportTestCases)), "lns< 32, 8> toward lns<12,3>", "nexttoward");
	nrOfFailedTestCases += ReportTestResult(VerifyLnsNextafter< lns< 16, 5, std::uint16_t> >(reportTestCases), "lns< 16, 5>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyLnsNextafter< lns< 32, 8, std::uint32_t> >(reportTestCases), "lns< 32, 8>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyLnsNextafter< lns< 64,11, std::uint64_t> >(reportTestCases), "lns< 64,11>", test_tag);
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
