// pow.cpp: test suite runner for power function
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/verification/lns_test_suite_mathlib.hpp>

// generate specific test case that you can trace with the trace conditions in lns.hpp
// for most bugs they are traceable with _trace_conversion and _trace_add
template<size_t nbits, size_t rbits, typename bt, typename Ty>
void GenerateTestCase(Ty a, Ty b) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> pa{}, pb{}, pref{}, ppow{};
	pa = a;
	pb = b;
	ref = std::pow(a,b);
	pref = ref;
	ppow = sw::universal::pow(pa,pb);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << " -> pow(" << a << "," << b << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << " -> pow( " << pa << "," << pb << ") = " << ppow.get() << " (reference: " << pref.get() << ")   " ;
	std::cout << (pref == ppow ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

// pow(x, n) is exact in the exponent, k n, then the range rule (#2150); pow(x, y) evaluates in efloat
// past double's range, and pow(x, double) takes y exactly, not rounded to an lns (lns(3) is not 3)
template<typename Lns>
int VerifyIntegerPower(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	auto check = [&](bool ok, const char* what) { if (!ok) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL " << type_tag(Lns()) << ' ' << what << '\n'; } };
	const Lns two(2), one(1), zero(0);
	check(pow(two, 3) == Lns(8) && pow(two, -3) == Lns(0.125) && pow(-two, 3) == Lns(-8) && pow(-two, 2) == Lns(4), "small integer powers");
	check(pow(two, 3000) == ldexp(one, 3000) && pow(two, -3000) == ldexp(one, -3000), "2^+-3000, past double's range");
	check(pow(Lns(3.0), 0) == one && pow(zero, 0) == one && pow(zero, 3).iszero() && pow(zero, -1) == Lns(SpecificValue::maxpos), "zero and one cases");
	check(pow(Lns(SpecificValue::maxpos), 2) == Lns(SpecificValue::maxpos) && pow(Lns(SpecificValue::minpos), 2).iszero(), "saturation");
	Lns x(1.7);
	check(pow(x, 5) == x * x * x * x * x, "pow(x, 5) == x x x x x, both exact exponent sums");
	check(pow(two, 3.0) == Lns(8) && pow(Lns(9.0), 0.5) == sqrt(Lns(9.0)), "pow(x, double) takes y exactly");
	Lns nan;
	nan.setnan();
	check(pow(nan, 2).isnan() && pow(nan, 0.5).isnan(), "NaN");
	check(pow(nan, 0) == one && pow(nan, 0.0) == one && pow(nan, zero) == one, "pow(NaN, 0) is 1, as in libm");
	check(pow(one, nan) == one && pow(one, std::nan("")) == one, "pow(1, NaN) is 1, as in libm");
	if constexpr (!lns_math::fits_double<Lns>() && Lns::rbits <= 40) {
		// exact ties in efloat: pow(2, +-2^-(rbits + 1)) has z = +-1/2, rounded to even, 0, instead of by
		// the evaluation's noise
		const Lns t1 = ldexp(one, -static_cast<int>(Lns::rbits) - 1);
		check(pow(two, t1) == one && pow(two, -t1) == one, "exact ties round to even");
	}
	return nrOfFailedTestCases;
}

#define MANUAL_TESTING 0
#define STRESS_TESTING 0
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

	std::string test_suite  = "lns<> mathlib power function validation";
	std::string test_tag    = "pow";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	// generate individual testcases to hand trace/debug
	GenerateTestCase<16, 1, std::uint16_t, float>(4.0f, 2.0f);

#if GENERATE_POW_TABLES
	GeneratePowTable<3, 0>();
	GeneratePowTable<4, 0>();
	GeneratePowTable<4, 1>();
	GeneratePowTable<5, 0>();
	GeneratePowTable<5, 1>();
	GeneratePowTable<5, 2>();
	GeneratePowTable<6, 0>();
	GeneratePowTable<6, 1>();
	GeneratePowTable<6, 2>();
	GeneratePowTable<6, 3>();
	GeneratePowTable<7, 0>();
#endif

	nrOfFailedTestCases += ReportTestResult(VerifyPowerFunction<4, 1>("Manual Testing", reportTestCases), "lns<4,1>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyPowerFunction<5, 2>("Manual Testing", reportTestCases), "lns<5,2>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyPowerFunction<8, 4>("Manual Testing", reportTestCases), "lns<8,4>", test_tag);

	//nrOfFailedTestCases += ReportTestResult(VerifyPowerFunction<16, 1>("Manual Testing", reportTestCases), "lns<16,1>", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyPowerFunction< lns<8, 2> >(reportTestCases), "lns<8,2>", "pow");
	// exhaustive: |y| reaches 2^64, where double(y) is an even integer for an irrational y, so a
	// negative x must still give NaN (#2310)
	nrOfFailedTestCases += ReportTestResult(VerifyPowerFunction< lns<9, 1> >(reportTestCases, 1u << 18), "lns<9,1>", "pow");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower< lns<16, 8, std::uint16_t> >(reportTestCases), "lns<16,8>", "pow(x, int)");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower< lns<32, 8, std::uint32_t> >(reportTestCases), "lns<32,8>", "pow(x, int)");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerPower< lns<80, 40, std::uint32_t> >(reportTestCases), "lns<80,40>", "pow(x, int)");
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
