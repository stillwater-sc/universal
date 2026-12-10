// integral.cpp: dfloat trunc, floor, ceil, round, min, max, nextafter and fpclassify in decimal (#2166)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// These went through double: trunc(decimal128 1234567890123456789.5) lost the digits past the
// 16th, min and max could not tell apart values agreeing in 16 digits, nextafter stepped a
// double, and fpclassify of decimal128 1e400 said infinite.  They now work on the decimal
// significand and exponent.  The expected values are written out by hand.
#include <universal/utility/directives.hpp>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <string>

#include <universal/number/dfloat/dfloat.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using namespace sw::universal;

template<typename Dfloat>
int VerifyIntegral(bool reportTestCases) {
	int fails = 0;
	auto check = [&](const Dfloat& r, const char* expected, const char* what) {
		const Dfloat e(expected);
		if (r.isnan() || !(r == e) || r.sign() != e.sign()) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(r) << ' ' << what << " = " << r << ", expected " << expected << '\n';
		}
	};
	check(trunc(Dfloat("2.5")), "2", "trunc(2.5)");
	check(trunc(Dfloat("-2.5")), "-2", "trunc(-2.5)");
	check(trunc(Dfloat("-0.5")), "-0", "trunc(-0.5)");
	check(floor(Dfloat("-0.5")), "-1", "floor(-0.5)");
	check(floor(Dfloat("2.999")), "2", "floor(2.999)");
	check(ceil(Dfloat("-0.5")), "-0", "ceil(-0.5)");
	check(ceil(Dfloat("2.001")), "3", "ceil(2.001)");
	check(ceil(Dfloat("1e-30")), "1", "ceil(1e-30)");
	check(floor(Dfloat("-1e-30")), "-1", "floor(-1e-30)");
	check(round(Dfloat("2.5")), "3", "round(2.5)");
	check(round(Dfloat("-2.5")), "-3", "round(-2.5)");
	check(round(Dfloat("2.49")), "2", "round(2.49)");
	check(round(Dfloat("0.05")), "0", "round(0.05)");
	check(trunc(Dfloat("123e5")), "123e5", "trunc(123e5)");
	check(floor(Dfloat("9.9")), "9", "floor(9.9)");
	check(ceil(Dfloat("9.9")), "10", "ceil(9.9)");
	{
		const Dfloat r = trunc(Dfloat(SpecificValue::snan));
		if (!r.isnan(NAN_TYPE_QUIET)) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << type_tag(r) << " trunc(sNaN) is not a quiet NaN\n"; }
		if (!floor(Dfloat(SpecificValue::snan)).isnan(NAN_TYPE_QUIET) || !ceil(Dfloat(SpecificValue::snan)).isnan(NAN_TYPE_QUIET) || !round(Dfloat(SpecificValue::snan)).isnan(NAN_TYPE_QUIET)) {
			++fails; if (reportTestCases) std::cerr << "FAIL: " << type_tag(r) << " floor/ceil/round(sNaN) is not a quiet NaN\n";
		}
	}
	return fails;
}

// decimal128: digits past the 16th
int VerifyIntegralWide(bool reportTestCases) {
	int fails = 0;
	auto check = [&](const decimal128& r, const char* expected, const char* what) {
		if (r.isnan() || !(r == decimal128(expected))) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: decimal128 " << what << " = " << r << ", expected " << expected << '\n';
		}
	};
	check(trunc(decimal128("1234567890123456789.5")), "1234567890123456789", "trunc(1234567890123456789.5)");
	check(floor(decimal128("-1234567890123456789.5")), "-1234567890123456790", "floor(-1234567890123456789.5)");
	check(ceil(decimal128("1234567890123456789.25")), "1234567890123456790", "ceil(1234567890123456789.25)");
	check(round(decimal128("123456789012345678901234567890123.5")), "123456789012345678901234567890124", "round(...3.5)");
	check(floor(decimal128("1.5e5000")), "1.5e5000", "floor(1.5e5000)");

	const decimal128 a("1.000000000000000000000000000000001"), b("1.000000000000000000000000000000002");
	const decimal128 nan(SpecificValue::qnan);
	check(min(a, b), "1.000000000000000000000000000000001", "min(a, b)");
	check(max(a, b), "1.000000000000000000000000000000002", "max(a, b)");
	check(min(b, a), "1.000000000000000000000000000000001", "min(b, a)");
	check(min(nan, a), "1.000000000000000000000000000000001", "min(NaN, a)");
	check(max(b, nan), "1.000000000000000000000000000000002", "max(b, NaN)");

	check(nextafter(decimal128(1), decimal128(2)), "1.000000000000000000000000000000001", "nextafter(1, 2)");
	check(nextafter(decimal128(1), decimal128(0)), "0.9999999999999999999999999999999999", "nextafter(1, 0)");
	check(nextafter(decimal128("1e400"), decimal128(SpecificValue::infpos)), "1.000000000000000000000000000000001e400", "nextafter(1e400, inf)");
	check(nextafter(decimal128(0), decimal128(1)), "1e-6176", "nextafter(0, 1)");
	check(nextafter(a, a), "1.000000000000000000000000000000001", "nextafter(a, a)");
	check(nextafter(decimal128(SpecificValue::infpos), decimal128(0)), "9.999999999999999999999999999999999e6144", "nextafter(inf, 0)");
	check(nextafter(decimal128(SpecificValue::infneg), decimal128(0)), "-9.999999999999999999999999999999999e6144", "nextafter(-inf, 0)");
	check(nextafter(decimal128(SpecificValue::infpos), decimal128(SpecificValue::infneg)), "9.999999999999999999999999999999999e6144", "nextafter(inf, -inf)");
	if (!nextafter(a, nan).isnan()) { ++fails; if (reportTestCases) std::cerr << "FAIL: decimal128 nextafter(a, NaN) is not NaN\n"; }
	// stepping past maxpos overflows: inf with ERANGE (C99 7.12.11.3, #2204); a finite step sets none
	{
		const decimal128 maxpos(SpecificValue::maxpos), inf(SpecificValue::infpos);
		errno = 0;
		const decimal128 r = nextafter(maxpos, inf);
		if (!r.isinf() || errno != ERANGE) { ++fails; if (reportTestCases) std::cerr << "FAIL: decimal128 nextafter(maxpos, inf) is not inf with ERANGE\n"; }
		errno = 0;
		const decimal128 n = nextafter(-maxpos, -inf);
		if (!n.isinf() || !n.isneg() || errno != ERANGE) { ++fails; if (reportTestCases) std::cerr << "FAIL: decimal128 nextafter(maxneg, -inf) is not -inf with ERANGE\n"; }
		errno = 0;
		(void)nextafter(a, b);
		if (errno != 0) { ++fails; if (reportTestCases) std::cerr << "FAIL: decimal128 nextafter(a, b) set errno\n"; }
	}
	return fails;
}

// stepping toward zero through the subnormals: below the smallest normal the coefficient keeps
// its digits at emin instead of borrowing a decade (2e-101 stepped to 0), and the last step
// keeps the sign (-1e-101 stepped to +0)
int VerifySubnormalSteps(bool reportTestCases) {
	int fails = 0;
	auto check = [&](const decimal32& r, const char* expected, const char* what) {
		const decimal32 e(expected);
		if (r.isnan() || !(r == e) || r.sign() != e.sign()) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: decimal32 " << what << " = " << r << ", expected " << expected << '\n';
		}
	};
	const decimal32 zero(0);
	check(nextafter(decimal32("2e-101"), zero), "1e-101", "nextafter(2e-101, 0)");
	check(nextafter(decimal32("-2e-101"), zero), "-1e-101", "nextafter(-2e-101, 0)");
	check(nextafter(decimal32("1e-95"), zero), "9.99999e-96", "nextafter(1e-95, 0)");
	check(nextafter(decimal32("-1e-95"), zero), "-9.99999e-96", "nextafter(-1e-95, 0)");
	check(nextafter(decimal32("1e-94"), zero), "9.999999e-95", "nextafter(1e-94, 0)");
	check(nextafter(decimal32("-1e-94"), zero), "-9.999999e-95", "nextafter(-1e-94, 0)");
	check(nextafter(decimal32("1e-101"), zero), "0", "nextafter(1e-101, 0)");
	check(nextafter(decimal32("-1e-101"), zero), "-0", "nextafter(-1e-101, 0)");
	return fails;
}

int VerifyClassify(bool reportTestCases) {
	int fails = 0;
	auto check = [&](int got, int expected, const char* what) {
		if (got != expected) { ++fails; if (reportTestCases) std::cerr << "FAIL: decimal128 fpclassify(" << what << ") = " << got << ", expected " << expected << '\n'; }
	};
	check(fpclassify(decimal128("1e400")), FP_NORMAL, "1e400");
	check(fpclassify(decimal128("1e-400")), FP_NORMAL, "1e-400");
	check(fpclassify(decimal128("1e-6143")), FP_NORMAL, "1e-6143, the smallest normal");
	check(fpclassify(decimal128("9e-6144")), FP_SUBNORMAL, "9e-6144");
	check(fpclassify(decimal128(SpecificValue::minpos)), FP_SUBNORMAL, "minpos");
	check(fpclassify(decimal128(0)), FP_ZERO, "0");
	check(fpclassify(decimal128(SpecificValue::infneg)), FP_INFINITE, "-inf");
	check(fpclassify(decimal128(SpecificValue::qnan)), FP_NAN, "NaN");
	check(fpclassify(decimal32("1e-95")), FP_NORMAL, "decimal32 1e-95, the smallest normal");
	check(fpclassify(decimal32("1e-96")), FP_SUBNORMAL, "decimal32 1e-96");
	return fails;
}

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

	std::string test_suite  = "dfloat trunc/floor/ceil/round, min/max, nextafter, fpclassify in decimal (#2166)";
	std::string test_tag    = "integral";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyIntegralWide(reportTestCases), "decimal128", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyIntegral<decimal32>(reportTestCases), "decimal32", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyIntegral<decimal64>(reportTestCases), "decimal64", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyIntegral<decimal128>(reportTestCases), "decimal128", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyIntegral<decimal64_dpd>(reportTestCases), "decimal64 DPD", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyIntegralWide(reportTestCases), "decimal128 wide", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySubnormalSteps(reportTestCases), "subnormal steps", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyClassify(reportTestCases), "fpclassify", test_tag);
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
