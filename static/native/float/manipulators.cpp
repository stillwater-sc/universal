// manipulators.cpp : test suite runner for native floating-point manipulators
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/native/ieee754.hpp>
#include <math/constants/float_constants.hpp>
#include <math/constants/double_constants.hpp>
#include <math/constants/longdouble_constants.hpp>
#include <universal/verification/test_suite.hpp>
#include <random>
#include <sstream>
#include <iomanip>

namespace sw { namespace universal {

	// the sign, exponent and fraction fields of the encoding, read from the bits with BitCast
	template<typename Real, typename UInt, int ebits, int fbits>
	void EncodingFields(Real v, std::string& sign, std::string& exponent, std::string& fraction, std::string& hex) {
		UInt bits = BitCast<UInt>(v);
		sign = ((bits >> (ebits + fbits)) & 1u) ? "1" : "0";
		exponent.clear();
		for (int i = ebits + fbits - 1; i >= fbits; --i) exponent += ((bits >> i) & 1u) ? '1' : '0';
		fraction.clear();
		for (int i = fbits - 1; i >= 0; --i) fraction += ((bits >> i) & 1u) ? '1' : '0';
		std::ostringstream ss;
		ss << "0x" << std::uppercase << std::hex << std::setw(sizeof(UInt) * 2) << std::setfill('0') << bits;
		hex = ss.str();
	}

	// to_binary, pretty_print and to_hex of a float or double render its encoding
	template<typename Real, typename UInt, int ebits, int fbits>
	int VerifyRenderings(bool reportTestCases, int nrOfRandoms) {
		std::mt19937_64 rng(1582);
		int nrOfFailedTestCases = 0;
		auto check = [&](const std::string& got, const std::string& expected, const char* what) {
			if (got == expected) return;
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: " << what << " = " << got << " expected " << expected << '\n';
		};
		for (int i = 0; i < nrOfRandoms; ++i) {
			Real v = BitCast<Real>(static_cast<UInt>(rng()));
			if (v != v) continue;   // NaN payloads are not guaranteed to survive a copy
			std::string sign, exponent, fraction, hex;
			EncodingFields<Real, UInt, ebits, fbits>(v, sign, exponent, fraction, hex);
			check(to_binary(v), "0b" + sign + "." + exponent + "." + fraction, "to_binary");
			check(pretty_print(v), sign + ":" + exponent + ":" + fraction, "pretty_print");
			check(to_hex(v), hex, "to_hex");
		}
		return nrOfFailedTestCases;
	}

	// the renderings of pi and -0.375, written out
	int VerifyKnownRenderings(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		auto check = [&](const std::string& got, const std::string& expected) {
			if (got == expected) return;
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: " << got << " expected " << expected << '\n';
		};
		check(to_binary(f_pi), "0b0.10000000.10010010000111111011011");
		check(to_binary(f_pi, true), "0b0.1000'0000.100'1001'0000'1111'1101'1011");
		check(to_hex(f_pi), "0x40490FDB");
		check(to_triple(f_pi), "(+,1,10010010000111111011011)");
		check(to_base2_scientific(-0.375f), "-1.10000000000000000000000e-2");
		check(to_binary(d_pi), "0b0.10000000000.1001001000011111101101010100010001000010110100011000");
		check(to_hex(d_pi), "0x400921FB54442D18");
		check(to_triple(-0.375), "(-,-2,1000000000000000000000000000000000000000000000000000)");
		check(pretty_print(-0.375), "1:01111111101:1000000000000000000000000000000000000000000000000000");
		return nrOfFailedTestCases;
	}

}}  // namespace sw::universal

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

	std::string test_suite  = "floating-point manipulators";
	std::string test_tag    = "manipulators";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	float f{f_pi};
	ReportFormats(f);

	double d{d_pi};
	ReportFormats(d);

#if LONG_DOUBLE_SUPPORT
	long double ld{ld_pi};
	ReportFormats(ld);
#endif
#endif

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyKnownRenderings(reportTestCases), test_tag, "pi and -0.375");
	nrOfFailedTestCases += ReportTestResult((VerifyRenderings<float, std::uint32_t, 8, 23>(reportTestCases, 10000)), test_tag, "float renderings");
	nrOfFailedTestCases += ReportTestResult((VerifyRenderings<double, std::uint64_t, 11, 52>(reportTestCases, 10000)), test_tag, "double renderings");
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
}
catch (char const* msg) {
	std::cerr << msg << '\n';
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Uncaught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << '\n';
	return EXIT_FAILURE;
}
