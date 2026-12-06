// integral.cpp: hfloat trunc, floor, ceil, round, nextafter, min and max are hex-native (#2167)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// trunc, floor, ceil, round, min and max converted their arguments through double, which keeps 53
// of hfp64's 56 and hfp128's 112 fraction bits: trunc(0xFFFFFFFFFFFFF.F) rounded the argument up
// to 2^52 first, and min of two hfp64 values that differ past the 53rd bit returned neither.
// nextafter stepped with ++x / --x, which add and subtract 1.0, not one unit in the last hex digit.
// A value is written sign:exponent:fraction, the hfloat 0.fraction 16^exponent with its ndigits
// hex digits.
#include <universal/utility/directives.hpp>
#include <cstdint>
#include <cstdlib>
#include <string>

#include <universal/number/hfloat/hfloat.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using namespace sw::universal;

// the hfloat sign:exponent:fraction, built exactly
template<typename Hfloat>
Hfloat make(const std::string& text) {
	const std::size_t c1 = text.find(':');
	const std::size_t c2 = text.find(':', c1 + 1);
	const bool negative = text[0] == '-';
	const int e = std::atoi(text.substr(c1 + 1, c2 - c1 - 1).c_str());
	const std::string digits = text.substr(c2 + 1);
	typename Hfloat::frac_t f;
	for (std::size_t i = 0; i < digits.size(); ++i) {
		const char ch = digits[digits.size() - 1 - i];
		const unsigned d = (ch <= '9') ? static_cast<unsigned>(ch - '0') : static_cast<unsigned>(ch - 'A' + 10);
		for (unsigned b = 0; b < 4; ++b) if ((d >> b) & 1u) f.set(static_cast<unsigned>(4 * i + b));
	}
	Hfloat r;
	r.assign_truncated(negative, f, 4 * e - static_cast<int>(Hfloat::fbits));
	return r;
}

// an hfloat as sign:exponent:fraction
template<typename Hfloat>
std::string text_of(const Hfloat& x) {
	bool s{ false };
	int e{ 0 };
	typename Hfloat::frac_t f;
	x.decode(s, e, f);
	std::string digits;
	for (unsigned i = Hfloat::ndigits; i-- > 0;) {
		unsigned d = 0;
		for (unsigned b = 4; b-- > 0;) d = 2 * d + (f.test(4 * i + b) ? 1u : 0u);
		digits += "0123456789ABCDEF"[d];
	}
	return std::string(s ? "-" : "+") + ":" + std::to_string(e) + ":" + digits;
}

struct IntegralCase { const char* x; const char* trunc; const char* floor; const char* ceil; const char* round; };

const IntegralCase hfp32_integral[] = {
	{ "+:0:800000", "+:0:000000", "+:0:000000", "+:1:100000", "+:1:100000" },      // 0.5
	{ "-:0:800000", "+:0:000000", "-:1:100000", "+:0:000000", "-:1:100000" },      // -0.5
	{ "-:1:280000", "-:1:200000", "-:1:300000", "-:1:200000", "-:1:300000" },      // -2.5
	{ "+:0:FD70A3", "+:0:000000", "+:0:000000", "+:1:100000", "+:1:100000" },      // 0.99
	{ "+:5:FFFFF8", "+:5:FFFFF0", "+:5:FFFFF0", "+:6:100000", "+:6:100000" },      // 2^20 - 0.5
	{ "+:6:123456", "+:6:123456", "+:6:123456", "+:6:123456", "+:6:123456" },      // an integer
	{ "-:-3:123456", "+:0:000000", "-:1:100000", "+:0:000000", "+:0:000000" },     // tiny negative
};
const IntegralCase hfp64_integral[] = {
	// 2^52 - 1/16 has 56 significant bits: double rounded it to 2^52 first
	{ "+:13:FFFFFFFFFFFFFF", "+:13:FFFFFFFFFFFFF0", "+:13:FFFFFFFFFFFFF0", "+:14:10000000000000", "+:14:10000000000000" },
	{ "-:13:FFFFFFFFFFFFFF", "-:13:FFFFFFFFFFFFF0", "-:14:10000000000000", "-:13:FFFFFFFFFFFFF0", "-:14:10000000000000" },
	{ "+:13:12345678ABCDE7", "+:13:12345678ABCDE0", "+:13:12345678ABCDE0", "+:13:12345678ABCDF0", "+:13:12345678ABCDE0" },
	{ "+:13:12345678ABCDE8", "+:13:12345678ABCDE0", "+:13:12345678ABCDE0", "+:13:12345678ABCDF0", "+:13:12345678ABCDF0" },
	{ "-:1:28000000000000", "-:1:20000000000000", "-:1:30000000000000", "-:1:20000000000000", "-:1:30000000000000" },
};
const IntegralCase hfp128_integral[] = {
	{ "+:20:FFFFFFFFFFFFFFFFFFFFFFFFFFFF", "+:20:FFFFFFFFFFFFFFFFFFFF00000000", "+:20:FFFFFFFFFFFFFFFFFFFF00000000", "+:21:1000000000000000000000000000", "+:21:1000000000000000000000000000" },
	// 20 integer hex digits and a fraction of 0x0.56780001 (below one half)
	{ "-:20:123456789ABCDEF0123456780001", "-:20:123456789ABCDEF0123400000000", "-:20:123456789ABCDEF0123500000000", "-:20:123456789ABCDEF0123400000000", "-:20:123456789ABCDEF0123400000000" },
	{ "+:27:123456789ABCDEF0123456789AB8", "+:27:123456789ABCDEF0123456789AB0", "+:27:123456789ABCDEF0123456789AB0", "+:27:123456789ABCDEF0123456789AC0", "+:27:123456789ABCDEF0123456789AC0" },
	{ "+:28:123456789ABCDEF0123456789ABC", "+:28:123456789ABCDEF0123456789ABC", "+:28:123456789ABCDEF0123456789ABC", "+:28:123456789ABCDEF0123456789ABC", "+:28:123456789ABCDEF0123456789ABC" },
};

template<typename Hfloat, std::size_t N>
int VerifyIntegral(bool reportTestCases, const IntegralCase (&cases)[N]) {
	int fails = 0;
	auto same = [&](const Hfloat& r, const char* expected, const char* fn, const char* x) {
		if (text_of(r) != expected) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(r) << ' ' << fn << '(' << x << ") = " << text_of(r) << ", expected " << expected << '\n';
		}
	};
	for (const IntegralCase& c : cases) {
		const Hfloat x = make<Hfloat>(c.x);
		same(trunc(x), c.trunc, "trunc", c.x);
		same(floor(x), c.floor, "floor", c.x);
		same(ceil(x), c.ceil, "ceil", c.x);
		same(round(x), c.round, "round", c.x);
	}
	return fails;
}

// one unit in the last hex digit, with the wobble: below 16^k the unit is 16 times smaller
template<typename Hfloat>
int VerifyNextafter(bool reportTestCases) {
	int fails = 0;
	const std::string zeros(Hfloat::ndigits - 1, '0'), effs(Hfloat::ndigits - 1, 'F');
	auto same = [&](const Hfloat& r, const std::string& expected, const char* what) {
		if (text_of(r) != expected) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(r) << ' ' << what << " = " << text_of(r) << ", expected " << expected << '\n';
		}
	};
	const Hfloat one(1), two(2), zero(0), maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
	same(nextafter(one, two), "+:1:1" + zeros.substr(1) + "1", "nextafter(1, 2)");
	same(nextafter(one, zero), "+:0:F" + effs, "nextafter(1, 0)");
	same(nextafter(-one, zero), "-:0:F" + effs, "nextafter(-1, 0)");
	same(nextafter(-one, -two), "-:1:1" + zeros.substr(1) + "1", "nextafter(-1, -2)");
	same(nextafter(make<Hfloat>("+:-20:F" + effs), one), "+:-19:1" + zeros, "nextafter(16^-20 - unit, 1)");
	same(nextafter(make<Hfloat>("+:-20:1" + zeros), zero), "+:-21:F" + effs, "nextafter(16^-21, 0)");
	same(nextafter(zero, one), text_of(minpos), "nextafter(0, 1)");
	same(nextafter(zero, -one), text_of(-minpos), "nextafter(0, -1)");
	same(nextafter(minpos, zero), "+:0:0" + zeros, "nextafter(minpos, 0)");
	same(nextafter(maxpos, zero), "+:63:F" + effs.substr(1) + "E", "nextafter(maxpos, 0)");
	same(nextafter(maxpos, maxpos), text_of(maxpos), "nextafter(maxpos, maxpos)");
	same(nextafter(two, two), text_of(two), "nextafter(2, 2)");
	return fails;
}

// min and max compare the hfloats, not their doubles
template<typename Hfloat>
int VerifyMinMax(bool reportTestCases) {
	int fails = 0;
	const std::string zeros(Hfloat::ndigits - 2, '0');
	const Hfloat a = make<Hfloat>("+:1:F" + zeros + "1"), b = make<Hfloat>("+:1:F" + zeros + "2");   // 56 bits and more
	if (text_of(min(a, b)) != text_of(a) || text_of(min(b, a)) != text_of(a) || text_of(max(a, b)) != text_of(b) || text_of(max(b, a)) != text_of(b)) {
		++fails;
		if (reportTestCases) std::cerr << "FAIL: " << type_tag(a) << " min/max of " << text_of(a) << " and " << text_of(b) << " = " << text_of(min(a, b)) << " / " << text_of(max(a, b)) << '\n';
	}
	if (!(min(-a, b) == -a) || !(max(-a, -b) == -a)) {
		++fails;
		if (reportTestCases) std::cerr << "FAIL: " << type_tag(a) << " min/max with negative arguments\n";
	}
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

	std::string test_suite  = "hfloat rounding to integral, nextafter, min and max, hex-native (#2167)";
	std::string test_tag    = "integral/next";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyIntegral<hfp64>(reportTestCases, hfp64_integral), "hfp64", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyIntegral<hfp32>(reportTestCases, hfp32_integral), "hfp32 integral", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyIntegral<hfp64>(reportTestCases, hfp64_integral), "hfp64 integral", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyIntegral<hfp128>(reportTestCases, hfp128_integral), "hfp128 integral", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNextafter<hfp32>(reportTestCases), "hfp32 nextafter", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNextafter<hfp64>(reportTestCases), "hfp64 nextafter", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNextafter<hfp128>(reportTestCases), "hfp128 nextafter", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyMinMax<hfp64>(reportTestCases), "hfp64 min/max", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyMinMax<hfp128>(reportTestCases), "hfp128 min/max", test_tag);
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
