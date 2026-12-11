// logarithm.cpp: test suite runner for the logarithm functions (log2, log10, ln)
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
void GenerateTestCase(Ty a) {
	Ty ref;
	sw::universal::lns<nbits, rbits, bt> pa{}, pref{}, plog{};
	pa = a;
	ref = std::log(a);
	pref = ref;
	plog = sw::universal::log(pa);
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits) << a << " -> log(" << a << ") = " << std::setw(nbits) << ref << std::endl;
	std::cout << sw::universal::to_binary(pa) << " -> log( " << pa << ") = " << sw::universal::to_binary(plog) << " (reference: " << sw::universal::to_binary(pref) << ")   " ;
	std::cout << (pref == plog ? "PASS" : "FAIL") << std::endl << std::endl;
	std::cout << std::setprecision(5);
}

// log2|x| = k 2^-rbits is exact from the exponent, and log and log10 evaluate in efloat past double's
// range (#2150): log2(maxpos) on lns<32,8> was inf through double
template<typename Lns>
int VerifyLogarithmsPastDouble(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	auto fail = [&](const char* what) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL " << type_tag(Lns()) << ' ' << what << '\n'; };
	const Lns maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
	// log2 of a power of two is its exponent, at and beyond double's range
	for (int j : { -3000, -1500, -1, 1, 7, 1500, 3000 }) {
		if (!(log2(ldexp(Lns(1), j)) == Lns(j))) fail("log2(2^j) == j");
	}
	// log2 at the extremes: finite, and log2(maxpos) = 2^(nbits - rbits - 2) - 2^-rbits rounded once
	if (log2(maxpos).isnan() || log2(maxpos) == maxpos) fail("log2(maxpos) is finite and not maxpos");
	if (!(log2(maxpos) > Lns(0)) || !(log2(minpos) < Lns(0))) fail("log2 signs at the extremes");
	if (!(log2(Lns(1)).iszero()) || !log2(-Lns(1)).isnan() || !(log2(Lns(0)) == Lns(SpecificValue::maxneg))) fail("log2 special values");
	// log and log10 against libm, within one encoding: x in double's range, the result evaluated in efloat
	for (double v : { 0.001, 0.37, 1.5, 3.0, 10.0, 1234.5, 1.0e100 }) {
		const Lns x(v), l = log(x), r(std::log(double(x)));
		Lns up(r), dn(r);
		++up;
		--dn;
		if (!(l == r || l == up || l == dn)) fail("log within one encoding of libm");
		const Lns l10 = log10(x), r10(std::log10(double(x)));
		Lns up10(r10), dn10(r10);
		++up10;
		--dn10;
		if (!(l10 == r10 || l10 == up10 || l10 == dn10)) fail("log10 within one encoding of libm");
	}
	// log(2^3000) = 3000 ln 2, past double's range for the argument
	const Lns big = log(ldexp(Lns(1), 3000)), ref(3000.0 * 0.69314718055994530942);
	Lns up(ref), dn(ref);
	++up;
	--dn;
	if (!(big == ref || big == up || big == dn)) fail("log(2^3000) == 3000 ln 2");
	return nrOfFailedTestCases;
}

// log and log10 near 1 on a layout that fits a double: std::log(double(x)) kept few of x's bits
// there, so lns<48,40> log(2^(2^-40)) was 73 million units off. Now the exact log2|x| = k 2^-rbits
// times the constant, in double (#2204). Exponents k = +-1 .. +-2^20, against the efloat reference.
template<typename Lns>
int VerifyLogNearOne(bool reportTestCases) {
	using namespace sw::universal;
	int fails = 0;
	auto check = [&](const Lns& x) {
		const Lns r = log(x), r10 = log10(x);
		const Lns ref = lnsMathReference(x, [](const lns_math::E& v) { return log(v); });
		const Lns ref10 = lnsMathReference(x, [](const lns_math::E& v) { return log10(v); });
		if (r != ref || r10 != ref10) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: " << type_tag(x) << " log/log10(" << to_binary(x) << ") = " << r << " / " << r10 << ", expected " << ref << " / " << ref10 << '\n';
		}
	};
	constexpr unsigned ebits = Lns::nbits - 1u;   // the exponent field, two's complement, below the sign
	for (unsigned j = 0; j <= 20; ++j) {
		for (std::int64_t k : { std::int64_t(1) << j, -(std::int64_t(1) << j), (std::int64_t(1) << j) + 1, -(std::int64_t(1) << j) - 1 }) {
			Lns x;
			x.setbits(static_cast<std::uint64_t>(k) & ((std::uint64_t(1) << ebits) - 1u));
			check(x);
		}
	}
	return fails;
}

#define MANUAL_TESTING 0
#define GENERATE_LOG_TABLES 0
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

	std::string test_suite  = "lns<> mathlib logarithm validation";
	std::string test_tag    = "logarithm";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	// generate individual testcases to hand trace/debug
	GenerateTestCase<16, 1, uint8_t>(4.0f);

#if GENERATE_LOG_TABLES
	GenerateLogarithmTable<3, 0>();
	GenerateLogarithmTable<4, 0>();
	GenerateLogarithmTable<4, 1>();
	GenerateLogarithmTable<5, 0>();
	GenerateLogarithmTable<5, 1>();
	GenerateLogarithmTable<5, 2>();
	GenerateLogarithmTable<6, 0>();
	GenerateLogarithmTable<6, 1>();
	GenerateLogarithmTable<6, 2>();
	GenerateLogarithmTable<6, 3>();
	GenerateLogarithmTable<7, 0>();
#endif

	// manual exhaustive test
	nrOfFailedTestCases += ReportTestResult(VerifyLog< lns<8, 4, uint8_t> >(reportTestCases), "lns<8,4>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2< lns<8, 4, uint8_t> >(reportTestCases), "lns<8,4>", "log2");
	nrOfFailedTestCases += ReportTestResult(VerifyLog10< lns <8, 4, uint8_t > >(reportTestCases), "lns<8,4>", "log10");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	// exhaustive against libm: these layouts fit a double, so log and log10 take libm, and log2 is exact
	nrOfFailedTestCases += ReportTestResult(VerifyLog< lns<8, 4, uint8_t> >(reportTestCases), "lns<8,4>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2< lns<8, 4, uint8_t> >(reportTestCases), "lns<8,4>", "log2");
	nrOfFailedTestCases += ReportTestResult(VerifyLog10< lns<8, 4, uint8_t> >(reportTestCases), "lns<8,4>", "log10");
	nrOfFailedTestCases += ReportTestResult(VerifyLog< lns<10, 6, uint16_t> >(reportTestCases), "lns<10,6>", "log");
	nrOfFailedTestCases += ReportTestResult(VerifyLog2< lns<12, 7, uint16_t> >(reportTestCases), "lns<12,7>", "log2");

	// past double's range
	nrOfFailedTestCases += ReportTestResult(VerifyLogarithmsPastDouble< lns<32, 8, uint32_t> >(reportTestCases), "lns<32,8>", "log past double");
	nrOfFailedTestCases += ReportTestResult(VerifyLogarithmsPastDouble< lns<80, 40, uint32_t> >(reportTestCases), "lns<80,40>", "log past double");
	nrOfFailedTestCases += ReportTestResult(VerifyLogNearOne< lns<48, 40, uint32_t> >(reportTestCases), "lns<48,40>", "log near 1");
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
