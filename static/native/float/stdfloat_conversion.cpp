// stdfloat_conversion.cpp : Universal types constructed from and converted to the C++23 <stdfloat> types (#2266)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// universal/native/stdfloat.hpp gives every scalar number system three members:
//   - a constructor and an assignment from std::float16_t, bfloat16_t, float32_t and float64_t,
//     through the exact native carrier (float or double), so X(v) is X(float(v)) or X(double(v));
//   - explicit operator Real() into those types: float32_t and float64_t through the type's own
//     float and double conversions; float16_t and bfloat16_t through double, offered only where
//     every value of the type is a double, so the conversion rounds once.
// For each type, this test checks:
//   - construction and assignment over every 16-bit encoding against X(float(v));
//   - which conversions the type offers;
//   - the out-conversion against Universal's own half and bfloat16 rounding of the same value.
// That double(x) is exact is the static gate in stdfloat.hpp; it is not checked at run time,
// because X(double(x)) rounds back to x for a type such as lns, where double(x) is not exact.
// Where the toolchain has no <stdfloat>, the test reports a SKIP.
#include <universal/utility/directives.hpp>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <type_traits>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/bfloat16/bfloat16.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/bposit/bposit.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/dbns/dbns.hpp>
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/number/areal/areal.hpp>
#include <universal/number/dd/dd.hpp>
#include <universal/number/qd/qd.hpp>
#include <universal/number/dd_cascade/dd_cascade.hpp>
#include <universal/number/td_cascade/td_cascade.hpp>
#include <universal/number/qd_cascade/qd_cascade.hpp>
#include <universal/number/takum/takum.hpp>
#include <universal/number/dfloat/dfloat.hpp>
#include <universal/number/hfloat/hfloat.hpp>
#include <universal/number/microfloat/microfloat.hpp>
#include <universal/number/e8m0/e8m0.hpp>
#include <universal/number/integer/integer.hpp>
#include <universal/number/efloat/efloat.hpp>
#include <universal/number/ereal/ereal.hpp>
#include <universal/number/lindex/lindex.hpp>
#include <universal/number/dfixpnt/dfixpnt.hpp>
#include <universal/number/rational/rational.hpp>
#include <universal/number/einteger/einteger.hpp>
#include <universal/verification/test_suite.hpp>

// universal/native/stdfloat.hpp sets UNIVERSAL_HAS_STDFLOAT only when <stdfloat> was included:
// GCC defines the __STDCPP_* macros even for a standard library that lacks the header
#if UNIVERSAL_HAS_STDFLOAT && defined(__STDCPP_FLOAT16_T__) && defined(__STDCPP_BFLOAT16_T__) && defined(__STDCPP_FLOAT32_T__) && defined(__STDCPP_FLOAT64_T__)
#define STDFLOAT_CONVERSION_AVAILABLE 1
#else
#define STDFLOAT_CONVERSION_AVAILABLE 0
#endif

#if STDFLOAT_CONVERSION_AVAILABLE
namespace sw { namespace universal {

	inline std::uint16_t encoding(const half& v) noexcept { return static_cast<std::uint16_t>(v.block(0)); }
	inline std::uint16_t encoding(const bfloat16& v) noexcept { return static_cast<std::uint16_t>(v.bits()); }

	// a and b hold the same value, or both are NaN
	template<typename X>
	bool same(const X& a, const X& b) {
		const double da = double(a), db = double(b);
		if (std::isnan(da) || std::isnan(db)) return std::isnan(da) && std::isnan(db);
		return a == b;
	}

	// X(v), X = v and X(carrier(v)) agree, exception or value
	template<typename X, typename StdReal>
	bool construct_agrees(StdReal v) {
		using C = stdfloat_carrier_t<StdReal>;
		bool threwA = false, threwB = false, threwC = false;
		X a{}, b{}, c{};
		try { a = X(v); } catch (...) { threwA = true; }
		try { b = X(static_cast<C>(v)); } catch (...) { threwB = true; }
		try { c = v; } catch (...) { threwC = true; }
		if (threwA || threwB || threwC) return threwA == threwB && threwB == threwC;
		return same(a, b) && same(c, b);
	}

	template<typename X>
	int VerifyConstruction(bool reportTestCases, const std::string& name) {
		int nrOfFailedTestCases = 0;
		auto fail = [&](const char* type, double v) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: " << name << '(' << type << ' ' << v << ")\n";
		};
		for (unsigned u = 0; u < 0x10000u; ++u) {
			const std::uint16_t e = static_cast<std::uint16_t>(u);
			const std::float16_t h = std::bit_cast<std::float16_t>(e);
			const std::bfloat16_t b = std::bit_cast<std::bfloat16_t>(e);
			if (!construct_agrees<X>(h)) fail("float16_t", static_cast<double>(h));
			if (!construct_agrees<X>(b)) fail("bfloat16_t", static_cast<double>(b));
		}
		std::mt19937_64 rng(2266);
		std::uniform_real_distribution<double> significand(-2.0, 2.0);
		std::uniform_int_distribution<int> scale(-40, 40);
		const double specials[] = { 0.0, -0.0, 1.0, -1.0, 0.1, 1.0e30, -1.0e-30,
			std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN() };
		auto check32_64 = [&](double d) {
			if (!construct_agrees<X>(static_cast<std::float32_t>(static_cast<float>(d)))) fail("float32_t", d);
			if (!construct_agrees<X>(static_cast<std::float64_t>(d))) fail("float64_t", d);
		};
		for (double d : specials) check32_64(d);
		for (int i = 0; i < 1000; ++i) check32_64(std::ldexp(significand(rng), scale(rng)));
		return nrOfFailedTestCases;
	}

	// the out-conversion into a 16-bit type rounds the value of x once: against Universal's own
	// rounding of double(x) into the same encoding
	template<typename X, typename StdReal, typename Reference>
	int VerifyConversion16(bool reportTestCases, const std::string& name, const char* type) {
		int nrOfFailedTestCases = 0;
		auto check = [&](const X& x) {
			const double d = double(x);
			const StdReal r = static_cast<StdReal>(x);
			const Reference ref(d);
			const bool ok = std::isnan(d) ? std::isnan(static_cast<float>(r)) : (std::bit_cast<std::uint16_t>(r) == encoding(ref));
			if (!ok) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10)
					std::cout << "FAIL: " << name << " -> " << type << " of " << d << " : 0x" << std::hex << std::bit_cast<std::uint16_t>(r)
					          << " expected 0x" << encoding(ref) << std::dec << '\n';
			}
		};
		// every 16-bit value, as X holds it, and random values over X's range
		auto value = [](unsigned u) { return static_cast<float>(std::bit_cast<StdReal>(static_cast<std::uint16_t>(u))); };
		for (unsigned u = 0; u < 0x10000u; ++u) {
			try { check(X(value(u))); } catch (...) {}
		}
		// the midpoint of every pair of adjacent 16-bit values, and the encodings of X one step
		// either side of it: a second rounding (x -> float -> 16-bit, say) goes wrong exactly there
		const unsigned maxpos = std::bit_cast<std::uint16_t>(std::numeric_limits<StdReal>::max());
		for (unsigned u = 0; u < maxpos; ++u) {
			const float lo = value(u);
			const float mid = lo + (value(u + 1) - lo) / 2.0f;   // exact in float
			for (float sign : { 1.0f, -1.0f }) {
				try {
					const X t(sign * mid);
					X up(t), down(t);
					++up;
					--down;
					check(t);
					check(up);
					check(down);
				} catch (...) {}
			}
		}
		std::mt19937_64 rng(2266);
		std::uniform_real_distribution<double> significand(-2.0, 2.0);
		std::uniform_int_distribution<int> scale(-140, 140);
		for (int i = 0; i < 20000; ++i) {
			try { check(X(std::ldexp(significand(rng), scale(rng)))); } catch (...) {}
		}
		return nrOfFailedTestCases;
	}

	// float32_t and float64_t come from the type's own float and double conversions
	template<typename X>
	int VerifyConversion32_64(bool reportTestCases, const std::string& name) {
		int nrOfFailedTestCases = 0;
		std::mt19937_64 rng(2266);
		std::uniform_real_distribution<double> significand(-2.0, 2.0);
		std::uniform_int_distribution<int> scale(-60, 60);
		for (int i = 0; i < 2000; ++i) {
			X x{};
			try { x = X(std::ldexp(significand(rng), scale(rng))); } catch (...) { continue; }
			const float f = float(x);
			const double d = double(x);
			const float f32 = static_cast<float>(static_cast<std::float32_t>(x));
			const double f64 = static_cast<double>(static_cast<std::float64_t>(x));
			const bool ok = (std::bit_cast<std::uint32_t>(f) == std::bit_cast<std::uint32_t>(f32) || (std::isnan(f) && std::isnan(f32)))
			             && (std::bit_cast<std::uint64_t>(d) == std::bit_cast<std::uint64_t>(f64) || (std::isnan(d) && std::isnan(f64)));
			if (!ok) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10) std::cout << "FAIL: " << name << " -> float32_t/float64_t of " << d << '\n';
			}
		}
		return nrOfFailedTestCases;
	}

	// values whose low bits break a float tie: 1 + 2^-24 is the midpoint
	// between 1 and 1 + 2^-23, and 2^-54 lifts it above, so float32_t must be 1 + 2^-23. A route
	// through double rounds the lower component away and the tie to even, giving 1. Samples built
	// from a double, as in VerifyConversion32_64, leave the lower components zero and miss this.
	int VerifyTieBreakingLowerComponents(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		const float expected = 1.0f + 0x1p-23f;
		auto check = [&](const char* name, std::float32_t r, float want) {
			if (static_cast<float>(r) != want) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cout << "FAIL: " << name << " -> float32_t of a value just beyond +/-(1 + 2^-24) is " << static_cast<float>(r) << '\n';
			}
		};
		check("dd", static_cast<std::float32_t>(dd(1.0 + 0x1p-24, 0x1p-54)), expected);
		check("-dd", static_cast<std::float32_t>(-dd(1.0 + 0x1p-24, 0x1p-54)), -expected);
		check("td_cascade", static_cast<std::float32_t>(td_cascade(1.0 + 0x1p-24, 0x1p-54, 0.0)), expected);
		// the wide single-encoding and elastic types, whose operator float rounded twice (#2273)
		bposit<64, 2, 0> b;
		b.setbits((1ull << 62) | (1ull << 37) | 1ull);                            // 1 + 2^-24 + 2^-61
		check("bposit<64,2,0>", static_cast<std::float32_t>(b), expected);
		check("-bposit<64,2,0>", static_cast<std::float32_t>(-b), -expected);
		const areal<80, 15> a = areal<80, 15>(1.0 + 0x1p-24) + areal<80, 15>(0x1p-56);
		check("areal<80,15>", static_cast<std::float32_t>(a), expected);
		check("-areal<80,15>", static_cast<std::float32_t>(-a), -expected);
		const ereal<> e = ereal<>(1.0 + 0x1p-24) + ereal<>(0x1p-56);
		check("ereal", static_cast<std::float32_t>(e), expected);
		check("-ereal", static_cast<std::float32_t>(-e), -expected);
		return nrOfFailedTestCases;
	}

	// which conversions the type offers, and the explicitness of the constructor matches float's
	template<typename X, bool offers16>
	constexpr bool conversions_offered() {
		return std::is_constructible_v<X, std::float16_t> && std::is_constructible_v<X, std::bfloat16_t>
		    && std::is_constructible_v<X, std::float32_t> && std::is_constructible_v<X, std::float64_t>
		    && (std::is_convertible_v<std::float16_t, X> == std::is_convertible_v<float, X>)
		    && (std::is_convertible_v<std::bfloat16_t, X> == std::is_convertible_v<float, X>)
		    && std::is_constructible_v<std::float32_t, X> && std::is_constructible_v<std::float64_t, X>
		    && !std::is_convertible_v<X, std::float32_t>   // the out-conversion is explicit
		    && (std::is_constructible_v<std::float16_t, X> == offers16)
		    && (std::is_constructible_v<std::bfloat16_t, X> == offers16);
	}

	template<typename X, bool offers16>
	int VerifyType(bool reportTestCases, const std::string& name) {
		static_assert(conversions_offered<X, offers16>());
		int nrOfFailedTestCases = 0;
		nrOfFailedTestCases += VerifyConstruction<X>(reportTestCases, name);
		nrOfFailedTestCases += VerifyConversion32_64<X>(reportTestCases, name);
		if constexpr (offers16) {
			nrOfFailedTestCases += VerifyConversion16<X, std::float16_t, half>(reportTestCases, name, "float16_t");
			nrOfFailedTestCases += VerifyConversion16<X, std::bfloat16_t, bfloat16>(reportTestCases, name, "bfloat16_t");
		}
		return nrOfFailedTestCases;
	}

}}  // namespace sw::universal
#endif  // STDFLOAT_CONVERSION_AVAILABLE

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
#define REGRESSION_LEVEL_2 0
#define REGRESSION_LEVEL_3 0
#define REGRESSION_LEVEL_4 0
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "Universal types from and to the C++23 <stdfloat> types";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if !STDFLOAT_CONVERSION_AVAILABLE
	std::cout << "SKIP: std::float16_t, bfloat16_t, float32_t and float64_t are not all available with this toolchain\n";
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
	// float128_t has no exact native carrier on every platform: not supported yet
#if defined(__STDCPP_FLOAT128_T__)
	static_assert(!std::is_constructible_v<half, std::float128_t>);
#endif

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyType<half, true>(reportTestCases, "half"), "half", "stdfloat");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
	// every value is a double: the 16-bit out-conversion is offered
	nrOfFailedTestCases += ReportTestResult(VerifyType<half, true>(reportTestCases, "half"), "half", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<cfloat<12, 5, std::uint16_t, true, false, false>, true>(reportTestCases, "cfloat<12,5>"), "cfloat<12,5>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<cfloat<32, 8, std::uint32_t, true, false, false>, true>(reportTestCases, "cfloat<32,8>"), "cfloat<32,8>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<bfloat16, true>(reportTestCases, "bfloat16"), "bfloat16", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<posit<16, 1>, true>(reportTestCases, "posit<16,1>"), "posit<16,1>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<posit<32, 2>, true>(reportTestCases, "posit<32,2>"), "posit<32,2>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<bposit<16, 5, 2>, true>(reportTestCases, "bposit<16,5,2>"), "bposit<16,5,2>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<fixpnt<16, 8>, true>(reportTestCases, "fixpnt<16,8>"), "fixpnt<16,8>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<areal<16, 5>, true>(reportTestCases, "areal<16,5>"), "areal<16,5>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<takum<16>, true>(reportTestCases, "takum<16>"), "takum<16>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<e4m3, true>(reportTestCases, "e4m3"), "e4m3", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<e5m2, true>(reportTestCases, "e5m2"), "e5m2", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<e8m0, true>(reportTestCases, "e8m0"), "e8m0", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<integer<16>, true>(reportTestCases, "integer<16>"), "integer<16>", "stdfloat");
	// the edges of the stdfloat_convertible gate (#2325), both sides: 53 digits are doubles, 54 are
	// not (integer<54> and fixpnt<54,0> hold 53 magnitude bits); a max_exponent of 993 is inside
	// double's 1024, posit<34,5>'s 1025 is not
	nrOfFailedTestCases += ReportTestResult(VerifyType<integer<54>, true>(reportTestCases, "integer<54>"), "integer<54>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<integer<55>, false>(reportTestCases, "integer<55>"), "integer<55>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<fixpnt<54, 0>, true>(reportTestCases, "fixpnt<54,0>"), "fixpnt<54,0>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<fixpnt<55, 0>, false>(reportTestCases, "fixpnt<55,0>"), "fixpnt<55,0>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<posit<33, 5>, true>(reportTestCases, "posit<33,5>"), "posit<33,5>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<posit<34, 5>, false>(reportTestCases, "posit<34,5>"), "posit<34,5>", "stdfloat");
	// values that are not doubles (more digits, a non-binary radix, or not dyadic): construction only
	nrOfFailedTestCases += ReportTestResult(VerifyType<lns<16, 8>, false>(reportTestCases, "lns<16,8>"), "lns<16,8>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<dbns<8, 3>, false>(reportTestCases, "dbns<8,3>"), "dbns<8,3>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<lindex<16>, false>(reportTestCases, "lindex<16>"), "lindex<16>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<rational<16>, false>(reportTestCases, "rational<16>"), "rational<16>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<rational<8, base8>, false>(reportTestCases, "rational<8,base8>"), "rational<8,base8>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<rational<8, base10>, false>(reportTestCases, "rational<8,base10>"), "rational<8,base10>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<rational<8, base16>, false>(reportTestCases, "rational<8,base16>"), "rational<8,base16>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<dd, false>(reportTestCases, "dd"), "dd", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<qd, false>(reportTestCases, "qd"), "qd", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<dd_cascade, false>(reportTestCases, "dd_cascade"), "dd_cascade", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<td_cascade, false>(reportTestCases, "td_cascade"), "td_cascade", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<qd_cascade, false>(reportTestCases, "qd_cascade"), "qd_cascade", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyTieBreakingLowerComponents(reportTestCases), "dd/td_cascade/bposit/areal/ereal", "float32_t tie");
	nrOfFailedTestCases += ReportTestResult(VerifyType<dfloat<7, 6>, false>(reportTestCases, "dfloat<7,6>"), "dfloat<7,6>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<hfloat<6, 7>, false>(reportTestCases, "hfloat<6,7>"), "hfloat<6,7>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<dfixpnt<8, 4>, false>(reportTestCases, "dfixpnt<8,4>"), "dfixpnt<8,4>", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<efloat<>, false>(reportTestCases, "efloat"), "efloat", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<ereal<>, false>(reportTestCases, "ereal"), "ereal", "stdfloat");
	nrOfFailedTestCases += ReportTestResult(VerifyType<einteger<std::uint32_t>, false>(reportTestCases, "einteger"), "einteger", "stdfloat");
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
#endif  // STDFLOAT_CONVERSION_AVAILABLE
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Uncaught runtime error: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
