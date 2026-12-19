// stdfloat.cpp : the C++23 <stdfloat> extended floating-point types next to their Universal equivalents
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// C++23 (P1467) adds five optional extended floating-point types in <stdfloat>:
//
//   std::float16_t    IEEE-754 binary16       Universal: half == cfloat<16,5,uint16_t,true,false,false>
//   std::bfloat16_t   Google brain float      Universal: bfloat16
//   std::float32_t    IEEE-754 binary32       Universal: cfloat<32,8,uint32_t,true,false,false>
//   std::float64_t    IEEE-754 binary64       Universal: cfloat<64,11,uint32_t,true,false,false>
//   std::float128_t   IEEE-754 binary128      Universal: cfloat<128,15,uint32_t,true,false,false>
//
// Each type is optional: the compiler announces it with __STDCPP_FLOAT16_T__, __STDCPP_BFLOAT16_T__, ...
// This test shows how the types are declared and how they convert, and it cross-checks the 16-bit
// types bit for bit against the Universal types that share their encoding: every encoding, every
// rounding tie, and + - * / sqrt. Where the toolchain has no <stdfloat>, the test reports a SKIP.
//
// The tree builds at C++20; static/native/CMakeLists.txt raises only this target to C++23.
#include <universal/utility/directives.hpp>
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <type_traits>
#include <vector>
#if (__cplusplus > 202002L) && defined(__has_include)
#if __has_include(<stdfloat>)
#include <stdfloat>
#define STDFLOAT_HEADER_AVAILABLE 1
#endif
#endif
#ifndef STDFLOAT_HEADER_AVAILABLE
#define STDFLOAT_HEADER_AVAILABLE 0
#endif
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/bfloat16/bfloat16.hpp>
#include <universal/verification/test_suite.hpp>

#if STDFLOAT_HEADER_AVAILABLE && defined(__STDCPP_FLOAT16_T__)
#define STDFLOAT_HAS_FLOAT16 1
#else
#define STDFLOAT_HAS_FLOAT16 0
#endif
#if STDFLOAT_HEADER_AVAILABLE && defined(__STDCPP_BFLOAT16_T__)
#define STDFLOAT_HAS_BFLOAT16 1
#else
#define STDFLOAT_HAS_BFLOAT16 0
#endif
#if STDFLOAT_HEADER_AVAILABLE && defined(__STDCPP_FLOAT32_T__)
#define STDFLOAT_HAS_FLOAT32 1
#else
#define STDFLOAT_HAS_FLOAT32 0
#endif
#if STDFLOAT_HEADER_AVAILABLE && defined(__STDCPP_FLOAT64_T__)
#define STDFLOAT_HAS_FLOAT64 1
#else
#define STDFLOAT_HAS_FLOAT64 0
#endif
#if STDFLOAT_HEADER_AVAILABLE && defined(__STDCPP_FLOAT128_T__)
#define STDFLOAT_HAS_FLOAT128 1
#else
#define STDFLOAT_HAS_FLOAT128 0
#endif

namespace sw { namespace universal {

	using cfloat_binary32 = cfloat<32, 8, uint32_t, true, false, false>;
	using cfloat_binary64 = cfloat<64, 11, uint32_t, true, false, false>;
	using cfloat_binary128   = cfloat<128, 15, uint32_t, true, false, false>;

	// raw 16-bit encodings of the two Universal types that match a 16-bit std type
	inline std::uint16_t encoding(const half& v) noexcept { return static_cast<std::uint16_t>(v.block(0)); }
	inline std::uint16_t encoding(const bfloat16& v) noexcept { return static_cast<std::uint16_t>(v.bits()); }

	// a + b is well-formed for this pair of types
	template<typename A, typename B>
	concept Addable = requires(A a, B b) { a + b; };

	template<typename StdReal, typename UniversalReal>
	void ReportLimits(const std::string& stdName, const std::string& universalName) {
		using S = std::numeric_limits<StdReal>;
		using U = std::numeric_limits<UniversalReal>;
		auto row = [](const std::string& name, int digits, int minexp, int maxexp, double eps, double mn, double mx) {
			std::cout << std::left << std::setw(16) << name << std::right
			          << std::setw(8) << digits << std::setw(9) << minexp << std::setw(9) << maxexp
			          << std::setw(15) << eps << std::setw(15) << mn << std::setw(15) << mx << '\n';
		};
		row(stdName, S::digits, S::min_exponent, S::max_exponent,
			static_cast<double>(S::epsilon()), static_cast<double>(S::min()), static_cast<double>(S::max()));
		row(universalName, U::digits, U::min_exponent, U::max_exponent,
			double(U::epsilon()), double(U::min()), double(U::max()));
	}

	// numeric_limits agree between a std type and its Universal equivalent. compareValues compares the
	// limit values through double, which is exact for every type narrower than binary128.
	template<typename StdReal, typename UniversalReal>
	int VerifyLimits(bool reportTestCases, const std::string& name, bool compareValues = true) {
		using S = std::numeric_limits<StdReal>;
		using U = std::numeric_limits<UniversalReal>;
		int nrOfFailedTestCases = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cout << "FAIL: " << name << " numeric_limits " << what << " differs\n";
			}
		};
		check(S::digits == U::digits, "digits");
		check(S::min_exponent == U::min_exponent, "min_exponent");
		check(S::max_exponent == U::max_exponent, "max_exponent");
		if (compareValues) {
			check(static_cast<double>(S::max()) == double(U::max()), "max()");
			check(static_cast<double>(S::lowest()) == double(U::lowest()), "lowest()");
			check(static_cast<double>(S::min()) == double(U::min()), "min()");
			check(static_cast<double>(S::epsilon()) == double(U::epsilon()), "epsilon()");
			check(static_cast<double>(S::denorm_min()) == double(U::denorm_min()), "denorm_min()");
		}
		return nrOfFailedTestCases;
	}

	// every 16-bit encoding decodes to the same value, and that value encodes back to the same bits
	template<typename StdReal, typename UniversalReal>
	int VerifyEncodings(bool reportTestCases, const std::string& name) {
		int nrOfFailedTestCases = 0;
		for (unsigned u = 0; u < 0x10000u; ++u) {
			std::uint16_t bits = static_cast<std::uint16_t>(u);
			StdReal s = std::bit_cast<StdReal>(bits);
			float f = static_cast<float>(s);   // exact: float holds every 16-bit value
			UniversalReal v(f);
			bool ok = std::isnan(f) ? v.isnan() : (encoding(v) == bits);
			// and back: Universal -> float -> std is exact for a representable value
			StdReal back = static_cast<StdReal>(float(v));
			if (!std::isnan(f)) ok = ok && (std::bit_cast<std::uint16_t>(back) == bits);
			if (!ok) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10)
					std::cout << "FAIL: " << name << " encoding 0x" << std::hex << u << " -> universal 0x" << encoding(v) << std::dec << '\n';
			}
		}
		return nrOfFailedTestCases;
	}

	// conversion from float and double rounds the same way: exact ties (round to nearest, ties to even),
	// one ulp of the source either side of a tie, and the tie above maxpos that overflows to inf
	template<typename StdReal, typename UniversalReal>
	int VerifyRounding(bool reportTestCases, const std::string& name) {
		int nrOfFailedTestCases = 0;
		auto compare = [&](auto x) {
			StdReal s = static_cast<StdReal>(x);
			UniversalReal v(x);
			std::uint16_t expected = std::bit_cast<std::uint16_t>(s);
			if (encoding(v) != expected) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10)
					std::cout << "FAIL: " << name << " rounding of " << std::setprecision(17) << static_cast<double>(x)
					          << " : std 0x" << std::hex << expected << " universal 0x" << encoding(v) << std::dec << '\n';
			}
		};
		auto value = [](unsigned u) { return static_cast<float>(std::bit_cast<StdReal>(static_cast<std::uint16_t>(u))); };
		const unsigned maxpos = std::bit_cast<std::uint16_t>(std::numeric_limits<StdReal>::max());
		for (unsigned u = 0; u <= maxpos; ++u) {
			float lo = value(u);
			// the gap to the next value; above maxpos, continue the spacing of the top binade.
			// lo + gap/2 is exact and finite: lo + hi would overflow float in bfloat16's top binade.
			float gap = (u < maxpos) ? value(u + 1) - lo : lo - value(u - 1);
			float mid = lo + gap / 2.0f;
			for (float sign : { 1.0f, -1.0f }) {
				float x = sign * mid;
				compare(x);
				compare(std::nextafter(x, 0.0f));
				compare(std::nextafter(x, sign * std::numeric_limits<float>::infinity()));
				double d = static_cast<double>(x);
				compare(d);
				compare(std::nextafter(d, 0.0));
				compare(std::nextafter(d, static_cast<double>(sign) * std::numeric_limits<double>::infinity()));
			}
		}
		return nrOfFailedTestCases;
	}

	// fma(a, b, c) of two 16-bit operands rounded once, as IEEE-754 requires. The product a * b
	// is exact in double; TwoSum gives s + err == a * b + c exactly. Every rounding boundary of the
	// 16-bit type (a value or a midpoint) is a double, so s rounds like the exact sum unless s is
	// itself a midpoint; then err breaks the tie, and stepping s one double ulp toward err gives a
	// value that rounds the same way as the exact sum.
	// std::fma is not the reference: with GCC 15 / libstdc++ the 16-bit overloads round twice (a
	// wider fma, then the conversion), and miss the correctly rounded result for about 1 in 380
	// random bfloat16_t triples and 1 in 27000 float16_t triples.
	template<typename StdReal>
	StdReal fma_once(StdReal a, StdReal b, StdReal c) {
		using limits = std::numeric_limits<StdReal>;
		double p = static_cast<double>(a) * static_cast<double>(b);
		double dc = static_cast<double>(c);
		double s = p + dc;
		if (std::isfinite(s)) {
			double bb = s - p;
			double err = (p - (s - bb)) + (dc - bb);
			if (err != 0.0) {
				int e = std::max(static_cast<int>(std::ilogb(s)), limits::min_exponent - 1);
				double q = std::ldexp(s, (limits::digits - 1) - e);   // s in units of the 16-bit ulp
				if (q - std::floor(q) == 0.5) s = std::nextafter(s, err > 0.0 ? INFINITY : -INFINITY);
			}
		}
		return static_cast<StdReal>(s);
	}

	// nextafter by value, without std::nextafter: GCC 13.3 with Ubuntu 24.04's glibc cannot link
	// libstdc++'s 16-bit overloads at -O0 (nextafterf16 and __builtin_nextafterf16b are undefined
	// references; at -O2 GCC expands them inline). The reference is the sorted line of every
	// 16-bit value: the next value toward t is the neighbour on that line, and the step onto zero
	// keeps x's sign, as IEEE-754 nextUp/nextDown do. It shares no code with an encoding-level
	// implementation.
	template<typename StdReal>
	StdReal nextafter_by_value(StdReal x, StdReal t) {
		static const std::vector<float> line = [] {
			std::vector<float> v;
			for (unsigned u = 0; u < 0x10000u; ++u) {
				float f = static_cast<float>(std::bit_cast<StdReal>(static_cast<std::uint16_t>(u)));
				if (!std::isnan(f) && !(f == 0.0f && std::signbit(f))) v.push_back(f);   // one zero, both infinities
			}
			std::sort(v.begin(), v.end());
			return v;
		}();
		float fx = static_cast<float>(x), ft = static_cast<float>(t);
		if (std::isnan(fx) || std::isnan(ft)) return std::numeric_limits<StdReal>::quiet_NaN();
		if (fx == ft) return t;
		float r = (ft > fx) ? *std::upper_bound(line.begin(), line.end(), fx)
		                    : *(std::lower_bound(line.begin(), line.end(), fx) - 1);
		if (r == 0.0f) r = std::copysign(0.0f, fx);
		return static_cast<StdReal>(r);
	}

	// + - * / fma on random encodings, and sqrt and nextafter on every encoding, agree bit for bit
	template<typename StdReal, typename UniversalReal>
	int VerifyArithmetic(bool reportTestCases, const std::string& name, unsigned nrOfRandoms) {
		int nrOfFailedTestCases = 0;
		auto compare = [&](StdReal s, const UniversalReal& v, const char* op, std::uint16_t a, std::uint16_t b) {
			bool ok = std::isnan(static_cast<float>(s)) ? v.isnan() : (encoding(v) == std::bit_cast<std::uint16_t>(s));
			if (!ok) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10)
					std::cout << "FAIL: " << name << " 0x" << std::hex << a << ' ' << op << " 0x" << b
					          << " : std 0x" << std::bit_cast<std::uint16_t>(s) << " universal 0x" << encoding(v) << std::dec << '\n';
			}
		};
		std::mt19937 rng(2265);
		std::uniform_int_distribution<unsigned> encodings(0, 0xFFFFu);
		for (unsigned i = 0; i < nrOfRandoms; ++i) {
			std::uint16_t ea = static_cast<std::uint16_t>(encodings(rng));
			std::uint16_t eb = static_cast<std::uint16_t>(encodings(rng));
			StdReal a = std::bit_cast<StdReal>(ea), b = std::bit_cast<StdReal>(eb);
			UniversalReal ua(static_cast<float>(a)), ub(static_cast<float>(b));
			compare(static_cast<StdReal>(a + b), ua + ub, "+", ea, eb);
			compare(static_cast<StdReal>(a - b), ua - ub, "-", ea, eb);
			compare(static_cast<StdReal>(a * b), ua * ub, "*", ea, eb);
			compare(static_cast<StdReal>(a / b), ua / ub, "/", ea, eb);
			// fma with a random addend, and with the negated rounded product, where only the
			// rounding error of a * b survives: a separately rounded multiply-add returns zero there
			std::uint16_t ec = static_cast<std::uint16_t>(encodings(rng));
			StdReal c = std::bit_cast<StdReal>(ec);
			UniversalReal uc(static_cast<float>(c));
			compare(fma_once(a, b, c), fma(ua, ub, uc), "fma", ea, eb);
			StdReal p = static_cast<StdReal>(-(a * b));
			UniversalReal up(static_cast<float>(p));
			compare(fma_once(a, b, p), fma(ua, ub, up), "fma(-ab)", ea, eb);
		}
		using limits = std::numeric_limits<StdReal>;
		const StdReal inf = limits::infinity();
		for (unsigned u = 0; u < 0x10000u; ++u) {
			std::uint16_t e = static_cast<std::uint16_t>(u);
			StdReal a = std::bit_cast<StdReal>(e);
			UniversalReal ua(static_cast<float>(a));
			compare(std::sqrt(a), sqrt(ua), "sqrt", e, e);
			compare(nextafter_by_value(a, inf), nextafter(ua, UniversalReal(static_cast<float>(inf))), "nextafter +inf", e, e);
			compare(nextafter_by_value(a, -inf), nextafter(ua, UniversalReal(static_cast<float>(-inf))), "nextafter -inf", e, e);
			compare(nextafter_by_value(a, StdReal(0)), nextafter(ua, UniversalReal(0.0f)), "nextafter 0", e, e);
			compare(nextafter_by_value(a, limits::quiet_NaN()), nextafter(ua, UniversalReal(std::numeric_limits<float>::quiet_NaN())), "nextafter NaN", e, e);
		}
		return nrOfFailedTestCases;
	}

#if STDFLOAT_HEADER_AVAILABLE
	// which <stdfloat> types this toolchain provides: declarations, literal suffixes, and the
	// numeric_limits of each type next to its Universal equivalent
	void ReportShowcase() {
		std::cout << "std::float16_t  : " << (STDFLOAT_HAS_FLOAT16  ? "available" : "SKIP, not provided") << '\n';
		std::cout << "std::bfloat16_t : " << (STDFLOAT_HAS_BFLOAT16 ? "available" : "SKIP, not provided") << '\n';
		std::cout << "std::float32_t  : " << (STDFLOAT_HAS_FLOAT32  ? "available" : "SKIP, not provided") << '\n';
		std::cout << "std::float64_t  : " << (STDFLOAT_HAS_FLOAT64  ? "available" : "SKIP, not provided") << '\n';
		std::cout << "std::float128_t : " << (STDFLOAT_HAS_FLOAT128 ? "available" : "SKIP, not provided") << "\n\n";

#if STDFLOAT_HAS_FLOAT16 || STDFLOAT_HAS_BFLOAT16 || STDFLOAT_HAS_FLOAT32 || STDFLOAT_HAS_FLOAT64 || STDFLOAT_HAS_FLOAT128
		std::cout << std::left << std::setw(16) << "type" << std::right << std::setw(8) << "digits" << std::setw(9) << "minexp"
		          << std::setw(9) << "maxexp" << std::setw(15) << "epsilon" << std::setw(15) << "min" << std::setw(15) << "max" << '\n';
#endif
		std::cout << std::setprecision(6);
#if STDFLOAT_HAS_FLOAT16
		{
			[[maybe_unused]] std::float16_t h = 1.0f16;
			ReportLimits<std::float16_t, half>("std::float16_t", "half");
		}
#endif
#if STDFLOAT_HAS_BFLOAT16
		{
			[[maybe_unused]] std::bfloat16_t b = 1.0bf16;
			ReportLimits<std::bfloat16_t, bfloat16>("std::bfloat16_t", "bfloat16");
		}
#endif
#if STDFLOAT_HAS_FLOAT32
		{
			[[maybe_unused]] std::float32_t s = 1.0f32;
			ReportLimits<std::float32_t, cfloat_binary32>("std::float32_t", "cfloat<32,8>");
		}
#endif
#if STDFLOAT_HAS_FLOAT64
		{
			[[maybe_unused]] std::float64_t d = 1.0f64;
			ReportLimits<std::float64_t, cfloat_binary64>("std::float64_t", "cfloat<64,11>");
		}
#endif
#if STDFLOAT_HAS_FLOAT128
		{
			// the columns print through double: binary128 min() underflows to 0 and max() overflows to inf
			[[maybe_unused]] std::float128_t q = 1.0f128;
			ReportLimits<std::float128_t, cfloat_binary128>("std::float128_t", "cfloat<128,15>");
		}
#endif
		std::cout << '\n';
	}

	// conversion rank rules (P1467) as compile-time checks, and construction of a Universal type
	// from, and conversion back to, a std type (#2266; every type in stdfloat_conversion.cpp)
	int VerifyConversionRules() {
		int nrOfFailedTestCases = 0;
#if STDFLOAT_HAS_FLOAT32 && STDFLOAT_HAS_FLOAT64
		// std::float32_t and float share a layout and a conversion rank but are distinct types
		static_assert(!std::is_same_v<std::float32_t, float>);
		static_assert(!std::is_same_v<std::float64_t, double>);
		static_assert(std::is_convertible_v<std::float32_t, float> && std::is_convertible_v<float, std::float32_t>);
#endif
#if STDFLOAT_HAS_FLOAT16
		// widening is implicit. Narrowing needs a static_cast: even direct-initialization,
		// std::float16_t h(1.0f), is not allowed (GCC accepts it with a -Wnarrowing pedantic
		// warning, which this tree's -Wno-narrowing silences).
		static_assert(std::is_convertible_v<std::float16_t, float>);
		static_assert(!std::is_convertible_v<float, std::float16_t>);
		static_assert(!std::is_constructible_v<std::float16_t, float>);
		static_assert(std::is_same_v<decltype(static_cast<std::float16_t>(1.0f)), std::float16_t>);
		// Universal types construct from the extended types (#2266). With only the native
		// constructors the call was ambiguous: the float16_t argument is as close to the
		// int/long/unsigned constructors as to the float one. A constrained template constructor
		// takes it through float, which holds every float16_t exactly.
		static_assert(std::is_convertible_v<std::float16_t, half>);
		static_assert(std::is_constructible_v<half, std::float16_t>);
		// and convert back explicitly, as to float
		static_assert(std::is_constructible_v<std::float16_t, half> && !std::is_convertible_v<half, std::float16_t>);
		{
			std::float16_t x = 0.1f16;
			half h = x;
			if (std::bit_cast<std::uint16_t>(x) != encoding(h) || std::bit_cast<std::uint16_t>(static_cast<std::float16_t>(h)) != encoding(h)) {
				++nrOfFailedTestCases;
				std::cout << "FAIL: half(std::float16_t) and back do not keep the encoding\n";
			}
		}
#endif
#if STDFLOAT_HAS_FLOAT16 && STDFLOAT_HAS_BFLOAT16
		// float16_t and bfloat16_t have unordered conversion ranks: neither converts implicitly to the
		// other, and mixed arithmetic has no common type
		static_assert(!std::is_convertible_v<std::float16_t, std::bfloat16_t>);
		static_assert(!std::is_convertible_v<std::bfloat16_t, std::float16_t>);
		static_assert(!Addable<std::float16_t, std::bfloat16_t>);
		static_assert(Addable<std::float16_t, float> && Addable<std::bfloat16_t, float>);
#endif
		return nrOfFailedTestCases;
	}
#endif  // STDFLOAT_HEADER_AVAILABLE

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
#define REGRESSION_LEVEL_2 0
#define REGRESSION_LEVEL_3 0
#define REGRESSION_LEVEL_4 0
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "C++23 <stdfloat> extended floating-point types";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if !STDFLOAT_HEADER_AVAILABLE
	std::cout << "SKIP: <stdfloat> is not available with this toolchain (__cplusplus = " << __cplusplus << ")\n";
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
	ReportShowcase();
	nrOfFailedTestCases += ReportTestResult(VerifyConversionRules(), "<stdfloat>", "conversion rank rules");

#if MANUAL_TESTING
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else

#if REGRESSION_LEVEL_1
#if STDFLOAT_HAS_FLOAT16
	nrOfFailedTestCases += ReportTestResult(VerifyLimits<std::float16_t, half>(reportTestCases, "float16_t"), "std::float16_t vs half", "numeric_limits");
	nrOfFailedTestCases += ReportTestResult(VerifyEncodings<std::float16_t, half>(reportTestCases, "float16_t"), "std::float16_t vs half", "all encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyRounding<std::float16_t, half>(reportTestCases, "float16_t"), "std::float16_t vs half", "rounding ties");
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<std::float16_t, half>(reportTestCases, "float16_t", 10000), "std::float16_t vs half", "+ - * / fma sqrt nextafter");
#endif
#if STDFLOAT_HAS_BFLOAT16
	nrOfFailedTestCases += ReportTestResult(VerifyLimits<std::bfloat16_t, bfloat16>(reportTestCases, "bfloat16_t"), "std::bfloat16_t vs bfloat16", "numeric_limits");
	nrOfFailedTestCases += ReportTestResult(VerifyEncodings<std::bfloat16_t, bfloat16>(reportTestCases, "bfloat16_t"), "std::bfloat16_t vs bfloat16", "all encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyRounding<std::bfloat16_t, bfloat16>(reportTestCases, "bfloat16_t"), "std::bfloat16_t vs bfloat16", "rounding ties");
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<std::bfloat16_t, bfloat16>(reportTestCases, "bfloat16_t", 10000), "std::bfloat16_t vs bfloat16", "+ - * / fma sqrt nextafter");
#endif
#if STDFLOAT_HAS_FLOAT32
	nrOfFailedTestCases += ReportTestResult(VerifyLimits<std::float32_t, cfloat_binary32>(reportTestCases, "float32_t"), "std::float32_t vs cfloat<32,8>", "numeric_limits");
#endif
#if STDFLOAT_HAS_FLOAT64
	nrOfFailedTestCases += ReportTestResult(VerifyLimits<std::float64_t, cfloat_binary64>(reportTestCases, "float64_t"), "std::float64_t vs cfloat<64,11>", "numeric_limits");
#endif
#if STDFLOAT_HAS_FLOAT128
	// the limit values of binary128 do not fit a double: compare the precision and exponent range only
	nrOfFailedTestCases += ReportTestResult(VerifyLimits<std::float128_t, cfloat_binary128>(reportTestCases, "float128_t", false), "std::float128_t vs cfloat<128,15>", "numeric_limits");
#endif
#endif

#if REGRESSION_LEVEL_2
#if STDFLOAT_HAS_FLOAT16
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<std::float16_t, half>(reportTestCases, "float16_t", 100000), "std::float16_t vs half", "+ - * / fma sqrt nextafter");
#endif
#if STDFLOAT_HAS_BFLOAT16
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<std::bfloat16_t, bfloat16>(reportTestCases, "bfloat16_t", 100000), "std::bfloat16_t vs bfloat16", "+ - * / fma sqrt nextafter");
#endif
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#if STDFLOAT_HAS_FLOAT16
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<std::float16_t, half>(reportTestCases, "float16_t", 10000000), "std::float16_t vs half", "+ - * / fma sqrt nextafter");
#endif
#if STDFLOAT_HAS_BFLOAT16
	nrOfFailedTestCases += ReportTestResult(VerifyArithmetic<std::bfloat16_t, bfloat16>(reportTestCases, "bfloat16_t", 10000000), "std::bfloat16_t vs bfloat16", "+ - * / fma sqrt nextafter");
#endif
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
#endif  // STDFLOAT_HEADER_AVAILABLE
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
