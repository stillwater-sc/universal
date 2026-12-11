// extended_range.cpp: dbns arithmetic past double's range, and the exponent-based math functions (#2151)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <limits>
#include <universal/number/dbns/dbns.hpp>
#include <universal/number/efloat/efloat.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// The arithmetic goes through double inside its range and through the exponents past it (USER
	// decision on #2151). Through double, on dbns<16,5> (range to 3^1023 ~ 2^1621): 3^700 / 3^600 and
	// 3^700 * 0.5^30 saturated to maxpos, 3^700 - 3^700 was NaN, and sqrt(3^700) was maxpos.
	template<typename Dbns>
	int VerifyExtendedRange(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL " << type_tag(Dbns()) << ' ' << what << '\n'; }
		};
		auto pair = [](long long a, long long b, bool negative = false) { Dbns d; d.setExponentPair(a, b, negative); return d; };
		const Dbns t700 = pair(0, 700), t600 = pair(0, 600), t100 = pair(0, 100);
		check(t700 / t600 == t100, "3^700 / 3^600 == 3^100");
		check(t700 * pair(30, 0) == pair(30, 700), "3^700 * 0.5^30 is exact");
		check(t600 * t100 == t700, "3^600 * 3^100 == 3^700");
		check((t700 - t700).iszero() && (pair(5, 700, true) + pair(5, 700)).iszero(), "x - x is zero past double's range");
		{
			Dbns twice;
			twice.setLog2(700.0 * 1.5849625007211562 + 1.0, false);   // 2 3^700 = 0.5^-1 3^700, rounded
			check(t700 + t700 == twice, "x + x is 2x");
		}
		check(sqrt(t700) == pair(0, 350) && sqrt(pair(2, 700)) == pair(1, 350), "sqrt from the exponents");
		check(sqrt(pair(0, 701)) > pair(0, 350) && sqrt(pair(0, 701)) < pair(0, 351), "sqrt of an odd exponent rounds between");
		// a sum past double's range: 3^700 + 3^699 = 3^699 * 4 = 0.5^-2 3^699, the nearest encoding to it
		{
			const Dbns s = t700 + pair(0, 699);
			Dbns ref;
			ref.setLog2(699.0 * 1.5849625007211562 + 2.0, false);
			check(s == ref, "3^700 + 3^699 in the log domain");
			check(s > t700 && s < pair(0, 702), "3^700 + 3^699 between 3^700 and 3^702");
		}
		// ldexp is an exponent add, frexp splits off the binary exponent
		check(ldexp(pair(10, 700), 5) == pair(5, 700) && ldexp(pair(10, 3), -4) == pair(14, 3), "ldexp moves the first exponent");
		int e = 0;
		const Dbns m = frexp(t100, &e);
		check(e == static_cast<int>(100 * 1.5849625007211562) + 1 && m >= Dbns(0.5) && m < Dbns(1.0), "frexp(3^100): exp and a fraction in [1/2, 1)");
		// inside double's range the double path is unchanged
		check(Dbns(3) * Dbns(9) == Dbns(27) && Dbns(27) / Dbns(3) == Dbns(9), "products inside double's range");
		// conversion to double and float is rounded once
		check(double(pair(0, 398)) == static_cast<double>(std::pow(3.0L, 398)) || std::numeric_limits<long double>::digits < 64, "double(3^398) correctly rounded");
		check(float(pair(0, 58)) == static_cast<float>(std::pow(3.0L, 58)) || std::numeric_limits<long double>::digits < 64, "float(3^58) correctly rounded");
		return nrOfFailedTestCases;
	}

	// float and double conversion of every encoding of a small layout against the exact value 3^b 2^-a
	// rounded once (b <= 40: 3^b is an exact 64-bit integer, rounded to the target, then scaled)
	template<typename Dbns>
	int VerifyNativeConversionRoundedOnce(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		for (uint64_t i = 0; i < (uint64_t(1) << Dbns::nbits); ++i) {
			Dbns d;
			d.setbits(i);
			if (d.isnan() || d.iszero()) continue;
			const uint64_t a = d.extractExponent(0), b = d.extractExponent(1);
			if (b > 40) continue;
			uint64_t p = 1;
			for (uint64_t k = 0; k < b; ++k) p *= 3u;
			const double ref = std::ldexp(static_cast<double>(p), -static_cast<int>(a)) * (d.sign() ? -1.0 : 1.0);
			if (double(d) != ref) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10) std::cerr << "FAIL double(" << to_binary(d) << ") = " << double(d) << " expected " << ref << '\n';
			}
		}
		return nrOfFailedTestCases;
	}

	// the edges the log-domain path and the conversions must handle (local CodeRabbit review of #2151)
	inline int VerifyEdges(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		auto check = [&](bool ok, const char* what) {
			if (!ok) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL " << what << '\n'; }
		};
		{
			// two magnitudes whose log2 round to the same double: the difference comes from the exponent
			// differences, 190537 log2(3) - 301994 ~ 3e-7, so x - y and y - x are finite with opposite signs
			using D = dbns<53, 20, std::uint32_t>;
			D x, y;
			x.setExponentPair(301994, 4000190537ll, false);
			y.setExponentPair(0, 4000000000ll, false);
			const D d = x - y, e = y - x;
			check(!d.isnan() && !d.iszero() && !e.isnan() && (d.sign() != e.sign()) && (d.sign() == (x < y)), "x - y of nearly equal huge magnitudes");
		}
		{
			// far below double's range: 0.5^(2^31) converts to 0, without an int overflow in ldexp
			using D = dbns<34, 32, std::uint64_t>;
			D x;
			x.setExponentPair(2147483648ll, 0, false);
			check(double(x) == 0.0 && float(x) == 0.0f, "0.5^(2^31) converts to zero");
			// frexp with an exponent past int: the fraction goes with the clamped exponent, so ldexp rebuilds x
			D y;
			y.setExponentPair(2147483650ll, 0, false);   // 2^-2147483650: floor(log2) + 1 is below INT_MIN
			int e = 0;
			const D m = frexp(y, &e);
			check(e == std::numeric_limits<int>::min() && ldexp(m, e) == y, "frexp past int pairs the fraction with the clamped exponent");
		}
		{
			// frexp keeps the fraction in [1/2, 1) after rounding: dbns<8,3>(243) = 3^5, 243/256 rounds to 1
			using D = dbns<8, 3>;
			int e = 0;
			const D m = frexp(D(243), &e);
			check(double(m) >= 0.5 && double(m) < 1.0, "frexp(243) on dbns<8,3> keeps the fraction below 1");
		}
		{
			// setLog2 outside the search's reach
			using D = dbns<8, 3>;
			D a, b, c;
			a.setLog2(1.0e30, false);
			b.setLog2(-1.0e30, false);
			c.setLog2(std::numeric_limits<double>::quiet_NaN(), false);
			check(a == D(SpecificValue::maxpos) && b.iszero() && c.isnan(), "setLog2 of +-1e30 and NaN");
		}
		return nrOfFailedTestCases;
	}

	// Past b = 1450, 3^b no longer fits efloat<72> exactly, and the conversions fell back to 2^L in
	// double, L = b log2(3) - a, whose error grows with b: dbns<24,12> (3169, 2000) was 1254 ulps
	// off, and (3109, 2000) to uint64 was 321144 off (#2204). The reference forms 3^b exactly in
	// efloat<112> (3584 bits, past 3^2047's 3245) and rounds once.
	// a conversion past b = 1450 stays a constant expression: the efloat bracket reads thread-local
	// state, and constant evaluation keeps the scaling fallback (#2204)
	constexpr dbns<24, 12, std::uint32_t> PastExactRange(unsigned a, unsigned b) {
		dbns<24, 12, std::uint32_t> x;
		x.clear();
		x.setexponent(0, a);
		x.setexponent(1, b);
		return x;
	}
#if !defined(_MSC_VER)   // CONSTEXPRESSION: MSVC's double conversion is not constexpr
	constexpr double PastExactRangeConstant = double(PastExactRange(3169u, 2000u));
	static_assert(PastExactRangeConstant > 1.89 && PastExactRangeConstant < 1.91, "dbns<24,12> (3169, 2000) as a constant expression");
#endif

	int VerifyPastExactRange(bool reportTestCases) {
		using D = dbns<24, 12, std::uint32_t>;
		using X = efloat<112>;
		int fails = 0;
		auto exact = [](unsigned a, unsigned b) {
			X r(1.0), base(3.0);
			r.set_precision(3584);
			base.set_precision(3584);
			for (unsigned e = b; e != 0; e >>= 1) {
				if (e & 1u) r *= base;
				if (e > 1u) base *= base;
			}
			return ldexp(r, -static_cast<int>(a));
		};
		for (unsigned b : { 1451u, 1600u, 2000u, 2047u }) {
			const long long c = static_cast<long long>(std::floor(b * 1.5849625007211562));
			for (long long d : { -1000LL, -100LL, -60LL, -1LL, 0LL, 1LL, 7LL, 100LL, 1000LL }) {
				const long long a = c + d;
				if (a < 0 || a > 4095) continue;
				D x;
				x.clear();
				x.setexponent(0, static_cast<std::uint32_t>(a));
				x.setexponent(1, b);
				const X v = exact(static_cast<unsigned>(a), b);
				const double ref = double(v);
				if (!(double(x) == ref)) {
					++fails;
					if (reportTestCases) std::cerr << "FAIL: dbns<24,12> (" << a << ", " << b << ") to double: " << std::hexfloat << double(x) << ", expected " << ref << std::defaultfloat << '\n';
				}
				if (ref >= 1.0 && ref < 18446744073709551616.0) {   // the integer casts: floor, exactly
					const X f = floor(v);
					const X two32 = ldexp(X(1.0), 32);
					const X hi = floor(f / two32);
					const std::uint64_t want = (static_cast<std::uint64_t>(double(hi)) << 32) | static_cast<std::uint64_t>(double(f - hi * two32));
					const std::uint64_t got = static_cast<std::uint64_t>(x);
					if (got != want) {
						++fails;
						if (reportTestCases) std::cerr << "FAIL: dbns<24,12> (" << a << ", " << b << ") to uint64: " << got << ", expected " << want << '\n';
					}
				}
			}
		}
		// the bracket leaves efloat's status flags and rounding mode as they were (#2151, #2204)
		{
			const RoundingMode mode = efloat_rounding_mode;
			efloat_rounding_mode = RoundingMode::RoundTowardPositive;
			clear_efloat_exceptions();
			D x;
			x.clear(); x.setexponent(0, 3100u); x.setexponent(1, 2000u);
			(void)double(x);
			x.clear(); x.setexponent(0, 2350u); x.setexponent(1, 1500u);
			(void)static_cast<std::uint64_t>(x);
			const std::uint32_t flags = get_efloat_exceptions();
			const bool modeKept = (efloat_rounding_mode == RoundingMode::RoundTowardPositive);
			efloat_rounding_mode = mode;
			if (flags != 0u || !modeKept) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL: dbns<24,12> conversions past b = 1450 changed efloat's state: flags " << flags << (modeKept ? "" : ", rounding mode") << '\n';
			}
		}
		// the two values of the sweep
		{
			D x;
			x.clear(); x.setexponent(0, 3169u); x.setexponent(1, 2000u);
			if (!(double(x) == 0x1.e6104b7d05f2ep+0)) { ++fails; if (reportTestCases) std::cerr << "FAIL: dbns<24,12> (3169, 2000) is not 0x1.e6104b7d05f2ep+0\n"; }
			x.clear(); x.setexponent(0, 3109u); x.setexponent(1, 2000u);
			if (static_cast<std::uint64_t>(x) != 2189036081400196728ull) { ++fails; if (reportTestCases) std::cerr << "FAIL: dbns<24,12> (3109, 2000) to uint64 is not 2189036081400196728\n"; }
		}
		return fails;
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

	std::string test_suite  = "dbns arithmetic past double's range";
	std::string test_tag    = "extended range";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	nrOfFailedTestCases += ReportTestResult(VerifyExtendedRange< dbns<16, 5, std::uint16_t> >(true), "dbns<16,5>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyExtendedRange< dbns<16, 5, std::uint16_t> >(reportTestCases), "dbns<16,5>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyEdges(reportTestCases), "dbns", "edges");
	nrOfFailedTestCases += ReportTestResult(VerifyPastExactRange(reportTestCases), "dbns<24,12>", "conversions past b = 1450");
	nrOfFailedTestCases += ReportTestResult(VerifyExtendedRange< dbns<16, 5, std::uint8_t> >(reportTestCases), "dbns<16,5,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNativeConversionRoundedOnce< dbns<12, 5, std::uint16_t> >(reportTestCases), "dbns<12,5>", "double rounded once");
	nrOfFailedTestCases += ReportTestResult(VerifyNativeConversionRoundedOnce< dbns<16, 9, std::uint16_t> >(reportTestCases), "dbns<16,9>", "double rounded once");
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
