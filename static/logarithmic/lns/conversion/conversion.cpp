// conversion.cpp : test suite runner for conversion operators to logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/verification/test_suite.hpp>
#include <random>

namespace sw { namespace universal {

		template<typename TestType, typename RefType>
		void ReportConversionError(const std::string& test_case, const std::string& op, double input, const TestType& result, RefType ref, const std::string& rounding) {
			constexpr size_t nbits = TestType::nbits;  // number system concept requires a static member indicating its size in bits
			auto old_precision = std::cerr.precision();
			std::cerr << std::setprecision(10);
			std::cerr << test_case
				<< " " << op << " "
				<< std::setw(NUMBER_COLUMN_WIDTH) << input
				<< " did not convert to "
				<< std::setw(NUMBER_COLUMN_WIDTH) << ref << " instead it yielded  "
				<< std::setw(NUMBER_COLUMN_WIDTH) << double(result)
				<< "  encoding " << std::setw(nbits) << to_binary(result) << " converted from " << to_binary(ref) << " " << rounding;
			std::cerr << '\n';
			std::cerr << std::setprecision(old_precision);
		}

		template<typename TestType, typename RefType>
		void ReportConversionSuccess(const std::string& test_case, const std::string& op, double input, const TestType& result, RefType ref, const std::string& rounding) {
			constexpr size_t nbits = TestType::nbits;  // number system concept requires a static member indicating its size in bits
			auto old_precision = std::cerr.precision();
			std::cerr << std::setprecision(10); 
			std::cerr << test_case
				<< " " << op << " "
				<< std::setw(NUMBER_COLUMN_WIDTH) << input
				<< " success            "
				<< std::setw(NUMBER_COLUMN_WIDTH) << result << " golden reference is "
				<< std::setw(NUMBER_COLUMN_WIDTH) << ref
				<< "  encoding " << std::setw(nbits) << to_binary(result) << " converted from " << to_binary(ref) << " " << rounding;
			std::cerr << '\n';
			std::cerr << std::setprecision(old_precision);
		}

		template<typename TestType, typename RefType>
		int Compare(double input, const TestType& result, const RefType& ref, const std::string& rounding, bool reportTestCases) {
			int fail = 0;
			double dresult = double(result);
			double dref = double(ref);
			if (std::fabs(dresult - dref) > 0.000000001) {
				fail++;
				if (reportTestCases) ReportConversionError("FAIL", "=", input, result, ref, rounding);
			}
			else {
				//if (reportTestCases) ReportConversionSuccess("PASS", "=", input, result, ref, rounding);
			}
			return fail;
		}

		// enumerate all conversion cases for a posit configuration
		template<size_t nbits, size_t rbits, typename bt, auto... x>
		int VerifyConversion(bool reportTestCases) {
			// we are going to generate a test set that consists of all lns configs and their midpoints
			// we do this by enumerating an lns that is 1-bit larger than the test configuration
			// These larger posits will be at the mid-point between the smaller sample values
			// and we'll enumerate the exact value, and a perturbation smaller and a perturbation larger
			// to test the rounding logic of the conversion.
			using TestType = lns<nbits, rbits, bt, x...>;
			using ContainingType = lns<nbits + 1, rbits + 1, bt, x...>;

			constexpr size_t max = nbits > 16 ? 16 : nbits;
			size_t NR_TEST_CASES = (size_t(1) << (max + 1));
			size_t QUARTER = (size_t(1) << (max - 1));
			size_t HALF = (size_t(1) << max);

			if constexpr (nbits > 16) {
				std::cout << "VerifyConversion: " << type_tag(TestType()) << " : NR_TEST_CASES = " << NR_TEST_CASES << " constrained due to nbits > 16" << std::endl;
			}

//			ContainingType halfMinpos(SpecificValue::minpos);  // in the more precise type
//			double dhalfMinpos = double(halfMinpos);
//			std::cerr << "half minpos : " << halfMinpos << " : " << to_binary(halfMinpos) << '\n';
	
			// execute the test
			int nrOfFailedTests = 0;
			for (size_t i = 0; i < NR_TEST_CASES; i++) {
				ContainingType ref, prev, next;
				// std::cerr << "i : " << i << '\n';
				ref.setbits(i);
				double da = double(ref);
				double eps = da * 1.0e-6; //  (da > 0 ? da * 1.0e-6 : da * -1.0e-6);
				double input;
				TestType a;
				if (i % 2) {
					if (i == QUARTER - 1) {
						if (reportTestCases) std::cerr << " odd-1: special case of project to maxpos\n";
						input = da - eps;
						a = input;
						prev.setbits(i - 1);
						nrOfFailedTests += Compare(input, a, prev, "round down to maxpos", reportTestCases);
						input = da + eps;
						a = input;
						nrOfFailedTests += Compare(input, a, prev, "project down to maxpos", reportTestCases);
					}
					else if (i == HALF - 1) {
						if (reportTestCases) std::cerr << " odd-2: special case of project to 1.0\n";
						input = da - eps;
						a = input;
						prev.setbits(i - 1);
						nrOfFailedTests += Compare(input, a, prev, "round down to 1.0", reportTestCases);
						input = da + eps;
						a = input;
						next.setbits(0);   // encoding of 1.0
						nrOfFailedTests += Compare(input, a, next, "round up to 1.0", reportTestCases);
					}
					else if (i == NR_TEST_CASES - 1) {
						if (reportTestCases) std::cerr << " odd-3: special case of project to -1.0\n";
						input = da - eps;
						a = input;
						prev.setbits(i - 1);
						nrOfFailedTests += Compare(input, a, prev, "round down to -1.0", reportTestCases);
						input = da + eps;
						a = input;
						next.setbits(0);
						next.setsign();       // encoding of -1.0
						nrOfFailedTests += Compare(input, a, next, "round up to -1.0", reportTestCases);
					}
					else {
						// for odd values, we are between lns values, so we create the round-up and round-down cases
						// std::cerr << " odd-4: between value case\n";
						// round-down
						input = da - eps;
						a = input;
						prev.setbits(i - 1);
						//next.setbits(i + 1);
						//std::cout << "da       : " << da << '\n';
						//std::cout << "eps      : " << eps << '\n';
						//std::cout << "input    : " << input << '\n';
						//std::cout << "previous : " << to_binary(prev) << " : " << prev << '\n';
						//std::cout << "midpoint : " << to_binary(ref) << " : " << ref << '\n';
						//std::cout << "next     : " << to_binary(next) << " : " << next << '\n';
						//std::cout << "sample   : " << to_binary(a) << " : " << a << '\n';
						//std::cout << input << " : " << float(ref) << " : " << float(next) << '\n';
						nrOfFailedTests += Compare(input, a, prev, "round down", reportTestCases);
						// round-up
						input = da + eps;
						a = input;
						next.setbits(i + 1);
						nrOfFailedTests += Compare(input, a, next, "round up", reportTestCases);
					}
				}
				else {
					// for the even values, we generate the round-to-actual cases
					if (i == QUARTER) {
						if (reportTestCases) std::cerr << "even-1: special case of rounding to 0\n";
						input = eps;
						a = input;
						nrOfFailedTests += Compare(input, a, ref, "round down", reportTestCases);
						input = 0.0;
						a = input;
						nrOfFailedTests += Compare(input, a, ref, " == ", reportTestCases);
						input = -eps;
						a = input;
						nrOfFailedTests += Compare(input, a, ref, "round up", reportTestCases);
					}
					else {
						// std::cerr << "even-2: same value case\n";
						// round-up
						input = da - eps;
						a = input;
						nrOfFailedTests += Compare(input, a, ref, "round up", reportTestCases);
						a = da;
						nrOfFailedTests += Compare(input, a, ref, " == ", reportTestCases);
						// round-down
						input = da + eps;
						a = input;
						nrOfFailedTests += Compare(input, a, ref, "round down", reportTestCases);
					}
				}
			}
			return nrOfFailedTests;
		}

		// enumerate all conversion cases for integers
		template<size_t nbits, size_t rbits, typename bt, auto... x>
		int VerifyIntegerConversion(bool reportTestCases) {
			using TestType = lns<nbits, rbits, bt, x...>;

			// we generate numbers from 1 via maxpos to -1 and through the special case of 0 back to 1
			constexpr unsigned max = nbits > 20 ? 20 : nbits;
			size_t NR_TEST_CASES = (size_t(1) << (max - 1)) + 1;
			int nrOfFailedTestCases = 0;
			// special cases in case we are clipped by the nbits > 20
			long ref = 0x80000000;  // -2147483648
			TestType result(ref);
			if (ref != result) {
				std::cout << " FAIL long(" << ref << ") != long(" << result << ") : reference = -2147483648" << std::endl;
				nrOfFailedTestCases++;
			}
			TestType v(1);
			for (size_t i = 0; i < NR_TEST_CASES; ++i) {
				if (!v.isnan()) {
					ref = (long)v; // obtain the integer cast of this lns
					result = ref;		// assign this integer to a lns				
					if (ref != result) { // compare the integer cast to the reference lns
						if (reportTestCases) std::cout << " FAIL long(" << v << ") != long(" << result << ") : reference = " << ref << std::endl;
						nrOfFailedTestCases++;
					}
					else {
						//if (reportTestCases) std::cout << " PASS " << v << " casts to " << result << " : reference = " << ref << std::endl;
					}
				}
				++v;
			}
			return nrOfFailedTestCases;
		}

} } // namespace sw::universal

template<typename TestType, typename Real>
void GenerateTestCase(double input, double reference, const TestType& result) {
	if (std::fabs(double(result) - reference) > 0.000000001)
		ReportConversionError("FAIL", "=", input, result, reference, std::string("faithful x = x"));
	else
		ReportConversionSuccess("PASS", "=", input, result, reference, std::string("faithful x = x"));
	std::cout << std::endl;
}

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

namespace sw { namespace universal {

	// The exponent a native value converts to is z = 2^rbits log2|v| rounded once to the nearest integer
	// (#2150). This reference computes z in efloat at 400 bits, apart from the conversion's double fast
	// path, and compares the exponent field.
	template<typename Lns>
	bool MatchesReference(double v, const Lns& c) {
		using E = lns_rounding::E;
		E a(v < 0.0 ? -v : v);
		a.set_precision(400);
		const E z = ldexp(log2(a), static_cast<int>(Lns::rbits));
		const E n = floor(z + E(0.5));   // a rational v is never on a tie
		Lns ref;
		lns_rounding::encode(n, v < 0.0, ref);
		for (unsigned i = 0; i < Lns::nbits; ++i) if (ref.at(i) != c.at(i)) return false;
		return true;
	}

	// float input equals double(f) input, and both are correctly rounded: the float went through its own
	// log2 and a second rounding (3% of lns<24,16> values, every lns<64,50> one disagreed)
	template<typename Lns>
	int VerifyNativeRounding(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		std::mt19937_64 rng(0x2150u + Lns::rbits);
		std::uniform_real_distribution<double> mantissa(1.0, 2.0);
		std::uniform_int_distribution<int> exponent(-60, 60);
		for (int t = 0; t < 2000; ++t) {
			const float f = static_cast<float>(std::ldexp(mantissa(rng), exponent(rng))) * ((t & 1) ? -1.0f : 1.0f);
			const double d = std::ldexp(mantissa(rng), exponent(rng)) * ((t & 2) ? -1.0 : 1.0);
			const Lns cf(f), cd(d);
			if (!(cf == Lns(double(f))) || !MatchesReference(double(f), cf) || !MatchesReference(d, cd)) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10) std::cerr << "FAIL " << type_tag(cf) << " from " << f << " or " << d << '\n';
			}
		}
		return nrOfFailedTestCases;
	}

	// native values with a negative exponent into layouts of 66 bits and more: the negative log2 lost its
	// sign extension past bit 63 (lns<80,40>(0.5) was inf, lns<66,32,uint64_t>(0.5) too)
	template<typename Lns>
	int VerifyWideNative(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		for (double v : { 0.5, -0.5, 0.25, 1.0e-3, -1.0e-3, 0.75, -3.0, 1.0e-300, -1.0e300, 1.0 / 3.0 }) {
			if (std::fabs(std::log2(std::fabs(v))) >= double(Lns::max_exponent)) continue;   // past the layout's range
			const Lns c(v);
			const double back = double(c);
			const double rel = (back - v) / v;
			if (c.isnan() || !(rel < 1.0e-9 && rel > -1.0e-9) || !MatchesReference(v, c)) {
				++nrOfFailedTestCases;
				if (reportTestCases) std::cerr << "FAIL " << type_tag(c) << '(' << v << ") = " << back << '\n';
			}
		}
		if (!(double(Lns(0.5)) == 0.5) || !(double(Lns(-0.125)) == -0.125)) ++nrOfFailedTestCases;   // powers of two are exact
		// an integer past 2^53 converts exactly through efloat, not through double
		if constexpr (Lns::max_exponent > 64 && Lns::rbits >= 56) {
			const long long big = (1ll << 60) + 1;   // not a double: through double it is 2^60
			if (Lns(big) == Lns(double(big))) ++nrOfFailedTestCases;
		}
		return nrOfFailedTestCases;
	}

	// one layout to another, exponent to exponent: limb types of one layout keep the encoding (33051 of
	// 33333 lns<64,50,uint8_t> encodings changed through double), and values past double's range survive
	template<typename Narrow, typename Wide>
	int VerifyLnsToLns(bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		std::mt19937_64 rng(0x2150u);
		for (int t = 0; t < 5000; ++t) {
			Narrow a;
			a.setbits(rng());
			if (a.isnan()) continue;
			const Wide w(a);
			const Narrow back(w);
			for (unsigned i = 0; i < Narrow::nbits; ++i) {
				if (back.at(i) != a.at(i)) {
					++nrOfFailedTestCases;
					if (reportTestCases && nrOfFailedTestCases < 10) std::cerr << "FAIL " << type_tag(a) << " -> " << type_tag(w) << " -> back: " << to_binary(a) << " != " << to_binary(back) << '\n';
					break;
				}
			}
		}
		return nrOfFailedTestCases;
	}

	template<typename Lns>
	int VerifyIntegerCastRule(bool reportTestCases) {
		// the #2104 rule (USER decision on #2150): truncate toward zero, saturate to +/-max(), NaN to the
		// integer NaR (min() signed, max() unsigned). NaN and out-of-range casts were undefined behaviour.
		int nrOfFailedTestCases = 0;
		auto fail = [&](const char* what) { ++nrOfFailedTestCases; if (reportTestCases) std::cerr << "FAIL " << type_tag(Lns()) << ' ' << what << '\n'; };
		Lns nan;
		nan.setnan();
		const Lns maxpos(SpecificValue::maxpos), maxneg(SpecificValue::maxneg);
		if (int(nan) != std::numeric_limits<int>::min() || (unsigned long long)(nan) != std::numeric_limits<unsigned long long>::max()) fail("NaN gives the integer NaR");
		if (int(maxpos) != std::numeric_limits<int>::max() || int(maxneg) != -std::numeric_limits<int>::max()) fail("int saturates to +-max()");
		if ((unsigned)(maxpos) != std::numeric_limits<unsigned>::max() - 1u || (unsigned)(maxneg) != 0u) fail("unsigned saturates to [0, max() - 1]");
		if (int(Lns(2.5)) != 2 || int(Lns(-2.5)) != -2 || int(Lns(0.9)) != 0 || int(Lns(-0.9)) != 0) fail("truncates toward zero");
		if ((long long)(Lns(1099511627776.0)) != 1099511627776ll) fail("2^40 is exact");
		return nrOfFailedTestCases;
	}

} }  // namespace sw::universal

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "lns<> conversion validation";
	std::string test_tag    = "conversion";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	{
		using LNS5_2 = lns<5, 2, std::uint8_t>;
		LNS5_2 minpos(SpecificValue::minpos);
		double mp = double(minpos);
		LNS5_2 result = mp;
		GenerateTestCase<LNS5_2, double>(mp, mp, result);
		double halfMinpos = mp / 2.0;
		result = halfMinpos;
		GenerateTestCase<LNS5_2, double>(halfMinpos, 0.0, result);
		double quarterMinpos = halfMinpos / 2.0;
		result = quarterMinpos;
		GenerateTestCase<LNS5_2, double>(quarterMinpos, 0.0, result);
		double threeQuarterMinpos = halfMinpos + quarterMinpos;
		result = threeQuarterMinpos;
		GenerateTestCase<LNS5_2, double>(threeQuarterMinpos, mp, result);

		using LNS6_3 = lns<6, 3, std::uint8_t>;
		LNS6_3 ref;
		ref.setbits(17);
		std::cout << to_binary(ref) << " : " << ref << '\n';
		double input = double(ref);
		result = input;
		std::cout << to_binary(ref) << " : " << ref << " -> " << result << " : " << to_binary(result) << '\n';
		GenerateTestCase<LNS5_2, double>(input, double(LNS5_2(SpecificValue::minpos)), result);
	}

	{
		using LNS5_2 = lns<5, 2, std::uint8_t>;
		using LNS6_3 = lns<6, 3, std::uint8_t>;

		constexpr size_t NR_SAMPLES = 32;
		LNS5_2 a;
		LNS6_3 b;
		for (size_t i = 0; i < NR_SAMPLES; ++i) {
			b.setbits(i);
			if (i % 2 == 0) {
				a.setbits(i / 2);
				std::cout << to_binary(b) << " : " << std::setw(10) << b << " - " << std::setw(10) << a << " : " << to_binary(a) << '\n';
			}
			else {
				std::cout << to_binary(b) << " : " << std::setw(10) << b << '\n';
			}
		}
	}

	nrOfFailedTestCases += VerifyConversion<5, 2, std::uint8_t>(true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return 0; 
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerConversion<4, 1, std::uint8_t>(true), "lns<4,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerConversion<5, 2, std::uint8_t>(true), "lns<5,2>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion<4, 1, std::uint8_t>(true), "lns<4,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<5, 2, std::uint8_t>(true), "lns<5,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<6, 3, std::uint8_t>(true), "lns<6,3>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion<4, 1, std::uint8_t>(true), "lns<4,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<5, 2, std::uint8_t>(true), "lns<5,2>", test_tag);

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	// #2150: correct rounding of float and double input, wide layouts, lns to lns, integer casts
	nrOfFailedTestCases += ReportTestResult(VerifyNativeRounding< lns<24, 16, std::uint32_t> >(reportTestCases), "lns<24,16>", "native rounding");
	nrOfFailedTestCases += ReportTestResult(VerifyNativeRounding< lns<40, 30, std::uint16_t> >(reportTestCases), "lns<40,30>", "native rounding");
	nrOfFailedTestCases += ReportTestResult(VerifyNativeRounding< lns<64, 50, std::uint64_t> >(reportTestCases), "lns<64,50>", "native rounding");
	nrOfFailedTestCases += ReportTestResult(VerifyWideNative< lns<66, 32, std::uint64_t> >(reportTestCases), "lns<66,32,uint64_t>", "wide native");
	nrOfFailedTestCases += ReportTestResult(VerifyWideNative< lns<80, 40, std::uint32_t> >(reportTestCases), "lns<80,40>", "wide native");
	nrOfFailedTestCases += ReportTestResult(VerifyWideNative< lns<70, 63, std::uint8_t> >(reportTestCases), "lns<70,63>", "wide native");
	nrOfFailedTestCases += ReportTestResult(VerifyWideNative< lns<96, 60, std::uint32_t> >(reportTestCases), "lns<96,60>", "wide native");
	nrOfFailedTestCases += ReportTestResult((VerifyLnsToLns< lns<64, 50, std::uint8_t>, lns<64, 50, std::uint64_t> >(reportTestCases)), "lns<64,50> u8 <-> u64", "lns to lns");
	nrOfFailedTestCases += ReportTestResult((VerifyLnsToLns< lns<24, 10, std::uint8_t>, lns<40, 20, std::uint32_t> >(reportTestCases)), "lns<24,10> <-> lns<40,20>", "lns to lns");
	nrOfFailedTestCases += ReportTestResult((VerifyLnsToLns< lns<32, 8, std::uint32_t>, lns<72, 8, std::uint16_t> >(reportTestCases)), "lns<32,8> <-> lns<72,8>", "lns to lns");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerCastRule< lns<16, 8, std::uint16_t> >(reportTestCases), "lns<16,8>", "integer cast");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerCastRule< lns<64, 20, std::uint64_t> >(reportTestCases), "lns<64,20>", "integer cast");
	nrOfFailedTestCases += ReportTestResult(VerifyIntegerCastRule< lns<80, 40, std::uint32_t> >(reportTestCases), "lns<80,40>", "integer cast");
	{
		// the exponent field of 2 in lns<70,63> is 2^63, past int64: the cast saturated it
		using L = lns<70, 63, std::uint8_t>;
		// exponent fields set directly: 30 2^63 is 2^30 exactly, 30 2^63 - 1 just below it
		L at, below;
		at.clear();
		for (unsigned b = 64; b < 68; ++b) at.setbit(b);           // 30 2^63 = 15 2^64
		below.clear();
		for (unsigned b = 0; b < 64; ++b) below.setbit(b);         // 30 2^63 - 1 = 14 2^64 + (2^64 - 1)
		for (unsigned b = 65; b < 68; ++b) below.setbit(b);
		if (int(L(2.0)) != 2 || int(L(-3.5)) != -3 || (long long)(at) != (1ll << 30) || (long long)(below) != (1ll << 30) - 1) {
			nrOfFailedTestCases += ReportTestResult(1, "lns<70,63>", "integer cast past an int64 exponent field");
		}
	}
	{
		// values past double's range survive a layout change, and saturate when they leave the target's range
		using L32 = lns<32, 8, std::uint32_t>;
		using L16 = lns<16, 8, std::uint16_t>;
		const L32 big = ldexp(L32(1), 3000);
		const lns<40, 8, std::uint32_t> wide(big);
		if (!(L32(wide) == big)) nrOfFailedTestCases += ReportTestResult(1, "lns<32,8>(2^3000) -> lns<40,8> -> back", "lns to lns");
		if (!(L16(big) == L16(SpecificValue::maxpos))) nrOfFailedTestCases += ReportTestResult(1, "lns<16,8>(lns<32,8>(2^3000)) saturates", "lns to lns");
		if (!(L16(L32(0.375)) == L16(0.375))) nrOfFailedTestCases += ReportTestResult(1, "lns<16,8>(lns<32,8>(0.375))", "lns to lns");
	}

	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 3, 0, std::uint8_t>(reportTestCases), "lns<3,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 3, 1, std::uint8_t>(reportTestCases), "lns<3,1>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 4, 0, std::uint8_t>(reportTestCases), "lns<4,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 4, 1, std::uint8_t>(reportTestCases), "lns<4,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 4, 2, std::uint8_t>(reportTestCases), "lns<4,2>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 6, 0, std::uint8_t>(reportTestCases), "lns<6,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 6, 1, std::uint8_t>(reportTestCases), "lns<6,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 6, 2, std::uint8_t>(reportTestCases), "lns<6,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 6, 3, std::uint8_t>(reportTestCases), "lns<6,3>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 6, 4, std::uint8_t>(reportTestCases), "lns<6,4>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 8, 0, std::uint8_t>(reportTestCases), "lns<8,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 8, 1, std::uint8_t>(reportTestCases), "lns<8,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 8, 2, std::uint8_t>(reportTestCases), "lns<8,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 8, 3, std::uint8_t>(reportTestCases), "lns<8,3>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 8, 4, std::uint8_t>(reportTestCases), "lns<8,4>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 8, 5, std::uint8_t>(reportTestCases), "lns<8,5>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 8, 6, std::uint8_t>(reportTestCases), "lns<8,6>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 9, 0, std::uint8_t>(reportTestCases), "lns<9,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 9, 1, std::uint8_t>(reportTestCases), "lns<9,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 9, 2, std::uint8_t>(reportTestCases), "lns<9,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 9, 3, std::uint8_t>(reportTestCases), "lns<9,3>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 9, 4, std::uint8_t>(reportTestCases), "lns<9,4>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 9, 5, std::uint8_t>(reportTestCases), "lns<9,5>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 9, 6, std::uint8_t>(reportTestCases), "lns<9,6>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion< 9, 7, std::uint8_t>(reportTestCases), "lns<9,7>", test_tag);


#endif

#if REGRESSION_LEVEL_2

#endif

#if REGRESSION_LEVEL_3

#endif

#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<10, 0, std::uint8_t>(reportTestCases), "lns<10,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<10, 1, std::uint8_t>(reportTestCases), "lns<10,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<10, 2, std::uint8_t>(reportTestCases), "lns<10,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<10, 3, std::uint8_t>(reportTestCases), "lns<10,3>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion<12, 0, std::uint8_t>(reportTestCases), "lns<12,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<12, 1, std::uint8_t>(reportTestCases), "lns<12,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<12, 2, std::uint8_t>(reportTestCases), "lns<12,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<12, 3, std::uint8_t>(reportTestCases), "lns<12,3>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion<14, 0, std::uint8_t>(reportTestCases), "lns<14,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<14, 1, std::uint8_t>(reportTestCases), "lns<14,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<14, 2, std::uint8_t>(reportTestCases), "lns<14,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<14, 3, std::uint8_t>(reportTestCases), "lns<14,3>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyConversion<16, 0, std::uint8_t>(reportTestCases), "lns<16,0>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<16, 1, std::uint8_t>(reportTestCases), "lns<16,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<16, 2, std::uint8_t>(reportTestCases), "lns<16,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyConversion<16, 3, std::uint8_t>(reportTestCases), "lns<16,3>", test_tag);
#endif // REGRESSION_LEVEL_4

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);

#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Unexpected universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Unexpected universal internal exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Unexpected runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}

/*
Generate Value table for an LNS<5,2> in TXT format
   #           Binary    sign   scale                         value          format
   0:        0b0.00.00       0       0                             1                1
   1:        0b0.00.01       0       0                       1.18921          1.18921
   2:        0b0.00.10       0       0                       1.41421          1.41421
   3:        0b0.00.11       0       0                       1.68179          1.68179
   4:        0b0.01.00       0       1                             2                2
   5:        0b0.01.01       0       1                       2.37841          2.37841
   6:        0b0.01.10       0       1                       2.82843          2.82843
   7:        0b0.01.11       0       1                       3.36359          3.36359
   8:        0b0.10.00       0      -2                             0                0
   9:        0b0.10.01       0      -2                      0.297302         0.297302
  10:        0b0.10.10       0      -2                      0.353553         0.353553
  11:        0b0.10.11       0      -2                      0.420448         0.420448
  12:        0b0.11.00       0      -1                           0.5              0.5
  13:        0b0.11.01       0      -1                      0.594604         0.594604
  14:        0b0.11.10       0      -1                      0.707107         0.707107
  15:        0b0.11.11       0      -1                      0.840896         0.840896
  16:        0b1.00.00       1       0                            -1               -1
  17:        0b1.00.01       1       0                      -1.18921         -1.18921
  18:        0b1.00.10       1       0                      -1.41421         -1.41421
  19:        0b1.00.11       1       0                      -1.68179         -1.68179
  20:        0b1.01.00       1       1                            -2               -2
  21:        0b1.01.01       1       1                      -2.37841         -2.37841
  22:        0b1.01.10       1       1                      -2.82843         -2.82843
  23:        0b1.01.11       1       1                      -3.36359         -3.36359
  24:        0b1.10.00       1      -2                     -nan(ind)        -nan(ind)
  25:        0b1.10.01       1      -2                     -0.297302        -0.297302
  26:        0b1.10.10       1      -2                     -0.353553        -0.353553
  27:        0b1.10.11       1      -2                     -0.420448        -0.420448
  28:        0b1.11.00       1      -1                          -0.5             -0.5
  29:        0b1.11.01       1      -1                     -0.594604        -0.594604
  30:        0b1.11.10       1      -1                     -0.707107        -0.707107
  31:        0b1.11.11       1      -1                     -0.840896        -0.840896
 */