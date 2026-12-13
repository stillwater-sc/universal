//  fractionviz.cpp : fraction bits visualization of native IEEE-754 types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <universal/utility/bit_cast.hpp>
#include <iostream>
#include <string>
#include <cmath>
#include <cfenv>
#include <limits>

//#include <universal/native/integers.hpp>
#include <universal/native/ieee754.hpp>
#include <universal/verification/test_suite.hpp>

// conditional compile flags
#define MANUAL_TESTING 0
#define STRESS_TESTING 0

// TODO: make it work for long double
// that special at bit[63] is a kicker
//                         16  15   14   13   12   11   10    9    8    7    6    5    4    3    2    1
// 0b0.111'1111'1111'1111.x100'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000
// 0b0.000'0000'0000'0000.0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000'0000

// Convert a NaN mask into an IEEE-754 field-aligned bit pattern. A float or double mask is the
// whole encoding. The x87 long double masks are fraction-field masks (ieee754_gcc.hpp), so an
// 80-bit pattern is the all-ones exponent, the explicit integer bit, and the fraction mask.
std::string MaskToIeee754(uint64_t mask, unsigned nbits, unsigned es) {
	std::stringstream s;
	if (nbits == 0) return "unsupported";
	if (nbits > 64) {
		unsigned fbits = nbits - es - 2;  // 80 bits: sign, 15 exponent bits, integer bit, 63 fraction bits
		s << "0b0." << std::string(es, '1') << ".1";
		for (unsigned i = fbits; i-- > 0;) s << ((mask >> i) & 1u ? '1' : '0');
		return s.str();
	}
	uint64_t bit = (1ull << (nbits - 1));
	s << (bit & mask ? "0b1." : "0b0.");
	bit >>= 1;
	for (unsigned i = 0; i < es; ++i) {
		s << (bit & mask ? '1' : '0');
		bit >>= 1;
	}
	s << '.';
	for (unsigned i = 0; i < nbits - es - 1; ++i) {
		s << (bit & mask ? '1' : '0');
		bit >>= 1;
	}
	return s.str();
}

template<typename NativeReal,
		 typename = typename std::enable_if< std::is_floating_point<NativeReal>::value, NativeReal>::type
>
void CheckQuietNaN() {
	if (std::numeric_limits<NativeReal>::has_quiet_NaN) {
		NativeReal f = std::numeric_limits<NativeReal>::quiet_NaN();
		std::cout << typeid(NativeReal).name() << " has a quiet NaN encoding : \n";
		std::cout << sw::universal::to_binary(f) << std::endl;
		std::cout << MaskToIeee754(
			sw::universal::ieee754_parameter<NativeReal>::qnanmask,
			sw::universal::ieee754_parameter<NativeReal>::nbits,
			sw::universal::ieee754_parameter<NativeReal>::ebits) << std::endl;
	}
	else {
		std::cout << typeid(NativeReal).name() << " does not have a quiet NaN encoding\n";
	}
}

template<typename NativeReal,
	typename = typename std::enable_if< std::is_floating_point<NativeReal>::value, NativeReal>::type
>
void CheckSignallingNaN() {
	if (std::numeric_limits<NativeReal>::has_signaling_NaN) {
		NativeReal f = std::numeric_limits<NativeReal>::signaling_NaN();
		std::cout << typeid(NativeReal).name() << " has a signalling NaN encoding : \n";
		std::cout << sw::universal::to_binary(f) << std::endl;
		std::cout << MaskToIeee754(
			sw::universal::ieee754_parameter<NativeReal>::snanmask,
			sw::universal::ieee754_parameter<NativeReal>::nbits,
			sw::universal::ieee754_parameter<NativeReal>::ebits) << std::endl;
	}
	else {
		std::cout << typeid(NativeReal).name() << " does not have a signalling NaN encoding\n";
	}
}

// numeric_limits' quiet NaN, and the signalling NaN where the type has one, classify as such
// through extractFields: an all-ones exponent, and the quiet bit set or clear in the fraction
template<typename Real>
int VerifyNaNEncodings(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	auto check = [&](Real v, int expected, const char* what) {
		bool sign{ false };
		uint64_t rawExponent{ 0 }, rawFraction{ 0 }, bits{ 0 };
		extractFields(v, sign, rawExponent, rawFraction, bits);
		int nan_type = classifyNaNFields<Real>(rawExponent, rawFraction);
		if (nan_type != expected) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: " << typeid(Real).name() << ' ' << what << " classifies as " << nan_type << " expected " << expected << '\n';
		}
	};
	// an operation on a NaN delivers a NaN with the quiet bit set (tested on the bit itself: MSVC's
	// classification reads quiet bit | 1 as its signalling NaN)
	auto checkQuieted = [&](Real v, const char* what) {
		bool sign{ false };
		uint64_t rawExponent{ 0 }, rawFraction{ 0 }, bits{ 0 };
		extractFields(v, sign, rawExponent, rawFraction, bits);
		constexpr uint64_t quietBit = ieee754_parameter<Real>::fmask & ieee754_parameter<Real>::qnanmask;
		if (rawExponent != ieee754_parameter<Real>::eallset || (rawFraction & quietBit) == 0) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: " << typeid(Real).name() << ' ' << what << " is not a quiet NaN\n";
		}
	};
	if constexpr (std::numeric_limits<Real>::has_quiet_NaN) {
		check(std::numeric_limits<Real>::quiet_NaN(), NAN_TYPE_QUIET, "quiet_NaN()");
		volatile Real nan = std::numeric_limits<Real>::quiet_NaN();
		checkQuieted(nan * Real(2), "quiet NaN * 2");
	}
	if constexpr (std::numeric_limits<Real>::has_signaling_NaN) {
		check(std::numeric_limits<Real>::signaling_NaN(), NAN_TYPE_SIGNALLING, "signaling_NaN()");
		volatile Real snan = std::numeric_limits<Real>::signaling_NaN();
		checkQuieted(snan * Real(2), "signalling NaN * 2");
	}
	check(Real(1.0e10), NAN_TYPE_NEITHER, "1.0e10");
	check(std::numeric_limits<Real>::infinity(), NAN_TYPE_NEITHER, "infinity()");
	return nrOfFailedTestCases;
}

// the quiet NaN of float and double IS the quiet NaN mask; the patterns MaskToIeee754 prints
int VerifyNaNMasks(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	auto check = [&](const std::string& got, const std::string& expected, const char* what) {
		if (got == expected) return;
		++nrOfFailedTestCases;
		if (reportTestCases) std::cout << "FAIL: " << what << " = " << got << " expected " << expected << '\n';
	};
	uint32_t fq = BitCast<uint32_t>(std::numeric_limits<float>::quiet_NaN());
	uint64_t dq = BitCast<uint64_t>(std::numeric_limits<double>::quiet_NaN());
	check(std::to_string(fq & 0x7FFF'FFFFu), std::to_string(ieee754_parameter<float>::qnanmask), "float quiet_NaN() bits");
	check(std::to_string(dq & 0x7FFF'FFFF'FFFF'FFFFull), std::to_string(ieee754_parameter<double>::qnanmask), "double quiet_NaN() bits");
	check(MaskToIeee754(0x7FC0'0000ull, 32, 8), "0b0.11111111.10000000000000000000000", "MaskToIeee754(float qNaN)");
	check(MaskToIeee754(0x7FF8'0000'0000'0000ull, 64, 11), "0b0.11111111111.1000000000000000000000000000000000000000000000000000", "MaskToIeee754(double qNaN)");
	check(MaskToIeee754(0x4000'0000'0000'0000ull, 80, 15), "0b0.111111111111111.1100000000000000000000000000000000000000000000000000000000000000", "MaskToIeee754(x87 qNaN)");
	return nrOfFailedTestCases;
}

// extractFields hands out the fields that rebuild the value: (1 + fraction / 2^fbits) * 2^(exponent - bias)
template<typename Real>
int VerifyFieldsRebuildValue(bool reportTestCases) {
	using namespace sw::universal;
	int nrOfFailedTestCases = 0;
	const Real values[] = { Real(1.0e10), Real(1.0), Real(-0.375), Real(3.0e-5), Real(65504.0) };
	for (Real v : values) {
		bool sign{ false };
		uint64_t rawExponent{ 0 }, rawFraction{ 0 }, bits{ 0 };
		extractFields(v, sign, rawExponent, rawFraction, bits);
		constexpr int fbits = ieee754_parameter<Real>::fbits;
		long double significand = 1.0l + std::ldexp(static_cast<long double>(rawFraction), -fbits);
		long double rebuilt = std::ldexp(significand, static_cast<int>(rawExponent) - ieee754_parameter<Real>::bias);
		if (sign) rebuilt = -rebuilt;
		if (rebuilt != static_cast<long double>(v)) {
			++nrOfFailedTestCases;
			if (reportTestCases) std::cout << "FAIL: " << typeid(Real).name() << ' ' << v << " fields rebuild " << rebuilt << '\n';
		}
	}
	return nrOfFailedTestCases;
}

void show_fe_exceptions()
{
	int n = std::fetestexcept(FE_ALL_EXCEPT);
	if (n & FE_INVALID) std::cout << "FE_INVALID is raised\n";
	else if (n == 0)    std::cout << "no exception was raised\n";
	std::feclearexcept(FE_ALL_EXCEPT);
}

template<typename Real>
void ReportFields(Real r) {
	using namespace sw::universal;
	bool sign{ false };
	uint64_t rawExponent{ 0 };
	uint64_t rawFraction{ 0 };
	uint64_t bits{ 0 };
	extractFields(r, sign, rawExponent, rawFraction, bits);
	std::cout << "sign     " << sign << '\n';
	std::cout << "exponent " << to_binary(rawExponent, ieee754_parameter<Real>::ebits) << '\n';
	std::cout << "mantissa " << to_binary(rawFraction, ieee754_parameter<Real>::fbits) << '\n';
}

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "IEEE-754 floating-point fraction visualization";
	std::string test_tag    = "fractionviz";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

	// compare bits of different real number representations
	
	float f         = 1.0e10;
	double d        = 1.0e10;
	long double ld  = 1.0e10;

	std::cout << "single precision float     : " << color_print(f) << '\n';
	std::cout << "double precision float     : " << color_print(d) << '\n';
	std::cout << "long double precision float: " << color_print(ld) << '\n';

	std::cout << "single precision float     : " << to_triple(f) << '\n';
	std::cout << "double precision float     : " << to_triple(d) << '\n';
	std::cout << "long double precision float: " << to_triple(ld) << '\n';


#if LONG_DOUBLE_SUPPORT
	ReportFields(ld);
#endif

	// special values
	f = float(nan("NaN"));
	d = nanf("NaN");
	ld = nanl("NaN");

	CheckQuietNaN<float>();
	CheckQuietNaN<double>();
	CheckQuietNaN<long double>();

	CheckSignallingNaN<float>();
	CheckSignallingNaN<double>();
	CheckSignallingNaN<long double>();

	constexpr double snan = std::numeric_limits<double>::signaling_NaN();
	std::cout << "After sNaN was obtained ";
	show_fe_exceptions();
	double qnan = snan * 2.0;
	std::cout << "After sNaN was multiplied by 2 ";
	show_fe_exceptions();
	double qnan2 = qnan * 2.0;
	std::cout << "After the quieted NaN was multiplied by 2 ";
	show_fe_exceptions();
	std::cout << "The result is " << qnan2 << '\n';

	nrOfFailedTestCases += ReportTestResult(VerifyNaNEncodings<float>(reportTestCases), test_tag, "float NaN encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyNaNEncodings<double>(reportTestCases), test_tag, "double NaN encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyNaNMasks(reportTestCases), test_tag, "NaN masks");
	nrOfFailedTestCases += ReportTestResult(VerifyFieldsRebuildValue<float>(reportTestCases), test_tag, "float fields");
	nrOfFailedTestCases += ReportTestResult(VerifyFieldsRebuildValue<double>(reportTestCases), test_tag, "double fields");
#if LONG_DOUBLE_SUPPORT
	nrOfFailedTestCases += ReportTestResult(VerifyNaNEncodings<long double>(reportTestCases), test_tag, "long double NaN encodings");
	nrOfFailedTestCases += ReportTestResult(VerifyFieldsRebuildValue<long double>(reportTestCases), test_tag, "long double fields");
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
