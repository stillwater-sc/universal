// shifts.cpp: fixpnt << and >>, in both arithmetic modes
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// x << n is x * 2^n (ISO/IEC TR 18037): Saturate clamps a result past the range, as * does, and
// Modulo keeps the low nbits, which is the raw shift; x >> n is the arithmetic shift, floor(x / 2^n)
// (#2369). Saturate << wrapped: in fixpnt<8,4,Saturate>, 4 << 1 gave -8 while 4 * 2 gives 7.9375. A
// count of INT_MIN was negated, which overflowed, and the two shifts called each other until the
// stack ran out.
//
// The reference is independent of the shift: x * 2^n exactly, in a fixpnt wide enough to hold it,
// clamped or wrapped by the size adapter; floor(x / 2^n) in a fixpnt with n more fraction bits,
// truncated toward minus infinity bit by bit.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <climits>
#include <cstdint>

#define FIXPNT_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	// x * 2^n for 0 <= n < nbits: the raw value moved up by n bits in a fixpnt twice as wide, where it
	// is exact, then clamped (Saturate) or reduced to its low nbits (Modulo) by the size adapter
	template<typename T>
	T reference_shl(const T& x, int n) {
		constexpr unsigned nbits = T::nbits, rbits = T::rbits;
		using W = fixpnt<2 * nbits + 2, rbits, T::arithmetic, typename T::BlockType>;
		W w;
		w = x;                                  // exact, sign-extended
		W r(0);
		for (unsigned i = 0; i + static_cast<unsigned>(n) < 2 * nbits + 2; ++i) {
			r.setbit(i + static_cast<unsigned>(n), w.at(i));
		}
		T t;
		t = r;
		return t;
	}

	// floor(x / 2^n) for n >= 0: the bits above position n, sign-extended
	template<typename T>
	T reference_shr(const T& x, int n) {
		constexpr unsigned nbits = T::nbits;
		T r(0);
		for (unsigned i = 0; i < nbits; ++i) {
			const unsigned src = i + static_cast<unsigned>(n);
			r.setbit(i, src < nbits ? x.at(src) : x.at(nbits - 1));
		}
		return r;
	}

	template<typename T>
	int VerifyShifts(bool reportTestCases) {
		constexpr unsigned nbits = T::nbits;
		int fails = 0;
		for (unsigned i = 0; i < (1u << nbits); ++i) {
			T x;
			x.setbits(i);
			for (int n = 0; n <= static_cast<int>(nbits) + 1; ++n) {
				const T expl = (n < static_cast<int>(nbits)) ? reference_shl(x, n)
				             : (x.iszero() ? T(0) : (T::arithmetic == Saturate ? (x.isneg() ? T(SpecificValue::maxneg) : T(SpecificValue::maxpos)) : T(0)));
				const T expr = reference_shr(x, n);
				T a = x; a <<= n;
				T b = x; b >>= n;
				// a negative count shifts the other way
				T c = x; c >>= -n;
				T d = x; d <<= -n;
				if (!(a == expl) || !(x << n == expl) || !(c == expl)) {
					++fails;
					if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << ' ' << x << " << " << n << " = " << a << ", expected " << expl << '\n';
				}
				if (!(b == expr) || !(x >> n == expr) || !(d == expr)) {
					++fails;
					if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << ' ' << x << " >> " << n << " = " << b << ", expected " << expr << '\n';
				}
			}
			// INT_MIN and INT_MAX counts: every bit leaves
			const T up = x.iszero() ? T(0) : (T::arithmetic == Saturate ? (x.isneg() ? T(SpecificValue::maxneg) : T(SpecificValue::maxpos)) : T(0));
			const T down = reference_shr(x, static_cast<int>(nbits));
			T p = x; p <<= INT_MAX;
			T q = x; q >>= INT_MIN;
			T r = x; r >>= INT_MAX;
			T s = x; s <<= INT_MIN;
			if (!(p == up) || !(q == up) || !(r == down) || !(s == down)) {
				++fails;
				if (reportTestCases) std::cerr << "FAIL " << type_tag(x) << ' ' << x << " shifted by INT_MAX/INT_MIN: " << p << ' ' << q << ' ' << r << ' ' << s << '\n';
			}
		}
		return fails;
	}

	// blockbinary shifts by INT_MIN, below fixpnt
	int VerifyBlockbinaryIntMin(bool reportTestCases) {
		int fails = 0;
		blockbinary<12, uint8_t, BinaryNumberType::Signed> a(-5), b(-5), c(5), d(5);
		a <<= INT_MIN;   // a right shift past every bit: the sign
		b >>= INT_MIN;   // a left shift past every bit: 0
		c <<= INT_MIN;
		d >>= INT_MIN;
		if (!(a == blockbinary<12, uint8_t, BinaryNumberType::Signed>(-1))) ++fails;
		if (!b.iszero()) ++fails;
		if (!c.iszero()) ++fails;
		if (!d.iszero()) ++fails;
		if (fails && reportTestCases) std::cerr << "FAIL blockbinary<12> shift by INT_MIN: " << fails << " of 4 results wrong\n";
		return fails;
	}

	int VerifySweepCases(bool reportTestCases) {
		int fails = 0;
		using S = fixpnt<8, 4, Saturate, uint8_t>;
		if (!((S(4) << 1) == S(4) * 2)) ++fails;            // 7.9375, it was -8
		if (!((S(-5) << 1) == S(SpecificValue::maxneg))) ++fails;   // -8, it was 6
		if (fails && reportTestCases) std::cerr << "FAIL Saturate 4 << 1 or -5 << 1\n";
		return fails;
	}

}} // namespace sw::universal

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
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

	std::string test_suite  = "fixpnt shifts";
	std::string test_tag    = "<< >>";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += VerifySweepCases(true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySweepCases(reportTestCases), "fixpnt<8,4,Saturate>", "sweep cases (#2369)");
	nrOfFailedTestCases += ReportTestResult(VerifyBlockbinaryIntMin(reportTestCases), "blockbinary<12>", "shift by INT_MIN");
	nrOfFailedTestCases += ReportTestResult(VerifyShifts<fixpnt<8, 4, Saturate, uint8_t>>(reportTestCases), "fixpnt<8,4,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyShifts<fixpnt<8, 4, Modulo,   uint8_t>>(reportTestCases), "fixpnt<8,4,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyShifts<fixpnt<6, 0, Saturate, uint8_t>>(reportTestCases), "fixpnt<6,0,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyShifts<fixpnt<6, 6, Saturate, uint8_t>>(reportTestCases), "fixpnt<6,6,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyShifts<fixpnt<10, 5, Saturate, uint8_t>>(reportTestCases), "fixpnt<10,5,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyShifts<fixpnt<10, 5, Modulo,  uint16_t>>(reportTestCases), "fixpnt<10,5,Modulo,uint16_t>", test_tag);
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyShifts<fixpnt<12, 6, Saturate, uint8_t>>(reportTestCases), "fixpnt<12,6,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyShifts<fixpnt<12, 6, Modulo,   uint8_t>>(reportTestCases), "fixpnt<12,6,Modulo>", test_tag);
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
	std::cerr << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::fixpnt_arithmetic_exception& err) {
	std::cerr << "Uncaught fixpnt arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Uncaught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
