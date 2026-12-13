// mod_complex_mul.cpp: test suite runner for arbitrary configuration fixed-point complex multiplication
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <iomanip>
#include <random>
// According to the C++ ISO spec, paragraph 26.2/2:
//    The effect of instantiating the template complex for any type other than float, double or long double is unspecified.
#include <complex>

// Configure the fixpnt template environment
// first: enable general or specialized fixed-point configurations
#define FIXPNT_FAST_SPECIALIZATION
// second: enable/disable fixpnt arithmetic exceptions
#define FIXPNT_THROW_ARITHMETIC_EXCEPTION 1
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/fixpnt_test_suite.hpp>
#include <universal/verification/test_case.hpp>
#include <universal/internal/blockbinary/iostream.hpp>   // operator<< on blockbinary (#1334)

// generate specific test case that you can trace with the trace conditions in fixed_point.hpp
// for most bugs they are traceable with _trace_conversion and _trace_add
template<size_t nbits, size_t rbits, typename Ty>
void GenerateTestCase(Ty _a, Ty _b) {
	sw::universal::fixpnt<nbits, rbits> a, b, cref, result;
	sw::universal::blockbinary<2 * nbits> full;
	a = _a;
	b = _b;
	result = a * b;
	Ty ref = _a * _b;
	full = (long long)ref;
	cref = ref;
	std::streamsize oldPrecision = std::cout.precision();
	std::cout << std::setprecision(nbits - 2);
	std::cout << std::setw(nbits + 1) << _a << " * " << std::setw(nbits + 1) << _b << " = " << std::setw(nbits + 1) << ref << " (reference: " << to_binary(full) << ")" << std::endl;
	std::cout << std::setw(nbits + 1) << a << " * " << std::setw(nbits + 1) << b << " = " << std::setw(nbits + 1) << result << " (reference: " << cref << ")   " ;
	std::cout << (cref == result ? "PASS" : "FAIL") << std::endl;
	std::cout << to_binary(a) << " * " << to_binary(b) << " = " << to_binary(result) << " (reference: " << to_binary(cref) << ")   ";

	std::cout << std::endl << std::endl << std::dec << std::setprecision(oldPrecision);
}

// The reference for std::complex<fixpnt<nbits, rbits, Modulo>> multiplication. std::complex<T>
// computes (ar*br - ai*bi, ar*bi + ai*br) with T's own operators, so each of the four products is
// rounded to the fixpnt, and the sums wrap. The oracle works on the raw two's complement
// encodings: an exact integer product, rounded to nearest even at rbits, wrapped to nbits.
// A complex<double> reference rounds the exact result ONCE, which is a different function: the
// products round down where their sum rounds up, so it failed 25 cases in every format (#2207).
namespace modulo_oracle {
	template<unsigned nbits>
	long long wrap(long long v) {
		unsigned long long u = static_cast<unsigned long long>(v) & ((1ull << nbits) - 1ull);
		long long r = static_cast<long long>(u);
		if (r & (1ll << (nbits - 1))) r -= (1ll << nbits);
		return r;
	}
	template<unsigned nbits, unsigned rbits>
	long long mul(long long a, long long b) {
		long long p = a * b;
		if constexpr (rbits > 0) {
			constexpr long long d = 1ll << rbits;
			long long q = (p >= 0) ? p / d : -((-p + d - 1) / d);   // floor
			long long rem = p - q * d;
			if (rem > d / 2 || (rem == d / 2 && (q & 1))) ++q;     // to nearest, ties to even
			p = q;
		}
		return wrap<nbits>(p);
	}
	template<typename FixedPoint>
	long long raw(const FixedPoint& x) {
		unsigned long long u = 0;
		for (unsigned k = 0; k < FixedPoint::nbits; ++k) if (x.test(k)) u |= (1ull << k);
		return wrap<FixedPoint::nbits>(static_cast<long long>(u));
	}
}

// complex multiplication for an fixpnt<nbits,rbits> configuration against the Modulo oracle: every
// operand tuple when nrRandoms is 0, 2^(4*nbits) products, else nrRandoms random tuples. Past 6 bits
// the full sweep is 2^32 products and more, so the larger formats sample (#2207).
template<unsigned nbits, unsigned rbits, bool arithmetic, typename BlockType>
int VerifyComplexMultiplication(bool reportTestCases, unsigned long long nrRandoms = 0) {
	using namespace sw::universal;
	using FixedPoint = fixpnt<nbits, rbits, arithmetic, BlockType>;
	static_assert(arithmetic == Modulo, "the oracle wraps: it models Modulo arithmetic");
	constexpr unsigned long long NR_VALUES = (1ull << nbits);
	int nrOfFailedTests = 0;
	auto check = [&](unsigned long long i, unsigned long long j, unsigned long long k, unsigned long long l) {
		FixedPoint ar, ai, br, bi;
		ar.setbits(i);
		ai.setbits(j);
		br.setbits(k);
		bi.setbits(l);
		const std::complex<FixedPoint> a(ar, ai), b(br, bi);
		const std::complex<FixedPoint> result = a * b;
		const long long rar = modulo_oracle::raw(ar), rai = modulo_oracle::raw(ai);
		const long long rbr = modulo_oracle::raw(br), rbi = modulo_oracle::raw(bi);
		const long long re = modulo_oracle::wrap<nbits>(modulo_oracle::mul<nbits, rbits>(rar, rbr) - modulo_oracle::mul<nbits, rbits>(rai, rbi));
		const long long im = modulo_oracle::wrap<nbits>(modulo_oracle::mul<nbits, rbits>(rar, rbi) + modulo_oracle::mul<nbits, rbits>(rai, rbr));
		if (modulo_oracle::raw(result.real()) != re || modulo_oracle::raw(result.imag()) != im) {
			++nrOfFailedTests;
			if (reportTestCases && nrOfFailedTests < 25) {
				FixedPoint cr, ci;
				cr.setbits(static_cast<unsigned long long>(re));
				ci.setbits(static_cast<unsigned long long>(im));
				ReportBinaryArithmeticError("FAIL", "*", a, b, result, std::complex<FixedPoint>(cr, ci));
			}
		}
	};
	if (nrRandoms == 0) {
		for (unsigned long long i = 0; i < NR_VALUES; ++i)
			for (unsigned long long j = 0; j < NR_VALUES; ++j)
				for (unsigned long long k = 0; k < NR_VALUES; ++k)
					for (unsigned long long l = 0; l < NR_VALUES; ++l)
						check(i, j, k, l);
	}
	else {
		std::mt19937_64 rng(nbits * 64ull + rbits);
		for (unsigned long long n = 0; n < nrRandoms; ++n) {
			check(rng() % NR_VALUES, rng() % NR_VALUES, rng() % NR_VALUES, rng() % NR_VALUES);
		}
	}
	return nrOfFailedTests;
}

template<typename FixedPoint, typename Real>
void complex_mul(Real far, Real fai, Real fbr, Real fbi) {

	std::complex<float> fa, fb, fc;
	fa = std::complex<float>(far, fai);
	fb = std::complex<float>(fbr, fbi);
	fc = fa * fb;
	std::cout << "complex<float>   : " << fc << '\n';
	FixedPoint cr, ci;
	cr = fc.real();
	ci = fc.imag();
	std::cout << "fixpnt converted : (" << cr << ", " << ci << ")\n";

	// manual complex multiply
	FixedPoint ar{ far }, ai{ fai }, br{ fbr }, bi{ fbi };
	std::cout << "a = (" << ar << ", " << ai << ")\n";
	std::cout << "b = (" << br << ", " << bi << ")\n";
	FixedPoint r1 = ar * br;
	FixedPoint r2 = ai * bi;
	std::cout << "cr : " << r1 << " + " << r2 << '\n';
	FixedPoint i1 = ar * bi;
	FixedPoint i2 = ai * br;
	std::cout << "ci : " << i1 << " + " << i2 << '\n';
	cr = r1 + r2;
	ci = i1 + i2;
	std::complex<FixedPoint> a, b, c;
	c = std::complex<FixedPoint>(cr, ci);
	std::cout << "manual complex<fixpnt> : " << c << '\n';
	a = std::complex<FixedPoint>(ar, ai);
	b = std::complex<FixedPoint>(br, bi);
	c = a * b;
	std::cout << "complex<fixpnt>        : " << c << '\n';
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
#define HARDWARE_ACCELERATION 0

int main()
try {
	using namespace sw::universal;

	std::string test_suite  = "fixed-point complex modulo multiplication validation";
	std::string test_tag    = "complex modulo multiplication";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	{
		blockbinary<8> a, b;
		a.setbits(0x02);
		b.setbits(0x80);
		blockbinary<16> c;
		c = urmul2(a, b);
		std::cout << a << " * " << b << " = " << c << " : " << (long long)c << '\n';
		c = urmul2(b, a);
		std::cout << b << " * " << a << " = " << c << " : " << (long long)c << '\n';
	}

	{
		using FixedPoint = fixpnt<4, 2, Modulo, uint8_t>;
		FixedPoint ar, ai, br, bi;
		std::complex<FixedPoint> a, b, c;

		ar = 0.25, ai = 0.25, br = 0.25, bi = 0.5;
		// (0.25 + 0.25i) * (0.25 + 0.5i) =
		a = std::complex<FixedPoint>(ar, ai);
		b = std::complex<FixedPoint>(br, bi);
		c = a * b;
		std::cout << c << '\n';
		ReportValue(c, "product");

		float far, fai, fbr, fbi;
		far = 0.25f;
		fai = 0.25f;
		fbr = 0.25f;
		fbi = 0.5f;
		complex_mul<FixedPoint>(far, fai, fbr, fbi);

		// a complex<double> reference rounds the exact product once, but complex<fixpnt> rounds each
		// of the four products: here each term rounds down where the sum would have rounded up.
		// VerifyComplexMultiplication models the four roundings (#2207).
	}

#undef FULL_SET
#ifdef FULL_SET
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<4, 0, Modulo, uint8_t>(true), "fixpnt<4,0,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<4, 1, Modulo, uint8_t>(true), "fixpnt<4,1,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<4, 2, Modulo, uint8_t>(true), "fixpnt<4,2,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<4, 3, Modulo, uint8_t>(true), "fixpnt<4,3,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<4, 4, Modulo, uint8_t>(true), "fixpnt<4,4,Modulo,uint8_t>", test_tag);
#endif

#ifdef STRESS_TESTING
	// for an 8-bit fixpnt, the full state space of complex binary operators is 256^4 = 2^32 = 4billion
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<8, 1, Modulo, uint8_t>(reportTestCases, 1ull << 20), "fixpnt<8,1,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<8, 4, Modulo, uint8_t>(reportTestCases, 1ull << 20), "fixpnt<8,4,Modulo,uint8_t>", test_tag);
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 4, 0, Modulo, uint8_t>(reportTestCases), "fixpnt< 4, 0, Modulo, uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 4, 1, Modulo, uint8_t>(reportTestCases), "fixpnt< 4, 1, Modulo, uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 4, 2, Modulo, uint8_t>(reportTestCases), "fixpnt< 4, 2, Modulo, uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 4, 3, Modulo, uint8_t>(reportTestCases), "fixpnt< 4, 3, Modulo, uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 4, 4, Modulo, uint8_t>(reportTestCases), "fixpnt< 4, 4, Modulo, uint8_t>", test_tag);

	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 5, 2, Modulo, uint8_t>(reportTestCases), "fixpnt< 5, 2, Modulo, uint8_t>", test_tag);
#endif

#if REGRESSION_LEVEL_2
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 6, 0, Modulo, uint8_t>(reportTestCases), "fixpnt< 6, 0,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 6, 1, Modulo, uint8_t>(reportTestCases), "fixpnt< 6, 1,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 6, 2, Modulo, uint8_t>(reportTestCases), "fixpnt< 6, 2,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 6, 3, Modulo, uint8_t>(reportTestCases), "fixpnt< 6, 3,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 6, 4, Modulo, uint8_t>(reportTestCases), "fixpnt< 6, 4,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 6, 5, Modulo, uint8_t>(reportTestCases), "fixpnt< 6, 5,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 6, 6, Modulo, uint8_t>(reportTestCases), "fixpnt< 6, 6,Modulo,uint8_t>", test_tag);
#endif

#if REGRESSION_LEVEL_3
	// sampled: the full sweep of an 8-bit format is 2^32 products, of a 10-bit one 2^40
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 0, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 0,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 1, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 1,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 2, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 2,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 3, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 3,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 4, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 4,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 5, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 5,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 6, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 6,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 7, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 7,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication< 8, 8, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt< 8, 8,Modulo,uint8_t>", test_tag);

//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<10, 0, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt<10, 0,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<10, 4, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt<10, 4,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<10, 7, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt<10, 7,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<10, 8, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt<10, 8,Modulo,uint8_t>", test_tag);
//	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<10, 9, Modulo, uint8_t>(reportTestCases, 1ull << 22), "fixpnt<10, 9,Modulo,uint8_t>", test_tag);
#endif

#if REGRESSION_LEVEL_4
	// sampled: the full sweep of a 12-bit format is 2^48 products
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<12, 0, Modulo, uint8_t>(reportTestCases, 1ull << 24), "fixpnt<12, 0,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<12, 4, Modulo, uint8_t>(reportTestCases, 1ull << 24), "fixpnt<12, 4,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<12, 7, Modulo, uint8_t>(reportTestCases, 1ull << 24), "fixpnt<12, 7,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<12, 8, Modulo, uint8_t>(reportTestCases, 1ull << 24), "fixpnt<12, 8,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<12, 9, Modulo, uint8_t>(reportTestCases, 1ull << 24), "fixpnt<12, 9,Modulo,uint8_t>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyComplexMultiplication<12,12, Modulo, uint8_t>(reportTestCases, 1ull << 24), "fixpnt<12,12,Modulo,uint8_t>", test_tag);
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
catch (const sw::universal::fixpnt_internal_exception& err) {
	std::cerr << "Uncaught fixpnt internal exception: " << err.what() << std::endl;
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
