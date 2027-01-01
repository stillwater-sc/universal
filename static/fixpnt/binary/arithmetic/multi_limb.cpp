// multi_limb.cpp: fixpnt + - * / over several limbs, for every block type, at regression level 1
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// At level 1 the exhaustive arithmetic tests cover only single-limb uint8_t configurations of 4 to 8
// bits (#2369): the limb carry in +=, the nbits + 1 Saturate widening and the multi-limb multiply
// were reached only at level 2 and up, and Modulo never with uint32_t or uint64_t limbs. This test
// runs random and edge operands through formats of 2 to 17 limbs in every block type, and checks
// each result against an exact reference: the operands in a fixpnt wide enough for the exact sum and
// product (and for the quotient to 96 bits past the target's lsb), the operation there, and one
// rounding by the size adapter, which clamps (Saturate) or wraps (Modulo). The block types must also
// agree bit for bit.
#include <universal/utility/directives.hpp>
#include <iostream>
#include <cstdint>
#include <random>
#include <vector>

#define FIXPNT_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/verification/test_suite.hpp>

namespace sw { namespace universal {

	template<typename T, char op>
	T reference(const T& a, const T& b) {
		constexpr unsigned nbits = T::nbits, rbits = T::rbits;
		// + - *: 2 rbits fraction bits and 2 (nbits - rbits) + 2 integer bits hold the exact result;
		// /: rbits + 96 fraction bits past the target's lsb, and the integer bits of a / minpos
		constexpr unsigned wr = (op == '/') ? rbits + rbits + 96u : 2u * rbits;
		constexpr unsigned wn = (op == '/') ? nbits + rbits + wr + 2u : 2u * nbits + 2u;
		using W = fixpnt<wn, wr, T::arithmetic, typename T::BlockType>;
		W wa, wb;
		wa = a;
		wb = b;
		W w;
		if constexpr (op == '+') w = wa + wb;
		else if constexpr (op == '-') w = wa - wb;
		else if constexpr (op == '*') w = wa * wb;
		else w = wa / wb;
		T t;
		t = w;
		return t;
	}

	template<typename T>
	std::vector<T> Operands(unsigned samples) {
		std::vector<T> v;
		v.push_back(T(0));
		v.push_back(T(SpecificValue::maxpos));
		v.push_back(T(SpecificValue::maxneg));
		v.push_back(T(SpecificValue::minpos));
		v.push_back(T(SpecificValue::minneg));
		T ones;   // all ones in the low limbs: the longest carry chains
		ones.setzero();
		for (unsigned i = 0; i + 1 < T::nbits; ++i) ones.setbit(i);
		v.push_back(ones);
		T half = ones;
		half.setbit(T::nbits / 2, false);
		v.push_back(half);
		v.push_back(T(1));
		v.push_back(T(-1));
		std::mt19937_64 rng(0x2369u + T::nbits);
		for (unsigned i = 0; i < samples; ++i) {
			T x;
			x.setzero();
			const unsigned top = 1u + static_cast<unsigned>(rng() % T::nbits);   // magnitudes of every size
			for (unsigned k = 0; k < top; ++k) x.setbit(k, (rng() & 1u) != 0);
			if (rng() & 1u) x = -x;
			v.push_back(x);
		}
		return v;
	}

	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt, char op>
	int VerifyOp(const std::vector<fixpnt<nbits, rbits, arithmetic, uint8_t>>& ops8, bool reportTestCases) {
		using T = fixpnt<nbits, rbits, arithmetic, bt>;
		using T8 = fixpnt<nbits, rbits, arithmetic, uint8_t>;
		int fails = 0;
		for (const T8& a8 : ops8) {
			for (const T8& b8 : ops8) {
				if (op == '/' && b8.iszero()) continue;
				T a(0), b(0);   // zero first: the copy sets only the nbits, not the top limb's unused bits
				for (unsigned i = 0; i < nbits; ++i) { a.setbit(i, a8.at(i)); b.setbit(i, b8.at(i)); }
				T c;
				if constexpr (op == '+') c = a + b;
				else if constexpr (op == '-') c = a - b;
				else if constexpr (op == '*') c = a * b;
				else c = a / b;
				const T ref = reference<T, op>(a, b);
				if (!(c == ref)) {
					++fails;
					if (reportTestCases) std::cerr << "FAIL " << type_tag(c) << ' ' << to_binary(a) << ' ' << op << ' ' << to_binary(b) << " = " << to_binary(c) << ", expected " << to_binary(ref) << '\n';
					if (fails > 10) return fails;
				}
			}
		}
		return fails;
	}

	template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
	int VerifyMultiLimb(bool reportTestCases, unsigned samples) {
		const auto ops = Operands<fixpnt<nbits, rbits, arithmetic, uint8_t>>(samples);
		int fails = 0;
		fails += VerifyOp<nbits, rbits, arithmetic, bt, '+'>(ops, reportTestCases);
		fails += VerifyOp<nbits, rbits, arithmetic, bt, '-'>(ops, reportTestCases);
		fails += VerifyOp<nbits, rbits, arithmetic, bt, '*'>(ops, reportTestCases);
		fails += VerifyOp<nbits, rbits, arithmetic, bt, '/'>(ops, reportTestCases);
		return fails;
	}

	template<unsigned nbits, unsigned rbits, bool arithmetic>
	int VerifyAllBlockTypes(bool reportTestCases, unsigned samples) {
		int fails = 0;
		fails += VerifyMultiLimb<nbits, rbits, arithmetic, uint8_t >(reportTestCases, samples);
		fails += VerifyMultiLimb<nbits, rbits, arithmetic, uint16_t>(reportTestCases, samples);
		fails += VerifyMultiLimb<nbits, rbits, arithmetic, uint32_t>(reportTestCases, samples);
		fails += VerifyMultiLimb<nbits, rbits, arithmetic, uint64_t>(reportTestCases, samples);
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

	std::string test_suite  = "fixpnt multi-limb arithmetic";
	std::string test_tag    = "+ - * /";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes<64, 32, Saturate>(true, 8), "fixpnt<64,32,Saturate>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS; // ignore failures
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes< 17,  9, Saturate>(reportTestCases, 24), "fixpnt< 17, 9,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes< 17,  9, Modulo  >(reportTestCases, 24), "fixpnt< 17, 9,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes< 64, 32, Saturate>(reportTestCases, 24), "fixpnt< 64,32,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes< 64, 32, Modulo  >(reportTestCases, 24), "fixpnt< 64,32,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes<130, 65, Saturate>(reportTestCases, 16), "fixpnt<130,65,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes<130, 65, Modulo  >(reportTestCases, 16), "fixpnt<130,65,Modulo>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes<100,  0, Saturate>(reportTestCases, 16), "fixpnt<100, 0,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes<100,100, Modulo  >(reportTestCases, 16), "fixpnt<100,100,Modulo>", test_tag);
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes<256,128, Saturate>(reportTestCases, 32), "fixpnt<256,128,Saturate>", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyAllBlockTypes<256,128, Modulo  >(reportTestCases, 32), "fixpnt<256,128,Modulo>", test_tag);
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
