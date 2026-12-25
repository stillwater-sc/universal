#pragma once
// lns_math_test_suite.hpp : test suite runners for math library functions
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
//
// This file is art of the universal numbers project, which is released under an MIT Open Source license.
#include <vector>
#include <iostream>
#include <typeinfo>
#include <random>
#include <limits>

// mathematical function definitions and implementations
#include <universal/number/lns/mathlib.hpp>
#include <universal/verification/test_status.hpp>
#include <universal/verification/test_reporters.hpp>
#include <universal/verification/lns_rounding_oracle.hpp>   // the exact reference of exp and exp2 (#2128)

namespace sw { namespace universal {

/////////////////////////////// VALIDATION TEST SUITES ////////////////////////////////

////////////////////////////////////  MATHEMATICAL FUNCTIONS  //////////////////////////////////////////

// The reference of a unary function: f evaluated in efloat and rounded once by the lns rule
// (lns_math::evaluate, the engine of the layouts past double). The reference lns(std::f(double(a)))
// computed what the libm path of a layout that fits a double computes, so it could not catch that
// path's errors: log near 1, or misrounding near the cap (#2204). The special values follow the
// function's own definition; the periodic functions widen the precision with the argument.
template<typename TestType, typename Wide>
TestType lnsMathReference(const TestType& a, Wide&& wf, bool periodic = false) {
	if (a.isnan()) return a;
	unsigned start = 2u * TestType::rbits + 96u;
	if (periodic && !a.iszero()) {
		const int64_t sc = lns_math::argumentScale(a);
		if (sc > 0) {
			const int64_t need = sc + int64_t(start);
			if (need + 64 > int64_t(lns_rounding::zivCap)) { TestType r; r.setnan(); return r; }
			start = static_cast<unsigned>(need);
		}
	}
	return lns_math::evaluate<TestType>([&](unsigned W) { return wf(lns_math::valueOf(a, W)); }, start);
}

// enumerate all NATURAL LOGARITHM cases for an lns configuration
template<typename TestType>
int VerifyLog(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::log(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return log(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "log", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "log", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all BINARY LOGARITHM cases for an lns configuration
template<typename TestType>
int VerifyLog2(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::log2(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return log2(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "log2", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "log2", a, result, ref);
		}
	}
	return nrOfFailedTests;
}


// enumerate all DECIMAL LOGARITHM cases for an lns configuration
template<typename TestType>
int VerifyLog10(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::log10(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return log10(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "log10", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "log10", a, result, ref);
		}
	}
	return nrOfFailedTests;
}


// enumerate all base-e exponent cases for an lns configuration
template<typename TestType>
int VerifyExp(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;
	const unsigned long long undecidedBefore = exact_rounding<TestType>::undecided();
	const unsigned long long unreferencedBefore = exact_rounding<TestType>::unreferenced();

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::exp(a);
		// the reference: exp(a) rounded once by the lns rule (lns_rounding_oracle.hpp). The double
		// reference lns(std::exp(double(a))) rounds twice and breaks exact ties by noise (#2128).
		// no reference (undecided or unreachable): counted by the oracle and reported after the loop
		if (!exact_rounding<TestType>::function('e', a, ref)) continue;
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			// against the exact reference every mismatch counts, also where double underflows;
			// only two NaNs agree
			if (result.isnan() && ref.isnan()) {
				static bool firstSofteningNanEvent = true;
				if (firstSofteningNanEvent && reportTestCases) {
					std::cerr << "filtering snan to nan softening\n";
					firstSofteningNanEvent = false;
				}
			}
			else {
				nrOfFailedTests++;
				if (reportTestCases)	ReportOneInputFunctionError("FAIL", "exp", a, result, ref);
			}
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "exp", a, result, ref);
		}
	}
	// inputs the exact reference left undecided or could not reach: neither pass nor fail, reported
	const unsigned long long undecided = exact_rounding<TestType>::undecided() - undecidedBefore;
	const unsigned long long unreferenced = exact_rounding<TestType>::unreferenced() - unreferencedBefore;
	if (undecided > 0) std::cerr << undecided << " input(s) undecided at the exact reference's precision cap: neither pass nor fail\n";
	if (unreferenced > 0) std::cerr << unreferenced << " input(s) the exact reference cannot reach: neither pass nor fail\n";
	return nrOfFailedTests;
}

// enumerate all base-2 exponent cases for an lns configuration
template<typename TestType>
int VerifyExp2(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;
	const unsigned long long undecidedBefore = exact_rounding<TestType>::undecided();
	const unsigned long long unreferencedBefore = exact_rounding<TestType>::unreferenced();

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::exp2(a);
		// the reference: exp2(a) rounded once by the lns rule; lns(std::exp2(double(a))) broke the exact
		// ties exp2(+-2^-(rbits+1)), z = +-1/2, by the noise in double's log2 (#2128)
		// no reference (undecided or unreachable): counted by the oracle and reported after the loop
		if (!exact_rounding<TestType>::function('2', a, ref)) continue;
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			// against the exact reference every mismatch counts, also where double underflows;
			// only two NaNs agree
			if (result.isnan() && ref.isnan()) {
				static bool firstSofteningNanEvent = true;
				if (firstSofteningNanEvent && reportTestCases) {
					std::cerr << "filtering snan to nan softening\n";
					firstSofteningNanEvent = false;
				}
			}
			else {
				nrOfFailedTests++;
				if (reportTestCases)	ReportOneInputFunctionError("FAIL", "exp2", a, result, ref);
			}
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "exp2", a, result, ref);
		}
	}
	// inputs the exact reference left undecided or could not reach: neither pass nor fail, reported
	const unsigned long long undecided = exact_rounding<TestType>::undecided() - undecidedBefore;
	const unsigned long long unreferenced = exact_rounding<TestType>::unreferenced() - unreferencedBefore;
	if (undecided > 0) std::cerr << undecided << " input(s) undecided at the exact reference's precision cap: neither pass nor fail\n";
	if (unreferenced > 0) std::cerr << unreferenced << " input(s) the exact reference cannot reach: neither pass nor fail\n";
	return nrOfFailedTests;
}

// enumerate all power method cases for an lns configuration
template<typename TestType>
int VerifyPowerFunction(bool reportTestCases, unsigned int maxSamples = 10000) {
	constexpr unsigned nbits = TestType::nbits; 
	constexpr unsigned NR_TEST_CASES = (unsigned(1) << nbits);
	int nrOfFailedTests = 0;
	TestType a, b, result, ref;

	uint32_t testNr = 0;
	for (unsigned i = 0; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		double da = double(a);
		for (unsigned j = 0; j < NR_TEST_CASES; ++j) {
			b.setbits(j);
			double db = double(b);
#if LNS_THROW_ARITHMETIC_EXCEPTION
			try {
				result = pow(a, b);
			}
			catch (const lns_arithmetic_exception& err) {
				if (a.isnan()) {
					if (reportTestCases) std::cerr << "Correctly caught arithmetic exception: " << err.what() << std::endl;
				}
				else {
					throw err;
				}
			}
#else
			result = pow(a, b);
#endif
			ref = std::pow(da, db);
			// two cases where double(b) misleads the reference, decided from b's exact exponent kb (#2310):
			// |b| = 2^(kb 2^-rbits) is an integer only when kb is a nonnegative multiple of 2^rbits, so a
			// negative a with any other b has no real power, NaN, even where double(b) rounds to an
			// integer (past 2^53); and b = 2^m can put the result's exponent field z = k b on a
			// half-integer, an exact tie, which through double rounds by libm's noise and pow to even
			if (!a.iszero() && !a.isnan() && !b.iszero() && !b.isnan()) {
				int64_t ka = 0, kb = 0;
				constexpr int64_t unit = int64_t(1) << TestType::rbits;
				if (lns_rounding::exponentInt64(a, ka) && lns_rounding::exponentInt64(b, kb)) {
					const bool powerOfTwo = (kb % unit == 0);
					if (a.sign() && !(powerOfTwo && kb >= 0)) ref.setnan();
					else if (!a.sign() && powerOfTwo) {
						const double z = std::ldexp(static_cast<double>(b.sign() ? -ka : ka), static_cast<int>(kb / unit));
						const double fl = std::floor(z);
						if (z - fl == 0.5) lns_rounding::encodeInt(static_cast<int64_t>(std::fmod(fl, 2.0) == 0.0 ? fl : fl + 1.0), false, ref);
					}
				}
			}
			if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
				if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
				nrOfFailedTests++;
				if (reportTestCases)	ReportTwoInputFunctionError("FAIL", "pow", a, b, result, ref);
			}
			else {
				//if (reportTestCases) ReportTwoInputFunctionSuccess("aSS", "pow", a, b, result, ref);
			}
			++testNr;
			if (testNr > maxSamples) {
				std::cerr << "VerifyPower has been truncated\n";
				i = j = NR_TEST_CASES;
			}
		}
	}

	return nrOfFailedTests;
}

// enumerate all trigonometric sine cases for an lns configuration
template<typename TestType>
int VerifySine(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::sin(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return sin(v); }, true);
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "sin", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "sin", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric cosine cases for an lns configuration
template<typename TestType>
int VerifyCosine(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::cos(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return cos(v); }, true);
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "cos", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "cos", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric tangent cases for an lns configuration
template<typename TestType>
int VerifyTangent(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::tan(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return tan(v); }, true);
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "tan", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "tan", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric cotangent cases for an lns configuration
template<typename TestType>
int VerifyAtan(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::atan(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return atan(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "atan", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "atan", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric sec cases for an lns configuration
template<typename TestType>
int VerifyAsin(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::asin(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return asin(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "asin", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "asin", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric cosec cases for an lns configuration
template<typename TestType>
int VerifyAcos(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::acos(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return acos(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "acos", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "acos", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic sine cases for an lns configuration
template<typename TestType>
int VerifySinh(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::sinh(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return sinh(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "sinh", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "sinh", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic cosine cases for an lns configuration
template<typename TestType>
int VerifyCosh(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::cosh(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return cosh(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "cosh", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "cosh", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic tangent cases for an lns configuration
template<typename TestType>
int VerifyTanh(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::tanh(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return tanh(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "tanh", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "tanh", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic cotangent cases for an lns configuration
template<typename TestType>
int VerifyAtanh(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::atanh(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return atanh(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "atanh", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "atanh", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic sec cases for an lns configuration
template<typename TestType>
int VerifyAsinh(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::asinh(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return asinh(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "asinh", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "asinh", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic cosec cases for an lns configuration
template<typename TestType>
int VerifyAcosh(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		result = sw::universal::acosh(a);
		// generate reference
		ref = lnsMathReference(a, [](const lns_math::E& v) { return acosh(v); });
		if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
			if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
			nrOfFailedTests++;
			if (reportTestCases)	ReportOneInputFunctionError("FAIL", "acosh", a, result, ref);
		}
		else {
			//if (reportTestCases) ReportOneInputFunctionSuccess("aSS", "acosh", a, result, ref);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hypotenuse cases for an lns configuration
template<typename TestType>
int VerifyHypot(bool reportTestCases) {
	constexpr unsigned nbits = TestType::nbits;
	constexpr unsigned NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, b, result, ref;

	for (unsigned i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		double da = double(a);
		for (unsigned j = 1; j < NR_TEST_CASES; ++j) {
			b.setbits(j);
			result = sw::universal::hypot(a, b);
			// generate reference
			double db = double(b);
			ref = std::hypot(da, db);
			if (result != ref && !(result.isnan() && ref.isnan())) {   // NaN != NaN: a NaN reference matches a NaN result
				if (result.isnan() && ref.isnan()) return 0; // (s)nan != (s)nan, so the regular equivalance test fails
				nrOfFailedTests++;
				if (reportTestCases)	ReportTwoInputFunctionError("FAIL", "hypot", a, b, result, ref);
			}
			else {
				//if (reportTestCases) ReportTwoInputFunctionSuccess("PASS", "hypot", a, b, result, ref);
			}
		}
	}
	return nrOfFailedTests;
}

}} // namespace sw::universal

