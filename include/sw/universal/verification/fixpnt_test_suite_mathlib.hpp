#pragma once
//  fixpnt_math_test_suite.hpp : test suite runners for math library functions
//
// Copyright (C) 2017-2021 Stillwater Supercomputing, Inc.
//
// This file is art of the universal numbers project, which is released under an MIT Open Source license.
#include <vector>
#include <iostream>
#include <typeinfo>
#include <random>
#include <limits>
#include <cmath>

// mathematical function definitions and implementations
#include <universal/number/fixpnt/mathlib.hpp>
#include <universal/number/qd/qd.hpp>   // the reference
#include <universal/verification/test_status.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

// The reference evaluates each function in qd, about 212 bits with its own algorithms: an evaluation
// other than the libm double the fixpnt functions compute through, and the same on every platform. It
// used std::f(double(a)), the implementation's own expression, so it could not fail (#2369); a long
// double libm is no reference on every platform: Ubuntu 24.04's IBM double-double powl(1.5, 3) is
// 3.375 - 3.9e-34, MinGW's powl(6.25, 1.5) is above 15.625, and Apple's x87 tanl reduces 2^60
// inexactly. The qd value is handed to the fixpnt as a double; at a midpoint of the fixpnt grid it is
// moved one ulp toward qd's tail, which decides the tie and moves no other rounding. A tail at qd's
// noise level is dropped, so an exact result stays a tie.
//
// In Modulo, a reference past the type's range is not checked: the fixpnt functions compute through
// double, whose rounding error past 2^53 is larger than the grid, so the wrapped low bits are not
// theirs to match (exp(35) is 86 modulo 256, through double 87), and a pole wraps to 0. The pow
// verifier skips those results too; the wrap is checked exactly in beyond_double.cpp.
using fixpnt_mathlib_reference_t = double;

namespace fixpnt_mathlib_ref {
	template<unsigned rbits>
	double nearest(const qd& q) {
		const double d = q[0];
		if (!std::isfinite(d)) return d;
		// a tail below qd's own error, about 2^-200, is noise: exp(2 log(1.5)) is 2.25 plus a tail, and
		// a result such as pow(1.5, 2) or pow(6.25, 1.5) is an exact tie of the fixpnt grid
		if (std::fabs(q[1]) <= std::ldexp(std::fabs(d), -160)) return d;
		// only a midpoint of the grid, d 2^(rbits+1) an odd integer, is moved (CodeRabbit on #2372)
		const double m = std::ldexp(d, static_cast<int>(rbits) + 1);
		if (!(std::fabs(m) < 0x1p52) || std::trunc(m) != m || std::fmod(m, 2.0) == 0.0) return d;
		return std::nextafter(d, q[1] > 0.0 ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity());
	}
#define FIXPNT_MATHLIB_REF(f) template<unsigned rbits> double f(double a) { return nearest<rbits>(sw::universal::f(qd(a))); }
	FIXPNT_MATHLIB_REF(log)   FIXPNT_MATHLIB_REF(log2)  FIXPNT_MATHLIB_REF(log10)
	FIXPNT_MATHLIB_REF(exp)   FIXPNT_MATHLIB_REF(exp2)
	FIXPNT_MATHLIB_REF(sin)   FIXPNT_MATHLIB_REF(cos)   FIXPNT_MATHLIB_REF(tan)
	FIXPNT_MATHLIB_REF(asin)  FIXPNT_MATHLIB_REF(acos)  FIXPNT_MATHLIB_REF(atan)
	FIXPNT_MATHLIB_REF(sinh)  FIXPNT_MATHLIB_REF(cosh)  FIXPNT_MATHLIB_REF(tanh)
	FIXPNT_MATHLIB_REF(asinh) FIXPNT_MATHLIB_REF(acosh) FIXPNT_MATHLIB_REF(atanh)
#undef FIXPNT_MATHLIB_REF
	template<unsigned rbits> double pow(double a, double b) { return nearest<rbits>(sw::universal::pow(qd(a), qd(b))); }

	// a Modulo reference past the type's range, a pole's infinity included, see above; NaN is checked
	template<typename TestType>
	bool wraps(double ref) {
		// [-2^(ibits-1), 2^(ibits-1)): maxneg is -2^(ibits-1) and is held (CodeRabbit on #2372)
		const double limit = std::ldexp(1.0, static_cast<int>(TestType::nbits - TestType::rbits) - 1);
		return TestType::arithmetic == Modulo && ref == ref && (ref < -limit || ref >= limit);
	}
}

/////////////////////////////// VALIDATION TEST SUITES ////////////////////////////////

////////////////////////////////////  MATHEMATICAL FUNCTIONS  //////////////////////////////////////////

// enumerate all NATURAL LOGARITHM cases for a fixpnt configuration
template<typename TestType>
int VerifyLog(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, alog, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		alog = sw::universal::log(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::log<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (alog != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "log", a, aref, alog);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "log", a, aref, alog);
		}
	}
	return nrOfFailedTests;
}

// enumerate all BINARY LOGARITHM cases for a fixpnt configuration
template<typename TestType>
int VerifyLog2(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, plog2, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		plog2 = sw::universal::log2(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::log2<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (plog2 != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "log2", a, aref, plog2);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "log2", a, aref, plog2);
		}
	}
	return nrOfFailedTests;
}


// enumerate all DECIMAL LOGARITHM cases for a fixpnt configuration
template<typename TestType>
int VerifyLog10(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, plog10, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		plog10 = sw::universal::log10(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::log10<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (plog10 != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "log10", a, aref, plog10);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "log10", a, aref, plog10);
		}
	}
	return nrOfFailedTests;
}


// enumerate all base-e exponent cases for a fixpnt configuration
template<typename TestType>
int VerifyExp(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, cexp, cref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		cexp = sw::universal::exp(a);
		// generate reference
		const double da = double(a);
		const fixpnt_mathlib_reference_t dref = fixpnt_mathlib_ref::exp<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		cref = dref;
		if (cexp != cref) {
			// filter out inconsistencies among different math library implementations
			if (dref == 0.0) {
				static bool firstRoundingFilterEvent = true;
				if (firstRoundingFilterEvent && bReportIndividualTestCases) {
					std::cerr << "filtering fixpnt rounding to minpos\n";
					firstRoundingFilterEvent = false;
				}
			}
			else {
				nrOfFailedTests++;
				if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "exp", a, cref, cexp);
			}
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "exp", a, cref, cexp);
		}
	}
	return nrOfFailedTests;
}

// enumerate all base-2 exponent cases for a fixpnt configuration
template<typename TestType>
int VerifyExp2(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, cexp2, cref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		cexp2 = sw::universal::exp2(a);
		// generate reference
		const double da = double(a);
		const fixpnt_mathlib_reference_t dref = fixpnt_mathlib_ref::exp2<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		cref = dref;
		if (cexp2 != cref) {
			// filter out inconsistencies among different math library implementations
			if (dref == 0.0) {
				static bool firstRoundingFilterEvent = true;
				if (firstRoundingFilterEvent && bReportIndividualTestCases) {
					std::cerr << "filtering fixpnt rounding to minpos\n";
					firstRoundingFilterEvent = false;
				}
			}
			else {
				nrOfFailedTests++;
				if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "exp2", a, cref, cexp2);
			}
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "exp2", a, cref, cexp2);
		}
	}
	return nrOfFailedTests;
}

// enumerate all power method cases for a fixpnt configuration
template<typename TestType>
int VerifyPowerFunction(bool bReportIndividualTestCases, unsigned int maxSamples = 10000) {
	constexpr size_t nbits = TestType::nbits; 
	constexpr size_t NR_TEST_CASES = (unsigned(1) << nbits);
	int nrOfFailedTests = 0;
	TestType a, b, cpow, cref;

	uint32_t testNr = 0;
	for (size_t i = 0; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		const double da = double(a);
		for (size_t j = 0; j < NR_TEST_CASES; ++j) {
			b.setbits(j);
			const double db = double(b);
#if FIXPNT_THROW_ARITHMETIC_EXCEPTION
			try {
				cpow = pow(a, b);
			}
			catch (const fixpnt_arithmetic_exception& err) {
				if (a.isnan()) {
					if (bReportIndividualTestCases) std::cerr << "Correctly caught arithmetic exception: " << err.what() << std::endl;
				}
				else {
					throw err;
				}
			}
#else
			cpow = pow(a, b);
#endif
			const fixpnt_mathlib_reference_t dpow = fixpnt_mathlib_ref::pow<TestType::rbits>(da, db);
			// Modulo keeps the low nbits of the power on the fixpnt's grid, which a floating-point
			// reference does not hold past the range: 2.5^45 is ...088.741, its long double ...088.75,
			// a tie that rounds to ...089 in fixpnt<8,1>, not the exact ...088.5; 13^15 in fixpnt<5,0>
			// is past double. The wrap is checked against exact products in beyond_double.cpp, and a
			// non-integer y goes through double (#2015), so its wrapped low bits are double's (#2369).
			// an infinity past the range is skipped too, 17^255 in fixpnt<9,0>, but not the pole below
			const bool skip = !(da == 0 && db < 0) && fixpnt_mathlib_ref::wraps<TestType>(dpow);
			if (!skip) {
				cref = dpow;
				// pow(0, y < 0) is a pole: maxpos in both modes, where an infinity converts to 0 in Modulo (#2369)
				if (da == 0 && db < 0) cref = TestType(SpecificValue::maxpos);
				if (cpow != cref) {
					nrOfFailedTests++;
					if (bReportIndividualTestCases)	ReportTwoInputFunctionError("FAIL", "pow", a, b, cref, cpow);
				}
			}
			// the sample limit counts the skipped cases too, so it is checked on both paths (CodeRabbit on #2372)
			++testNr;
			if (testNr > maxSamples) {
				std::cerr << "VerifyPower has been truncated\n";
				i = j = NR_TEST_CASES;
			}
		}
	}

	return nrOfFailedTests;
}

// enumerate all trigonometric sine cases for a fixpnt configuration
template<typename TestType>
int VerifySine(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, psin, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		psin = sw::universal::sin(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::sin<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (psin != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "sin", a, aref, psin);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "sin", a, aref, psin);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric cosine cases for a fixpnt configuration
template<typename TestType>
int VerifyCosine(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, pcos, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		pcos = sw::universal::cos(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::cos<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (pcos != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "cos", a, aref, pcos);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "cos", a, aref, pcos);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric tangent cases for a fixpnt configuration
template<typename TestType>
int VerifyTangent(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, ptan, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		ptan = sw::universal::tan(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::tan<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (ptan != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "tan", a, aref, ptan);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "tan", a, aref, ptan);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric cotangent cases for a fixpnt configuration
template<typename TestType>
int VerifyAtan(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, atan, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		atan = sw::universal::atan(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::atan<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (atan != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "atan", a, aref, atan);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "atan", a, aref, atan);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric sec cases for a fixpnt configuration
template<typename TestType>
int VerifyAsin(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, asin, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		asin = sw::universal::asin(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::asin<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (asin != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "asin", a, aref, asin);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "asin", a, aref, asin);
		}
	}
	return nrOfFailedTests;
}

// enumerate all trigonometric cosec cases for a fixpnt configuration
template<typename TestType>
int VerifyAcos(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, acos, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		acos = sw::universal::acos(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::acos<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (acos != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "acos", a, aref, acos);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "acos", a, aref, acos);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic sine cases for a fixpnt configuration
template<typename TestType>
int VerifySinh(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, psinh, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		psinh = sw::universal::sinh(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::sinh<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (psinh != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "sinh", a, aref, psinh);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "sinh", a, aref, psinh);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic cosine cases for a fixpnt configuration
template<typename TestType>
int VerifyCosh(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, pcosh, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		pcosh = sw::universal::cosh(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::cosh<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (pcosh != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "cosh", a, aref, pcosh);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "cosh", a, aref, pcosh);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic tangent cases for a fixpnt configuration
template<typename TestType>
int VerifyTanh(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, ptanh, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		ptanh = sw::universal::tanh(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::tanh<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (ptanh != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "tanh", a, aref, ptanh);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "tanh", a, aref, ptanh);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic cotangent cases for a fixpnt configuration
template<typename TestType>
int VerifyAtanh(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, atanh, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		atanh = sw::universal::atanh(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::atanh<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (atanh != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "atanh", a, aref, atanh);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "atanh", a, aref, atanh);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic sec cases for a fixpnt configuration
template<typename TestType>
int VerifyAsinh(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, aasinh, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		aasinh = sw::universal::asinh(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::asinh<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (aasinh != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "asinh", a, aref, aasinh);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "asinh", a, aref, aasinh);
		}
	}
	return nrOfFailedTests;
}

// enumerate all hyperbolic cosec cases for a fixpnt configuration
template<typename TestType>
int VerifyAcosh(bool bReportIndividualTestCases) {
	constexpr size_t nbits = TestType::nbits;
	constexpr size_t NR_TEST_CASES = (1 << nbits);
	int nrOfFailedTests = 0;
	TestType a, aacosh, aref;

	for (size_t i = 1; i < NR_TEST_CASES; ++i) {
		a.setbits(i);
		aacosh = sw::universal::acosh(a);
		// generate reference
		const double da = double(a);
		const double dref = fixpnt_mathlib_ref::acosh<TestType::rbits>(da);
		if (fixpnt_mathlib_ref::wraps<TestType>(dref)) continue;
		aref = dref;
		if (aacosh != aref) {
			nrOfFailedTests++;
			if (bReportIndividualTestCases)	ReportOneInputFunctionError("FAIL", "acosh", a, aref, aacosh);
		}
		else {
			//if (bReportIndividualTestCases) ReportOneInputFunctionSuccess("aSS", "acosh", a, aref, aacosh);
		}
	}
	return nrOfFailedTests;
}

}} // namespace sw::universal

