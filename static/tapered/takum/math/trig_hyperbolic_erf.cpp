// trig_hyperbolic_erf.cpp: the trigonometric, hyperbolic and error functions of takum are correctly rounded
//
// takum evaluated sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, asinh, acosh, atanh, erf and erfc
// as T(std::f(double(x))) (#2294). takum<64,3> carries 60 bits near 1, 7 more than a double, so
// double(x) rounded the argument: atan, tanh and erf were off by 63 to 119 ULPs, and sin, cos and tan
// scored 0 digits for 1 < |x| < 2^60, where the rounding of x is an error in the phase. They now go
// through takum_math::evaluate, as exp and log do since #2287: libm first where a double holds the
// argument, checked against libm's error bound, and efloat past it.
//
// Verified here:
//   - each function's result is a takum nearest the exact value, in value or in log2 (a takum rounds
//     its bit string, and the two differ next to a change of characteristic), against an efloat
//     reference at 600 bits, at 16 to 64 bits: near 0, over the transition 1/4 to 16, and toward
//     saturation
//   - sin, cos and tan of the takums nearest k pi/2, for multiples up to 2^55, and of large arguments
//   - asin, acos, acosh and atanh next to 1, where they amplify the argument's error
//   - the poles, the domain errors and the saturation are unchanged
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <string>

#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/mathlib.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using sw::universal::takum;
using E = sw::universal::takum_math::efloat_t;
constexpr unsigned kReferenceBits = 600;

// 1 / v at the reference precision
E inverse(const E& v) { E one(1); one.set_precision(kReferenceBits); return one / v; }

template<typename T>
E exact(const T& t) { return sw::universal::takum_math::argument(t, kReferenceBits); }

// is t a takum nearest ref, in value or in log2? neither neighbour may be closer
template<typename T>
bool nearest(const T& t, const E& ref) {
	using sw::universal::SpecificValue;
	if (t.isnar()) return false;
	// a takum never rounds a nonzero value to 0: it saturates at +-minpos
	if (t.iszero() || ref.iszero()) return t.iszero() && ref.iszero();
	T up = t, dn = t;
	++up; --dn;
	const bool hasUp = !(t == T(SpecificValue::maxpos)) && !up.isnar();
	const bool hasDn = !(t == T(SpecificValue::maxneg)) && !dn.isnar();
	const E d = abs(exact(t) - ref);
	bool byValue = true;
	if (hasUp && abs(exact(up) - ref) < d) byValue = false;
	if (hasDn && abs(exact(dn) - ref) < d) byValue = false;
	if (byValue) return true;
	// in log2: only for a result of ref's sign
	if (t.sign() != (ref.sign() < 0)) return false;
	const E lr = log2(abs(ref));
	auto dist = [&](const T& v) { return abs(log2(abs(exact(v))) - lr); };
	const E dl = dist(t);
	if (hasUp && !up.iszero() && up.sign() == t.sign() && dist(up) < dl) return false;
	if (hasDn && !dn.iszero() && dn.sign() == t.sign() && dist(dn) < dl) return false;
	return true;
}

// a takum near v with a full significand: v rounded, then its low bits replaced at random
template<typename T>
T full(double v, std::mt19937_64& rng) {
	T t(v);
	if (t.iszero() || t.isnar()) return t;
	const std::uint64_t low = rng() & 0x3FFull;
	T r; r.setbits((t.raw_bits() & ~0x3FFull) | low);
	return r.isnar() ? t : r;
}

template<typename T>
bool check(const std::string& tag, const char* name, const T& x, const T& y, const E& ref, bool reportTestCases) {
	// outside the domain, or at a pole (a random low part can push asin's argument past 1): NaR
	if (ref.isnan() || ref.isinf()) {
		if (y.isnar()) return true;
	}
	else if (nearest(y, ref)) return true;
	if (reportTestCases) std::cout << "FAIL " << tag << ' ' << name << '(' << x << ") = " << y << ", exact " << double(ref) << '\n';
	return false;
}

// samples of f over [lo, hi], in value or in log2 of |x| (logscale), with either sign when symmetric
template<typename T, typename F, typename G>
int VerifyRange(const std::string& tag, const char* name, F&& f, G&& g, double lo, double hi, bool logscale, bool symmetric,
                unsigned samples, bool reportTestCases) {
	std::mt19937_64 rng(2294);
	std::uniform_real_distribution<double> u(lo, hi);
	int fails = 0;
	for (unsigned i = 0; i < samples; ++i) {
		double v = logscale ? std::exp2(u(rng)) : u(rng);
		if (symmetric && (rng() & 1u)) v = -v;
		const T x = full<T>(v, rng);
		E ax = exact(x);
		if (!check(tag, name, x, f(x), g(ax), reportTestCases)) ++fails;
	}
	return fails;
}

template<typename T>
int VerifyCorrectRounding(const std::string& tag, unsigned samples, bool reportTestCases) {
	int fails = 0;
	auto run = [&](const char* name, auto f, auto g, double lo, double hi, bool logscale, bool symmetric) {
		fails += VerifyRange<T>(tag, name, f, g, lo, hi, logscale, symmetric, samples, reportTestCases);
	};
	const double far = static_cast<double>(T::maxCharBits) - 4.0;   // log2 of the largest argument with a full fraction
	// near 0, over the transition, and toward saturation or a large argument
	run("sin",   [](const T& x) { return sin(x); },   [](const E& a) { return sin(a); },   -30.0, -2.0, true, true);
	run("sin",   [](const T& x) { return sin(x); },   [](const E& a) { return sin(a); },    0.25, 16.0, false, true);
	run("sin",   [](const T& x) { return sin(x); },   [](const E& a) { return sin(a); },    4.0, far,  true, true);
	run("cos",   [](const T& x) { return cos(x); },   [](const E& a) { return cos(a); },   -30.0, -2.0, true, true);
	run("cos",   [](const T& x) { return cos(x); },   [](const E& a) { return cos(a); },    0.25, 16.0, false, true);
	run("cos",   [](const T& x) { return cos(x); },   [](const E& a) { return cos(a); },    4.0, far,  true, true);
	run("tan",   [](const T& x) { return tan(x); },   [](const E& a) { return tan(a); },   -30.0, -2.0, true, true);
	run("tan",   [](const T& x) { return tan(x); },   [](const E& a) { return tan(a); },    0.25, 16.0, false, true);
	run("tan",   [](const T& x) { return tan(x); },   [](const E& a) { return tan(a); },    4.0, far,  true, true);
	run("asin",  [](const T& x) { return asin(x); },  [](const E& a) { return asin(a); },  -30.0, 0.0, true, true);
	run("acos",  [](const T& x) { return acos(x); },  [](const E& a) { return acos(a); },  -30.0, 0.0, true, true);
	run("atan",  [](const T& x) { return atan(x); },  [](const E& a) { return atan(a); },  -30.0, -2.0, true, true);
	run("atan",  [](const T& x) { return atan(x); },  [](const E& a) { return atan(a); },   0.25, 16.0, false, true);
	run("atan",  [](const T& x) { return atan(x); },  [](const E& a) { return atan(a); },   4.0, 60.0, true, true);
	run("sinh",  [](const T& x) { return sinh(x); },  [](const E& a) { return sinh(a); },  -30.0, -2.0, true, true);
	run("sinh",  [](const T& x) { return sinh(x); },  [](const E& a) { return sinh(a); },   0.25, 16.0, false, true);
	run("sinh",  [](const T& x) { return sinh(x); },  [](const E& a) { return sinh(a); },   16.0, 160.0, false, true);
	run("cosh",  [](const T& x) { return cosh(x); },  [](const E& a) { return cosh(a); },  -30.0, -2.0, true, true);
	run("cosh",  [](const T& x) { return cosh(x); },  [](const E& a) { return cosh(a); },   0.25, 160.0, false, true);
	run("tanh",  [](const T& x) { return tanh(x); },  [](const E& a) { return tanh(a); },  -30.0, -2.0, true, true);
	run("tanh",  [](const T& x) { return tanh(x); },  [](const E& a) { return tanh(a); },   0.25, 16.0, false, true);
	run("tanh",  [](const T& x) { return tanh(x); },  [](const E& a) { return tanh(a); },   8.0, 24.0, false, true);
	run("asinh", [](const T& x) { return asinh(x); }, [](const E& a) { return asinh(a); }, -30.0, 60.0, true, true);
	run("acosh", [](const T& x) { return acosh(x); }, [](const E& a) { return acosh(a); },  0.0, 60.0, true, false);
	run("atanh", [](const T& x) { return atanh(x); }, [](const E& a) { return atanh(a); }, -30.0, 0.0, true, true);
	run("erf",   [](const T& x) { return erf(x); },   [](const E& a) { return erf(a); },   -30.0, -2.0, true, true);
	run("erf",   [](const T& x) { return erf(x); },   [](const E& a) { return erf(a); },    0.25, 16.0, false, true);
	run("erf",   [](const T& x) { return erf(x); },   [](const E& a) { return erf(a); },    2.0, 6.5, false, true);
	run("erfc",  [](const T& x) { return erfc(x); },  [](const E& a) { return erfc(a); },  -30.0, -2.0, true, true);
	run("erfc",  [](const T& x) { return erfc(x); },  [](const E& a) { return erfc(a); },   0.25, 16.0, false, true);
	run("erfc",  [](const T& x) { return erfc(x); },  [](const E& a) { return erfc(a); },   4.0, 26.0, false, false);
	run("cot",   [](const T& x) { return cot(x); },   [](const E& a) { return inverse(tan(a)); }, 0.25, 16.0, false, true);
	run("sec",   [](const T& x) { return sec(x); },   [](const E& a) { return inverse(cos(a)); }, 0.25, 16.0, false, true);
	run("csc",   [](const T& x) { return csc(x); },   [](const E& a) { return inverse(sin(a)); }, 0.25, 16.0, false, true);
	return fails;
}

// the takums nearest k pi/2, where sin, cos and tan cancel the most of their argument
template<typename T>
int VerifyNearHalfPi(const std::string& tag, bool reportTestCases) {
	int fails = 0;
	E one(1); one.set_precision(kReferenceBits);
	const E halfPi = ldexp(atan(one), 1);
	const int top = static_cast<int>(T::maxCharBits) - 5;
	for (int j = 0; j <= top; j += 3) {
		for (const long long m : { 1ll, 3ll, 7ll }) {
			E k(m); k.set_precision(kReferenceBits);
			k = ldexp(k, j);
			T x;
			sw::universal::takum_math::from_efloat(x, k * halfPi);
			if (x.isnar() || x.iszero()) continue;
			const E ax = exact(x);
			if (!check(tag, "sin", x, sin(x), sin(ax), reportTestCases)) ++fails;
			if (!check(tag, "cos", x, cos(x), cos(ax), reportTestCases)) ++fails;
			if (!check(tag, "tan", x, tan(x), tan(ax), reportTestCases)) ++fails;
		}
	}
	return fails;
}

// the takums next to 1, where asin, acos, acosh and atanh amplify the argument's last bits
template<typename T>
int VerifyNearOne(const std::string& tag, bool reportTestCases) {
	int fails = 0;
	T up(1.0), dn(1.0);
	for (int k = 0; k < 8; ++k) {
		++up; --dn;
		const E au = exact(up), ad = exact(dn);
		if (!check(tag, "asin",  dn, asin(dn),  asin(ad),  reportTestCases)) ++fails;
		if (!check(tag, "acos",  dn, acos(dn),  acos(ad),  reportTestCases)) ++fails;
		if (!check(tag, "atanh", dn, atanh(dn), atanh(ad), reportTestCases)) ++fails;
		if (!check(tag, "acosh", up, acosh(up), acosh(au), reportTestCases)) ++fails;
	}
	return fails;
}

template<typename T>
int VerifySpecialCasesKept(const std::string& tag, bool reportTestCases) {
	using sw::universal::SpecificValue;
	int fails = 0;
	auto expect = [&](const T& got, const T& want, const char* what) {
		if (got.raw_bits() == want.raw_bits()) return;
		++fails;
		if (reportTestCases) std::cout << "FAIL " << tag << ' ' << what << ": got " << got << ", expected " << want << '\n';
	};
	auto nar = [&](const T& got, const char* what) {
		if (got.isnar()) return;
		++fails;
		if (reportTestCases) std::cout << "FAIL " << tag << ' ' << what << " must be NaR, got " << got << '\n';
	};
	const T zero(0.0), one(1.0);
	expect(sin(zero), zero, "sin(0)");
	expect(cos(zero), one, "cos(0)");
	expect(tan(zero), zero, "tan(0)");
	expect(atan(zero), zero, "atan(0)");
	expect(atan2(zero, zero), zero, "atan2(0, 0)");
	expect(sinh(zero), zero, "sinh(0)");
	expect(cosh(zero), one, "cosh(0)");
	expect(tanh(zero), zero, "tanh(0)");
	expect(erf(zero), zero, "erf(0)");
	expect(erfc(zero), one, "erfc(0)");
	expect(acos(one), zero, "acos(1)");
	expect(acosh(one), zero, "acosh(1)");
	expect(sinh(T(800.0)), T(SpecificValue::maxpos), "sinh(800)");
	expect(sinh(T(-800.0)), T(SpecificValue::maxneg), "sinh(-800)");
	expect(cosh(T(-800.0)), T(SpecificValue::maxpos), "cosh(-800)");
	expect(erfc(T(100.0)), T(SpecificValue::minpos), "erfc(100)");
	expect(tanh(T(100.0)), one, "tanh(100)");
	expect(erf(T(-100.0)), T(-1.0), "erf(-100)");
	nar(asin(T(2.0)), "asin(2)");
	nar(acos(T(-2.0)), "acos(-2)");
	nar(acosh(T(0.5)), "acosh(0.5)");
	nar(atanh(one), "atanh(1)");
	nar(cot(zero), "cot(0)");
	nar(csc(zero), "csc(0)");
	nar(sin(T(SpecificValue::nar)), "sin(NaR)");
	nar(erf(T(SpecificValue::nar)), "erf(NaR)");
	return fails;
}

}  // anonymous namespace

#define MANUAL_TESTING 0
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
	std::string test_suite = "takum trigonometric, hyperbolic and error functions correctly rounded (#2294)";
	std::string test_tag   = "correctly rounded";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);

	using T16 = takum<16, 3, std::uint16_t>;
	using T32 = takum<32, 3, std::uint32_t>;
	using T48 = takum<48, 3, std::uint64_t>;
	using T64 = takum<64, 3, std::uint64_t>;

#if MANUAL_TESTING

	nrOfFailedTestCases += VerifyNearHalfPi<T64>("takum<64,3>", true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCasesKept<T64>("takum<64,3>", reportTestCases), "takum<64,3> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCasesKept<T48>("takum<48,3>", reportTestCases), "takum<48,3> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCasesKept<T32>("takum<32,3>", reportTestCases), "takum<32,3> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCasesKept<T16>("takum<16,3>", reportTestCases), "takum<16,3> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<T64>("takum<64,3>", reportTestCases), "takum<64,3> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<T48>("takum<48,3>", reportTestCases), "takum<48,3> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<T64>("takum<64,3>", reportTestCases), "takum<64,3> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<T48>("takum<48,3>", reportTestCases), "takum<48,3> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<T32>("takum<32,3>", reportTestCases), "takum<32,3> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum<64,3>", 10, reportTestCases), "takum<64,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T48>("takum<48,3>", 20, reportTestCases), "takum<48,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T32>("takum<32,3>", 20, reportTestCases), "takum<32,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T16>("takum<16,3>", 20, reportTestCases), "takum<16,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum<64,3>", 100, reportTestCases), "takum<64,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<takum<56, 3, std::uint64_t>>("takum<56,3>", 40, reportTestCases), "takum<56,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T48>("takum<48,3>", 400, reportTestCases), "takum<48,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum<64,3>", 1000, reportTestCases), "takum<64,3> sampled", test_tag);
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);

#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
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
