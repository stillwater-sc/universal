// trig_hyperbolic_erf.cpp: takum_log's trigonometric, hyperbolic and error functions are correctly rounded
//
// A takum_log stores |v| = sqrt(e)^l and rounds a value to the encoding whose l is nearest
// L = 2 ln|v|. Its sin, cos, tan, asin, acos, atan, sinh, cosh, tanh, asinh, acosh, atanh, erf and
// erfc were T(std::f(double(x))) (#2294). v = e^(l/2) is irrational, so double(x) is off by about
// 2^-53 |x|: for sin, cos and tan that is an error in the phase, and takum_log<20> to takum_log<64>
// were off by 1.4e5 to 1.0e20 ULPs, with 40% to 81% correctly rounded. At 64 bits l has 59 fraction
// bits, 6 more than a double: atan, tanh and erf were off by 100 ULPs. They now apply f to the
// argument's value at a precision that keeps the phase, and round L once with a margin that carries
// the condition number (takum_log_math::evaluate_real).
//
// Verified here, at 16 to 64 bits, against an efloat reference at 600 bits (more for a large
// periodic argument), computed from the argument's exact l:
//   - no neighbour of a result has an l closer to the exact L: near 0, over 1/4 to 16, toward
//     saturation, and for sin, cos and tan over the whole range of the type
//   - sin, cos and tan of the takum_logs nearest k pi/2
//   - asin, acos, acosh and atanh next to 1
//   - zeros, poles, domain errors, NaR and saturation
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
#include <utility>

#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/mathlib.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using sw::universal::takum_log;
using E = sw::universal::takum_math::efloat_t;
namespace lm = sw::universal::takum_log_math;
constexpr unsigned kReferenceBits = 600;

// the exact l of a nonzero, non-NaR takum_log
template<typename T>
E l_of(const T& t) { return lm::exact_l(sw::universal::to_log_value(t), kReferenceBits); }

// the value of x at the reference precision, plus log2|x| bits so that a periodic function keeps
// the reference's precision in its phase
template<typename T>
E value_of(const T& x) {
	if (x.iszero()) { E z(0); z.set_precision(kReferenceBits); return z; }
	const double lg = 0.5 * lm::l_double(x) / 0.6931471805599453;
	const unsigned W = kReferenceBits + (lg > 0.0 ? static_cast<unsigned>(std::ceil(lg)) : 0u);
	E v = lm::magnitude(x, W);
	return x.sign() ? -v : v;
}

E one_at(unsigned W) { E e(1); e.set_precision(W); return e; }
E inverse(const E& v) { return one_at(v.get_precision()) / v; }

// the exact result's log value and sign; NaN for a domain error, inf for a pole
struct Ref { E L; bool negative; bool zero; bool nar; };
Ref ref_of(const E& r) {
	if (r.isnan() || r.isinf()) return { E(0), false, false, true };
	if (r.iszero()) return { E(0), false, true, false };
	return { ldexp(log(abs(r)), 1), r.sign() < 0, false, false };
}

// is t the takum_log of ref: the right sign, and no neighbour's l closer to L
template<typename T>
bool nearest(const T& t, const Ref& ref) {
	if (ref.nar) return t.isnar();
	if (t.isnar()) return false;
	if (ref.zero) return t.iszero();
	if (t.iszero() || (t.sign() != ref.negative)) return false;
	const E d = abs(l_of(t) - ref.L);
	const E noise = ldexp(E(1), -500);   // far below any rounding error, far above the reference's
	for (int dir : { +1, -1 }) {
		T n = t;
		if (dir > 0) ++n; else --n;
		if (n.isnar() || n.iszero() || n.sign() != t.sign() || n == t) continue;
		if (abs(l_of(n) - ref.L) < d - noise) return false;   // the neighbour is closer
	}
	return true;
}

// a takum_log near v with a full fraction: v rounded, then its low bits replaced at random
template<typename T>
T full(double v, std::mt19937_64& rng) {
	T t(v);
	if (t.iszero() || t.isnar()) return t;
	const std::uint64_t low = rng() & 0x3FFull;
	T r; r.setbits((t.raw_bits() & ~0x3FFull) | low);
	return (r.isnar() || r.iszero() || r.sign() != t.sign()) ? t : r;
}

template<typename T>
bool check(const std::string& tag, const char* name, const T& x, const T& y, const E& exact, bool report) {
	if (nearest(y, ref_of(exact))) return true;
	if (report) std::cout << "FAIL " << tag << ' ' << name << '(' << x << ") = " << y << ", exact " << double(exact) << '\n';
	return false;
}

// samples of f over [lo, hi], in value or in log2 of |x| (logscale), with either sign when symmetric
template<typename T, typename F, typename G>
int VerifyRange(const std::string& tag, const char* name, F&& f, G&& g, double lo, double hi, bool logscale, bool symmetric,
                unsigned samples, bool report) {
	std::mt19937_64 rng(2294);
	std::uniform_real_distribution<double> u(lo, hi);
	int fails = 0;
	for (unsigned i = 0; i < samples; ++i) {
		double v = logscale ? std::exp2(u(rng)) : u(rng);
		if (symmetric && (rng() & 1u)) v = -v;
		const T x = full<T>(v, rng);
		if (!check(tag, name, x, f(x), g(value_of(x)), report)) ++fails;
	}
	return fails;
}

template<typename T>
int VerifyCorrectRounding(const std::string& tag, unsigned n, bool report) {
	int fails = 0;
	auto run = [&](const char* name, auto f, auto g, double lo, double hi, bool logscale, bool symmetric) {
		fails += VerifyRange<T>(tag, name, f, g, lo, hi, logscale, symmetric, n, report);
	};
	const double far = std::log2(double(T(sw::universal::SpecificValue::maxpos))) - 1.0;   // the whole range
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
	run("atan",  [](const T& x) { return atan(x); },  [](const E& a) { return atan(a); },   4.0, far, true, true);
	run("sinh",  [](const T& x) { return sinh(x); },  [](const E& a) { return sinh(a); },  -30.0, -2.0, true, true);
	run("sinh",  [](const T& x) { return sinh(x); },  [](const E& a) { return sinh(a); },   0.25, 16.0, false, true);
	run("sinh",  [](const T& x) { return sinh(x); },  [](const E& a) { return sinh(a); },   16.0, 120.0, false, true);
	run("cosh",  [](const T& x) { return cosh(x); },  [](const E& a) { return cosh(a); },  -30.0, -2.0, true, true);
	run("cosh",  [](const T& x) { return cosh(x); },  [](const E& a) { return cosh(a); },   0.25, 120.0, false, true);
	run("tanh",  [](const T& x) { return tanh(x); },  [](const E& a) { return tanh(a); },  -30.0, -2.0, true, true);
	run("tanh",  [](const T& x) { return tanh(x); },  [](const E& a) { return tanh(a); },   0.25, 16.0, false, true);
	run("tanh",  [](const T& x) { return tanh(x); },  [](const E& a) { return tanh(a); },   8.0, 24.0, false, true);
	run("asinh", [](const T& x) { return asinh(x); }, [](const E& a) { return asinh(a); }, -30.0, far, true, true);
	run("acosh", [](const T& x) { return acosh(x); }, [](const E& a) { return acosh(a); },  0.0, far, true, false);
	run("atanh", [](const T& x) { return atanh(x); }, [](const E& a) { return atanh(a); }, -30.0, 0.0, true, true);
	run("erf",   [](const T& x) { return erf(x); },   [](const E& a) { return erf(a); },   -30.0, -2.0, true, true);
	run("erf",   [](const T& x) { return erf(x); },   [](const E& a) { return erf(a); },    0.25, 16.0, false, true);
	run("erf",   [](const T& x) { return erf(x); },   [](const E& a) { return erf(a); },    2.0, 6.5, false, true);
	run("erfc",  [](const T& x) { return erfc(x); },  [](const E& a) { return erfc(a); },  -30.0, -2.0, true, true);
	run("erfc",  [](const T& x) { return erfc(x); },  [](const E& a) { return erfc(a); },   0.25, 16.0, false, true);
	run("erfc",  [](const T& x) { return erfc(x); },  [](const E& a) { return erfc(a); },   4.0, 14.0, false, false);
	run("cot",   [](const T& x) { return cot(x); },   [](const E& a) { return inverse(tan(a)); }, 0.25, 16.0, false, true);
	run("sec",   [](const T& x) { return sec(x); },   [](const E& a) { return inverse(cos(a)); }, 0.25, 16.0, false, true);
	run("csc",   [](const T& x) { return csc(x); },   [](const E& a) { return inverse(sin(a)); }, 0.25, 16.0, false, true);
	return fails;
}

// the takum_logs nearest k pi/2, where sin, cos and tan cancel the most of their argument
template<typename T>
int VerifyNearHalfPi(const std::string& tag, bool report) {
	int fails = 0;
	const E halfPi = ldexp(atan(one_at(kReferenceBits)), 1);
	const int top = static_cast<int>(std::log2(double(T(sw::universal::SpecificValue::maxpos)))) - 3;
	for (int j = 0; j <= top; j += 3) {
		for (const long long m : { 1ll, 3ll, 7ll }) {
			E k(m); k.set_precision(kReferenceBits);
			const E target = ldexp(k, j) * halfPi;
			const T x = lm::encode<T>(ldexp(log(target), 1), false);   // the encoding whose l is nearest 2 ln(k pi/2)
			if (x.isnar() || x.iszero()) continue;
			const E ax = value_of(x);
			if (!check(tag, "sin", x, sin(x), sin(ax), report)) ++fails;
			if (!check(tag, "cos", x, cos(x), cos(ax), report)) ++fails;
			if (!check(tag, "tan", x, tan(x), tan(ax), report)) ++fails;
		}
	}
	return fails;
}

// the takum_logs next to 1, where asin, acos, acosh and atanh amplify the argument's last bits
template<typename T>
int VerifyNearOne(const std::string& tag, bool report) {
	int fails = 0;
	T up(1.0), dn(1.0);
	for (int k = 0; k < 8; ++k) {
		++up; --dn;
		const E au = value_of(up), ad = value_of(dn);
		if (!check(tag, "asin",  dn, asin(dn),  asin(ad),  report)) ++fails;
		if (!check(tag, "acos",  dn, acos(dn),  acos(ad),  report)) ++fails;
		if (!check(tag, "atanh", dn, atanh(dn), atanh(ad), report)) ++fails;
		if (!check(tag, "acosh", up, acosh(up), acosh(au), report)) ++fails;
	}
	return fails;
}

template<typename T>
int VerifySpecialCases(const std::string& tag, bool report) {
	using sw::universal::SpecificValue;
	int fails = 0;
	auto expect = [&](const T& got, const T& want, const char* what) {
		if (got.raw_bits() == want.raw_bits()) return;
		++fails;
		if (report) std::cout << "FAIL " << tag << ' ' << what << ": got " << got << ", expected " << want << '\n';
	};
	auto nar = [&](const T& got, const char* what) {
		if (got.isnar()) return;
		++fails;
		if (report) std::cout << "FAIL " << tag << ' ' << what << " must be NaR, got " << got << '\n';
	};
	const T zero(0.0), one(1.0);
	expect(sin(zero), zero, "sin(0)");
	expect(cos(zero), one, "cos(0)");
	expect(tan(zero), zero, "tan(0)");
	expect(asin(zero), zero, "asin(0)");
	expect(atan(zero), zero, "atan(0)");
	expect(atan2(zero, one), zero, "atan2(0, 1)");
	expect(sinh(zero), zero, "sinh(0)");
	expect(cosh(zero), one, "cosh(0)");
	expect(tanh(zero), zero, "tanh(0)");
	expect(asinh(zero), zero, "asinh(0)");
	expect(atanh(zero), zero, "atanh(0)");
	expect(erf(zero), zero, "erf(0)");
	expect(erfc(zero), one, "erfc(0)");
	expect(sec(zero), one, "sec(0)");
	expect(acos(one), zero, "acos(1)");
	expect(acosh(one), zero, "acosh(1)");
	expect(sinh(T(SpecificValue::maxpos)), T(SpecificValue::maxpos), "sinh(maxpos)");
	expect(sinh(T(SpecificValue::maxneg)), T(SpecificValue::maxneg), "sinh(maxneg)");
	expect(cosh(T(SpecificValue::maxneg)), T(SpecificValue::maxpos), "cosh(maxneg)");
	expect(erfc(T(100.0)), T(SpecificValue::minpos), "erfc(100)");
	expect(erfc(T(SpecificValue::maxpos)), T(SpecificValue::minpos), "erfc(maxpos)");
	expect(tanh(T(100.0)), one, "tanh(100)");
	expect(erf(T(-100.0)), T(-1.0), "erf(-100)");
	nar(asin(T(2.0)), "asin(2)");
	nar(acos(T(-2.0)), "acos(-2)");
	nar(acosh(T(0.5)), "acosh(0.5)");
	nar(acosh(zero), "acosh(0)");
	nar(atanh(one), "atanh(1)");
	nar(cot(zero), "cot(0)");
	nar(csc(zero), "csc(0)");
	nar(sin(T(SpecificValue::nar)), "sin(NaR)");
	nar(erf(T(SpecificValue::nar)), "erf(NaR)");
	nar(atan2(T(SpecificValue::nar), one), "atan2(NaR, 1)");
	// atan2 on the axes (+-pi/2 and pi are irrational) and off them, against the reference
	auto exact_of = [](const T& v) { if (v.iszero()) { E z(0); z.set_precision(kReferenceBits); return z; } return value_of(v); };
	for (const auto& [yv, xv] : { std::pair{ 1.0, 0.0 }, { -1.0, 0.0 }, { 0.0, -1.0 }, { 1e6, 0.0 } }) {
		const T y(yv), x(xv);
		if (!check(tag, "atan2 axis", y, atan2(y, x), atan2(exact_of(y), exact_of(x)), report)) ++fails;
	}
	for (double yv : { 0.3, -2.5, 1e6 }) for (double xv : { 0.7, -1e-3, 4.0 }) {
		const T y(yv), x(xv);
		if (!check(tag, "atan2", y, atan2(y, x), atan2(value_of(y), value_of(x)), report)) ++fails;
	}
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
	std::string test_suite = "takum_log trigonometric, hyperbolic and error functions correctly rounded (#2294)";
	std::string test_tag   = "correctly rounded";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);

	using L16 = takum_log<16, 3, std::uint16_t>;
	using L20 = takum_log<20, 3, std::uint32_t>;
	using L32 = takum_log<32, 3, std::uint32_t>;
	using L48 = takum_log<48, 3, std::uint64_t>;
	using L64 = takum_log<64, 3, std::uint64_t>;

#if MANUAL_TESTING

	nrOfFailedTestCases += VerifyNearHalfPi<L32>("takum_log<32,3>", true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<L64>("takum_log<64,3>", reportTestCases), "takum_log<64,3> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<L48>("takum_log<48,3>", reportTestCases), "takum_log<48,3> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<L32>("takum_log<32,3>", reportTestCases), "takum_log<32,3> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<L16>("takum_log<16,3>", reportTestCases), "takum_log<16,3> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<L64>("takum_log<64,3>", reportTestCases), "takum_log<64,3> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<L32>("takum_log<32,3>", reportTestCases), "takum_log<32,3> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<L64>("takum_log<64,3>", reportTestCases), "takum_log<64,3> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<L48>("takum_log<48,3>", reportTestCases), "takum_log<48,3> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<L32>("takum_log<32,3>", reportTestCases), "takum_log<32,3> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<L20>("takum_log<20,3>", reportTestCases), "takum_log<20,3> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L64>("takum_log<64,3>", 10, reportTestCases), "takum_log<64,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L48>("takum_log<48,3>", 20, reportTestCases), "takum_log<48,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L32>("takum_log<32,3>", 20, reportTestCases), "takum_log<32,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L20>("takum_log<20,3>", 20, reportTestCases), "takum_log<20,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L16>("takum_log<16,3>", 20, reportTestCases), "takum_log<16,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L64>("takum_log<64,3>", 100, reportTestCases), "takum_log<64,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<takum_log<56, 3, std::uint64_t>>("takum_log<56,3>", 40, reportTestCases), "takum_log<56,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L48>("takum_log<48,3>", 400, reportTestCases), "takum_log<48,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L32>("takum_log<32,3>", 400, reportTestCases), "takum_log<32,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L64>("takum_log<64,3>", 1000, reportTestCases), "takum_log<64,3> sampled", test_tag);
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
