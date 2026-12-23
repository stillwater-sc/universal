// correctly_rounded.cpp: lns functions evaluated through libm are correctly rounded
//
// lns_math::unary evaluated a layout that fits a double as Lns(f(double(x))), trusting 12 bits to
// spare. They are lost wherever f amplifies the rounding of double(x): next to a zero of sin and cos
// or a pole of tan, and next to 1 for the inverse functions. No scale test sees that: lns<40,30>
// sin was off by 3.7e3 ULPs, and lns<32,24> by 1.3 ULPs, below the scale that sends a large
// argument to efloat. erf and erfc did not go through unary at all, and lns<64,48> erf was off by
// 4.3 ULPs (#2294). unary now takes the libm result only when its error interval, libm's bound plus
// the spread of f over the argument's rounding, converts to one lns.
//
// Verified here: the result is the lns whose exponent is the nearest integer to 2^rbits log2|f(x)|,
// against an efloat reference at 600 bits (plus log2|x| for a periodic f), for the functions that go
// through unary, at lns<16,5> to lns<64,48>:
//   - sampled near 0, over 1/4 to 16, and toward saturation or a large argument
//   - sin, cos and tan of the encodings nearest k pi/2
//   - asin, acos, acosh and atanh next to 1
//   - zeros, poles and domain errors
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

#include <universal/number/lns/lns.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using sw::universal::lns;
namespace lm = sw::universal::lns_math;
namespace lr = sw::universal::lns_rounding;
using E = lm::E;
constexpr unsigned kReferenceBits = 600;

// x's value at the reference precision, plus log2|x| bits so that a periodic f keeps them in its phase
template<typename L>
E value_of(const L& x) {
	unsigned W = kReferenceBits;
	if (!x.iszero() && !x.isnan()) {
		const int64_t s = lm::argumentScale(x);
		if (s > 0) W += static_cast<unsigned>(s);
	}
	return lm::valueOf(x, W);
}

E one_at(unsigned W) { E e(1); e.set_precision(W); return e; }
E inverse(const E& v) { return one_at(v.get_precision()) / v; }

// the correctly rounded lns of an exact value r
template<typename L>
L rounded(const E& r) {
	L t;
	if (r.isnan()) { t.setnan(); return t; }
	if (r.iszero()) { t.setzero(); return t; }
	if (r.isinf()) { t.setinf(r.sign() < 0); return t; }
	const E z = ldexp(log2(abs(r)), static_cast<int>(L::rbits));
	lr::encode(lr::nearestEven(z), r.sign() < 0, t);
	return t;
}

template<typename L>
bool check(const std::string& tag, const char* name, const L& x, const L& y, const E& exact, bool report) {
	const L want = rounded<L>(exact);
	const bool ok = (want.isnan() && y.isnan()) || (want.isinf() && y.isinf() && want.sign() == y.sign()) || (y == want);
	if (!ok && report) std::cout << "FAIL " << tag << ' ' << name << '(' << x << ") = " << y << ", expected " << want << ", exact " << double(exact) << '\n';
	return ok;
}

// an lns near v with a full exponent: v rounded, then its exponent moved by a random amount below 2^10
template<typename L>
L full(double v, std::mt19937_64& rng) {
	L t(v);
	int64_t k = 0;
	if (t.iszero() || t.isnan() || t.isinf() || !lr::exponentInt64(t, k)) return t;
	L r;
	lr::encodeInt(k + static_cast<int64_t>(rng() & 0x3FFull) - 512, t.sign(), r);
	return (r.iszero() || r.isnan() || r.isinf()) ? t : r;
}

template<typename L, typename F, typename G>
int VerifyRange(const std::string& tag, const char* name, F&& f, G&& g, double lo, double hi, bool logscale, bool symmetric,
                unsigned samples, bool report) {
	std::mt19937_64 rng(2294);
	std::uniform_real_distribution<double> u(lo, hi);
	int fails = 0;
	for (unsigned i = 0; i < samples; ++i) {
		double v = logscale ? std::exp2(u(rng)) : u(rng);
		if (symmetric && (rng() & 1u)) v = -v;
		const L x = full<L>(v, rng);
		if (!check(tag, name, x, f(x), g(value_of(x)), report)) ++fails;
	}
	return fails;
}

template<typename L>
int VerifyCorrectRounding(const std::string& tag, unsigned n, bool report) {
	int fails = 0;
	auto run = [&](const char* name, auto f, auto g, double lo, double hi, bool logscale, bool symmetric) {
		fails += VerifyRange<L>(tag, name, f, g, lo, hi, logscale, symmetric, n, report);
	};
	// the largest argument: past it the result saturates, or the phase is out of reach
	const double far = std::min(60.0, std::log2(double(L(sw::universal::SpecificValue::maxpos)))) - 1.0;
	run("sin",   [](const L& x) { return sin(x); },   [](const E& a) { return sin(a); },   -30.0, -2.0, true, true);
	run("sin",   [](const L& x) { return sin(x); },   [](const E& a) { return sin(a); },    0.25, 16.0, false, true);
	run("sin",   [](const L& x) { return sin(x); },   [](const E& a) { return sin(a); },    4.0, far,  true, true);
	run("cos",   [](const L& x) { return cos(x); },   [](const E& a) { return cos(a); },    0.25, 16.0, false, true);
	run("cos",   [](const L& x) { return cos(x); },   [](const E& a) { return cos(a); },    4.0, far,  true, true);
	run("tan",   [](const L& x) { return tan(x); },   [](const E& a) { return tan(a); },    0.25, 16.0, false, true);
	run("tan",   [](const L& x) { return tan(x); },   [](const E& a) { return tan(a); },    4.0, far,  true, true);
	run("asin",  [](const L& x) { return asin(x); },  [](const E& a) { return asin(a); },  -30.0, 0.0, true, true);
	run("acos",  [](const L& x) { return acos(x); },  [](const E& a) { return acos(a); },  -30.0, 0.0, true, true);
	run("atan",  [](const L& x) { return atan(x); },  [](const E& a) { return atan(a); },  -30.0, far, true, true);
	run("sinh",  [](const L& x) { return sinh(x); },  [](const E& a) { return sinh(a); },  -30.0, -2.0, true, true);
	run("sinh",  [](const L& x) { return sinh(x); },  [](const E& a) { return sinh(a); },   0.25, 60.0, false, true);
	run("cosh",  [](const L& x) { return cosh(x); },  [](const E& a) { return cosh(a); },   0.25, 60.0, false, true);
	run("tanh",  [](const L& x) { return tanh(x); },  [](const E& a) { return tanh(a); },  -30.0, -2.0, true, true);
	run("tanh",  [](const L& x) { return tanh(x); },  [](const E& a) { return tanh(a); },   0.25, 24.0, false, true);
	run("asinh", [](const L& x) { return asinh(x); }, [](const E& a) { return asinh(a); }, -30.0, far, true, true);
	run("acosh", [](const L& x) { return acosh(x); }, [](const E& a) { return acosh(a); },  0.0, far, true, false);
	run("atanh", [](const L& x) { return atanh(x); }, [](const E& a) { return atanh(a); }, -30.0, 0.0, true, true);
	run("erf",   [](const L& x) { return erf(x); },   [](const E& a) { return erf(a); },   -30.0, -2.0, true, true);
	run("erf",   [](const L& x) { return erf(x); },   [](const E& a) { return erf(a); },    0.25, 6.5, false, true);
	run("erfc",  [](const L& x) { return erfc(x); },  [](const E& a) { return erfc(a); },  -30.0, -2.0, true, true);
	run("erfc",  [](const L& x) { return erfc(x); },  [](const E& a) { return erfc(a); },   0.25, 12.0, false, true);
	run("exp10", [](const L& x) { return exp10(x); }, [](const E& a) { return exp10(a); }, -10.0, 10.0, false, false);
	run("expm1", [](const L& x) { return expm1(x); }, [](const E& a) { return expm1(a); }, -30.0, 3.0, true, true);
	run("log1p", [](const L& x) { return log1p(x); }, [](const E& a) { return log1p(a); }, -30.0, 4.0, true, false);
	run("cot",   [](const L& x) { return cot(x); },   [](const E& a) { return inverse(tan(a)); }, 0.25, 16.0, false, true);
	run("sec",   [](const L& x) { return sec(x); },   [](const E& a) { return inverse(cos(a)); }, 0.25, 16.0, false, true);
	run("csc",   [](const L& x) { return csc(x); },   [](const E& a) { return inverse(sin(a)); }, 0.25, 16.0, false, true);
	return fails;
}

// the encodings nearest k pi/2, where sin, cos and tan cancel the most of their argument
template<typename L>
int VerifyNearHalfPi(const std::string& tag, bool report) {
	int fails = 0;
	const E halfPi = ldexp(atan(one_at(kReferenceBits)), 1);
	const int top = static_cast<int>(std::min(40.0, std::log2(double(L(sw::universal::SpecificValue::maxpos))))) - 2;
	for (int j = 0; j <= top; j += 2) {
		for (const long long m : { 1ll, 2ll, 3ll, 5ll, 7ll }) {
			E k(m); k.set_precision(kReferenceBits);
			const L x = rounded<L>(ldexp(k, j) * halfPi);
			if (x.isnan() || x.iszero() || x.isinf()) continue;
			const E ax = value_of(x);
			if (!check(tag, "sin", x, sin(x), sin(ax), report)) ++fails;
			if (!check(tag, "cos", x, cos(x), cos(ax), report)) ++fails;
			if (!check(tag, "tan", x, tan(x), tan(ax), report)) ++fails;
		}
	}
	return fails;
}

// the encodings next to 1, where asin, acos, acosh and atanh amplify the argument's error
template<typename L>
int VerifyNearOne(const std::string& tag, bool report) {
	int fails = 0;
	for (int64_t j = 1; j <= 64; j *= 2) {
		L up, dn;
		lr::encodeInt(j, false, up);    // 2^(j 2^-rbits), just above 1
		lr::encodeInt(-j, false, dn);   // just below 1
		const E au = value_of(up), ad = value_of(dn);
		if (!check(tag, "asin",  dn, asin(dn),  asin(ad),  report)) ++fails;
		if (!check(tag, "acos",  dn, acos(dn),  acos(ad),  report)) ++fails;
		if (!check(tag, "atanh", dn, atanh(dn), atanh(ad), report)) ++fails;
		if (!check(tag, "acosh", up, acosh(up), acosh(au), report)) ++fails;
	}
	return fails;
}

template<typename L>
int VerifySpecialCases(const std::string& tag, bool report) {
	int fails = 0;
	auto expect = [&](bool ok, const char* what) {
		if (ok) return;
		++fails;
		if (report) std::cout << "FAIL " << tag << ' ' << what << '\n';
	};
	const L zero(0.0), one(1.0);
	expect(sin(zero).iszero(), "sin(0) == 0");
	expect(cos(zero) == one, "cos(0) == 1");
	expect(erf(zero).iszero(), "erf(0) == 0");
	expect(erfc(zero) == one, "erfc(0) == 1");
	expect(tanh(zero).iszero(), "tanh(0) == 0");
	expect(expm1(zero).iszero(), "expm1(0) == 0");
	expect(asin(L(2.0)).isnan(), "asin(2) is NaN");
	expect(acosh(L(0.5)).isnan(), "acosh(0.5) is NaN");
	L nan; nan.setnan();
	expect(erf(nan).isnan(), "erf(NaN) is NaN");
	expect(sin(nan).isnan(), "sin(NaN) is NaN");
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
	std::string test_suite = "lns functions through libm correctly rounded (#2294)";
	std::string test_tag   = "correctly rounded";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);

	using L16 = lns<16, 5, std::uint16_t>;
	using L32 = lns<32, 24, std::uint32_t>;
	using L40 = lns<40, 30, std::uint64_t>;
	using L48 = lns<48, 36, std::uint64_t>;
	using L64 = lns<64, 48, std::uint64_t>;
	static_assert(lns_math::fits_double<L40>(), "lns<40,30> evaluates through libm");
	static_assert(!lns_math::fits_double<L64>(), "lns<64,48> evaluates in efloat");

#if MANUAL_TESTING

	nrOfFailedTestCases += VerifyNearHalfPi<L40>("lns<40,30>", true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<L16>("lns<16,5>", reportTestCases), "lns<16,5> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<L32>("lns<32,24>", reportTestCases), "lns<32,24> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<L64>("lns<64,48>", reportTestCases), "lns<64,48> special cases", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<L32>("lns<32,24>", reportTestCases), "lns<32,24> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<L40>("lns<40,30>", reportTestCases), "lns<40,30> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<L16>("lns<16,5>", reportTestCases), "lns<16,5> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<L32>("lns<32,24>", reportTestCases), "lns<32,24> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<L40>("lns<40,30>", reportTestCases), "lns<40,30> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearHalfPi<L48>("lns<48,36>", reportTestCases), "lns<48,36> near k pi/2", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L16>("lns<16,5>", 20, reportTestCases), "lns<16,5> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L32>("lns<32,24>", 20, reportTestCases), "lns<32,24> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L40>("lns<40,30>", 20, reportTestCases), "lns<40,30> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L48>("lns<48,36>", 20, reportTestCases), "lns<48,36> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L64>("lns<64,48>", 40, reportTestCases), "lns<64,48> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L32>("lns<32,24>", 200, reportTestCases), "lns<32,24> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L40>("lns<40,30>", 200, reportTestCases), "lns<40,30> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L48>("lns<48,36>", 200, reportTestCases), "lns<48,36> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L64>("lns<64,48>", 400, reportTestCases), "lns<64,48> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<L40>("lns<40,30>", 2000, reportTestCases), "lns<40,30> sampled", test_tag);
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
