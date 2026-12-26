// correctly_rounded.cpp: the exp, log and pow families of takum are correctly rounded at every width
//
// A takum's exp, log and pow evaluated in double and converted the result. takum<64,3> carries 60
// bits near 1: its exp lost the low bits of the result, and its log lost the low bits of the
// argument too. log(1 + 2^-59) came back 0, because double(1 + 2^-59) is 1 (#2280). Narrower takums
// were off by one encoding on rare arguments: takum<48,3> log2 missed 2 of 400 samples. libm now
// tries first only where a double holds the argument exactly, its result is checked against libm's
// error bound, and efloat decides the rest (takum/math/efloat_engine.hpp).
//
// Verified here:
//   - the result of each function is the takum nearest the exact value: neither neighbour of the
//     result is closer to a reference computed in efloat at 600 bits, at 16 to 64 bits
//   - the hard case near 1: log, log2 and log10 of the takums next to 1, and log1p and expm1 next
//     to 0
//   - saturation, the genuine zeros and the poles are unchanged, and NaR propagates through pow
//   - pow with a negative integer and with a double exponent
//   - which widths try libm first: takum<57,3> does, takum<58,3> and wider do not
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

template<typename T>
E exact(const T& t) { return sw::universal::takum_math::argument(t, kReferenceBits); }

// is t the takum nearest ref? neither neighbour may be closer
template<typename T>
bool nearest(const T& t, const E& ref) {
	using sw::universal::SpecificValue;
	if (t.isnar()) return false;
	const E d = abs(exact(t) - ref);
	if (!(t == T(SpecificValue::maxpos))) { T up = t; ++up; if (!up.isnar() && abs(exact(up) - ref) < d) return false; }
	if (!(t == T(SpecificValue::maxneg))) { T dn = t; --dn; if (!dn.isnar() && abs(exact(dn) - ref) < d) return false; }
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

template<typename T, typename F, typename G>
int VerifyFunction(const std::string& tag, const char* name, F&& f, G&& reference, double lo, double hi, bool logscale,
                   unsigned samples, bool reportTestCases) {
	std::mt19937_64 rng(2280);
	std::uniform_real_distribution<double> u(lo, hi);
	int fails = 0;
	for (unsigned i = 0; i < samples; ++i) {
		const double v = logscale ? std::exp2(u(rng)) : u(rng);
		const T x = full<T>(v, rng);
		const T y = f(x);
		E ax = exact(x);
		const E ref = reference(ax);
		if (!nearest(y, ref)) {
			++fails;
			if (reportTestCases) std::cout << "FAIL " << tag << ' ' << name << '(' << x << ") = " << y << ", exact " << double(ref) << '\n';
		}
	}
	return fails;
}

template<typename T>
int VerifyCorrectRounding(const std::string& tag, unsigned samples, bool reportTestCases) {
	auto R = [](auto g) { return [g](E& ax) { ax.set_precision(kReferenceBits); return g(ax); }; };
	int fails = 0;
	fails += VerifyFunction<T>(tag, "exp",   [](const T& x) { return exp(x); },   R([](const E& a) { return exp(a); }),   -40.0, 40.0, false, samples, reportTestCases);
	fails += VerifyFunction<T>(tag, "exp2",  [](const T& x) { return exp2(x); },  R([](const E& a) { return exp2(a); }),  -60.0, 60.0, false, samples, reportTestCases);
	fails += VerifyFunction<T>(tag, "exp10", [](const T& x) { return exp10(x); }, R([](const E& a) { return exp10(a); }), -18.0, 18.0, false, samples, reportTestCases);
	fails += VerifyFunction<T>(tag, "expm1", [](const T& x) { return expm1(x); }, R([](const E& a) { return expm1(a); }), -30.0, 0.0, true,  samples, reportTestCases);
	fails += VerifyFunction<T>(tag, "log",   [](const T& x) { return log(x); },   R([](const E& a) { return log(a); }),   -60.0, 60.0, true,  samples, reportTestCases);
	fails += VerifyFunction<T>(tag, "log",   [](const T& x) { return log(x); },   R([](const E& a) { return log(a); }),   0.999, 1.001, false, samples, reportTestCases);
	fails += VerifyFunction<T>(tag, "log2",  [](const T& x) { return log2(x); },  R([](const E& a) { return log2(a); }),  0.99, 1.01, false, samples, reportTestCases);
	fails += VerifyFunction<T>(tag, "log10", [](const T& x) { return log10(x); }, R([](const E& a) { return log10(a); }), -60.0, 60.0, true,  samples, reportTestCases);
	fails += VerifyFunction<T>(tag, "log1p", [](const T& x) { return log1p(x); }, R([](const E& a) { return log1p(a); }), -30.0, 0.0, true,  samples, reportTestCases);
	// pow with a non-integer and an integer exponent
	{
		const T y(-2.75);
		fails += VerifyFunction<T>(tag, "pow(x,-2.75)", [&](const T& x) { return pow(x, y); },
			[&](E& ax) { ax.set_precision(kReferenceBits); E ey = exact(y); return pow(ax, ey); }, -10.0, 10.0, true, samples, reportTestCases);
		fails += VerifyFunction<T>(tag, "pow(x,7)", [](const T& x) { return pow(x, 7); },
			[](E& ax) { ax.set_precision(kReferenceBits); return pow(ax, 7); }, -6.0, 6.0, true, samples, reportTestCases);
		// a negative integer and a double exponent (#2324)
		fails += VerifyFunction<T>(tag, "pow(x,-5)", [](const T& x) { return pow(x, -5); },
			[](E& ax) { ax.set_precision(kReferenceBits); return pow(ax, -5); }, -6.0, 6.0, true, samples, reportTestCases);
		fails += VerifyFunction<T>(tag, "pow(x,1.3125)", [](const T& x) { return pow(x, 1.3125); },
			[](E& ax) { ax.set_precision(kReferenceBits); E ey(1.3125); ey.set_precision(kReferenceBits); return pow(ax, ey); }, -20.0, 20.0, true, samples, reportTestCases);
		fails += VerifyFunction<T>(tag, "pow(x,-0.1)", [](const T& x) { return pow(x, -0.1); },
			[](E& ax) { ax.set_precision(kReferenceBits); E ey(-0.1); ey.set_precision(kReferenceBits); return pow(ax, ey); }, -20.0, 20.0, true, samples, reportTestCases);
	}
	return fails;
}

// the arguments next to 1 (and to 0 for log1p), where a double argument loses every bit that matters
template<typename T>
int VerifyNearOne(const std::string& tag, bool reportTestCases) {
	int fails = 0;
	T up(1.0), dn(1.0);
	for (int k = 0; k < 8; ++k) {
		++up; --dn;
		for (const T& x : { up, dn }) {
			const E ax = exact(x);
			auto check = [&](const T& y, const E& ref, const char* name) {
				if (nearest(y, ref)) return;
				++fails;
				if (reportTestCases) std::cout << "FAIL " << tag << ' ' << name << '(' << x << ") = " << y << ", exact " << double(ref) << '\n';
			};
			check(log(x),   log(ax),   "log");
			check(log2(x),  log2(ax),  "log2");
			check(log10(x), log10(ax), "log10");
			if (log(x).iszero()) { ++fails; if (reportTestCases) std::cout << "FAIL " << tag << " log(" << x << ") is 0\n"; }
		}
	}
	for (int k = 20; k <= 58; k += 6) {   // 2^-k, the takum above it, and -2^-k
		const T x(std::ldexp(1.0, -k));
		T xp = x; ++xp;
		for (const T& v : { x, xp, T(-std::ldexp(1.0, -k)) }) {
			const E av = exact(v);
			if (!nearest(log1p(v), log1p(av))) {
				++fails;
				if (reportTestCases) std::cout << "FAIL " << tag << " log1p(" << v << ") = " << log1p(v) << '\n';
			}
			if (!nearest(expm1(v), expm1(av))) {
				++fails;
				if (reportTestCases) std::cout << "FAIL " << tag << " expm1(" << v << ") = " << expm1(v) << '\n';
			}
		}
	}
	return fails;
}

template<typename T>
int VerifySaturationKept(const std::string& tag, bool reportTestCases) {
	using sw::universal::SpecificValue;
	int fails = 0;
	auto expect = [&](const T& got, const T& want, const char* what) {
		if (got.raw_bits() == want.raw_bits()) return;
		++fails;
		if (reportTestCases) std::cout << "FAIL " << tag << ' ' << what << ": got " << got << '\n';
	};
	expect(exp(T(800.0)),  T(SpecificValue::maxpos), "exp(800)");
	expect(exp(T(-800.0)), T(SpecificValue::minpos), "exp(-800)");
	expect(pow(T(10.0), T(400.0)), T(SpecificValue::maxpos), "pow(10, 400)");
	expect(exp(T(0.0)), T(1.0), "exp(0)");
	expect(log(T(1.0)), T(0.0), "log(1)");
	if (!log(T(0.0)).isnar())  { ++fails; if (reportTestCases) std::cout << "FAIL " << tag << " log(0) must be NaR\n"; }
	if (!log(T(-1.0)).isnar()) { ++fails; if (reportTestCases) std::cout << "FAIL " << tag << " log(-1) must be NaR\n"; }
	if (!exp(T(SpecificValue::nar)).isnar()) { ++fails; if (reportTestCases) std::cout << "FAIL " << tag << " exp(NaR) must be NaR\n"; }
	// NaR propagates through every pow overload, also to the power 0 (#2324: pow(NaR, 0) was 1)
	{
		const T nar(SpecificValue::nar);
		auto must_be_nar = [&](const T& got, const char* what) {
			if (got.isnar()) return;
			++fails;
			if (reportTestCases) std::cout << "FAIL " << tag << ' ' << what << " must be NaR, got " << got << '\n';
		};
		must_be_nar(pow(nar, T(0.0)), "pow(NaR, T(0))");
		must_be_nar(pow(nar, 0),      "pow(NaR, 0)");
		must_be_nar(pow(nar, 0.0),    "pow(NaR, 0.0)");
		must_be_nar(pow(nar, T(2.0)), "pow(NaR, T(2))");
		must_be_nar(pow(nar, 3),      "pow(NaR, 3)");
		must_be_nar(pow(nar, 1.5),    "pow(NaR, 1.5)");
		must_be_nar(pow(T(2.0), nar), "pow(2, NaR)");
		expect(pow(T(3.0), T(0.0)), T(1.0), "pow(3, T(0))");
		expect(pow(T(3.0), 0),      T(1.0), "pow(3, 0)");
		expect(pow(T(3.0), 0.0),    T(1.0), "pow(3, 0.0)");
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
	std::string test_suite = "takum exp, log and pow correctly rounded past double's precision (#2280)";
	std::string test_tag   = "correctly rounded";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);

	static_assert(takum_math::double_fast_path<takum<57, 3, std::uint64_t>>, "takum<57,3> tries libm first: a double holds its arguments");
	static_assert(!takum_math::double_fast_path<takum<58, 3, std::uint64_t>>, "takum<58,3> evaluates in efloat only");
	static_assert(!takum_math::double_fast_path<takum<64, 3, std::uint64_t>>, "takum<64,3> evaluates in efloat only");

#if MANUAL_TESTING

	nrOfFailedTestCases += VerifyNearOne<takum<64, 3, std::uint64_t>>("takum<64,3>", true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;

#else

	using T56 = takum<56, 3, std::uint64_t>;
	using T64 = takum<64, 3, std::uint64_t>;

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<T64>("takum<64,3>", reportTestCases), "takum<64,3> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<T56>("takum<56,3>", reportTestCases), "takum<56,3> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOne<takum<48, 3, std::uint64_t>>("takum<48,3>", reportTestCases), "takum<48,3> near 1", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySaturationKept<T64>("takum<64,3>", reportTestCases), "takum<64,3> saturation", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySaturationKept<T56>("takum<56,3>", reportTestCases), "takum<56,3> saturation", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySaturationKept<takum<48, 3, std::uint64_t>>("takum<48,3>", reportTestCases), "takum<48,3> saturation", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySaturationKept<takum<32, 3, std::uint32_t>>("takum<32,3>", reportTestCases), "takum<32,3> saturation", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySaturationKept<takum<16, 3, std::uint16_t>>("takum<16,3>", reportTestCases), "takum<16,3> saturation", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum<64,3>", 40, reportTestCases), "takum<64,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T56>("takum<56,3>", 20, reportTestCases), "takum<56,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<takum<48, 3, std::uint64_t>>("takum<48,3>", 400, reportTestCases), "takum<48,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<takum<32, 3, std::uint32_t>>("takum<32,3>", 100, reportTestCases), "takum<32,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<takum<16, 3, std::uint16_t>>("takum<16,3>", 100, reportTestCases), "takum<16,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum<64,3>", 400, reportTestCases), "takum<64,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T56>("takum<56,3>", 400, reportTestCases), "takum<56,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum<64,3>", 4000, reportTestCases), "takum<64,3> sampled", test_tag);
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
