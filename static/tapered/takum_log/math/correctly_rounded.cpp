// correctly_rounded.cpp: takum_log's exp, log and pow families are correctly rounded in the log domain
//
// A takum_log stores |v| = sqrt(e)^l and rounds a value to the encoding whose l is nearest
// L = 2 ln|v|. Its exp, log and pow families computed a double and converted it: takum_log<64,3>
// carries 59 fraction bits in l, 6 more than a double holds, so its log lost the low bits of l
// before the logarithm was taken, and its exp lost them in the argument's value. Even where l fits
// a double the result was rounded without knowing how near a rounding boundary it lay (#2286).
// They now compute L with a checked double fast path and efloat behind it
// (takum/math/takum_log_engine.hpp).
//
// Verified here, at 16 to 64 bits:
//   - no neighbour of a result has an l closer to the exact L, computed in efloat at 600 bits from
//     the argument's exact l
//   - log, log2 and log10 next to 1, where the result is small and its own l very negative
//   - log1p next to -1 and to 0, expm1 next to 0, pow with a double and a takum_log exponent
//   - zeros, poles, NaR and saturation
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

using sw::universal::takum_log;
using E = sw::universal::takum_math::efloat_t;
namespace lm = sw::universal::takum_log_math;
constexpr unsigned kReferenceBits = 600;

// the exact l of a nonzero, non-NaR takum_log
template<typename T>
E l_of(const T& t) { return lm::exact_l(sw::universal::to_log_value(t), kReferenceBits); }

// the exact value of x at the reference precision
template<typename T>
E value_of(const T& x) {
	if (x.iszero()) { E z(0); z.set_precision(kReferenceBits); return z; }
	E v = lm::magnitude(x, kReferenceBits);
	return x.sign() ? -v : v;
}

// the exact result's log value and sign
struct Ref { E L; bool negative; bool zero; };
Ref ref_of(const E& r) {
	if (r.iszero()) return { E(0), false, true };
	return { ldexp(log(abs(r)), 1), r.sign() < 0, false };
}

// is t the takum_log of ref: the right sign, and no neighbour's l closer to L
template<typename T>
bool nearest(const T& t, const Ref& ref) {
	if (t.isnar()) return false;
	if (ref.zero) return t.iszero();
	if (t.iszero() || (t.sign() != ref.negative)) return false;
	const E d = abs(l_of(t) - ref.L);
	const E noise = ldexp(E(1), -500);   // far below any rounding error, far above the reference's
	for (int dir : { +1, -1 }) {
		T n = t;
		if (dir > 0) ++n; else --n;
		if (n.isnar() || n.iszero() || n.sign() != t.sign() || n == t) continue;
		const E dn = abs(l_of(n) - ref.L);
		if (dn < d - noise) return false;   // the neighbour is closer
		// a tie: an exact L on a midpoint (pow with a dyadic exponent) rounds to the even
		// encoding, whose last bit is 0 (two's complement negation keeps the parity)
		if (!(d + noise < dn) && (t.raw_bits() & 1ull) != 0ull) return false;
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

template<typename T, typename F, typename G>
int VerifyFunction(const std::string& tag, const char* name, F&& f, G&& g, double lo, double hi, bool logscale, bool negate,
                   unsigned samples, bool report) {
	std::mt19937_64 rng(2286);
	std::uniform_real_distribution<double> u(lo, hi);
	int fails = 0;
	for (unsigned i = 0; i < samples; ++i) {
		double v = logscale ? std::exp2(u(rng)) : u(rng);
		if (negate) v = -v;
		const T x = full<T>(v, rng);
		const T y = f(x);
		const Ref ref = ref_of(g(value_of(x)));
		if (!nearest(y, ref)) {
			++fails;
			if (report) std::cout << "FAIL " << tag << ' ' << name << '(' << x << ") = " << y << '\n';
		}
	}
	return fails;
}

// pow(x, y) for a double y over every encoding: the exact result's log value is y l, so the
// reference is exact, and a dyadic y puts some L exactly on a midpoint. Where l is exact in a
// double, pow tries a double y l first (#2324); the ties and the L next to a boundary must still
// come out as the exact L rounded once.
template<typename T>
int VerifyPowDoubleExhaustive(const std::string& tag, bool report) {
	static_assert(T::nbits <= 20, "exhaustive");
	int fails = 0;
	long checked = 0;
	for (double y : { 2.5, -0.375, 1.37, 3.0, -7.0, 0.1, 0.5 }) {
		const bool integer = (std::trunc(y) == y);
		E ey(y); ey.set_precision(kReferenceBits);
		T x;
		for (std::uint64_t p = 0; p < (1ull << T::nbits); ++p) {
			x.setbits(p);
			if (x.isnar() || x.iszero()) continue;
			if (x.sign() && !integer) continue;
			const bool negative = x.sign() && std::fmod(std::fabs(y), 2.0) == 1.0;
			const Ref ref{ ey * l_of(x), negative, false };
			++checked;
			const T got = pow(x, y);
			if (!nearest(got, ref)) {
				++fails;
				if (report && fails < 10) std::cout << "FAIL " << tag << " pow(" << x << ", " << y << ") = " << got << '\n';
			}
		}
	}
	if (report) std::cout << "  " << tag << " pow(x, double) exhaustive: " << checked << " results\n";
	return fails;
}

template<typename T>
int VerifyCorrectRounding(const std::string& tag, unsigned n, bool report) {
	int fails = 0;
	E ln2(2); ln2.set_precision(kReferenceBits); ln2 = log(ln2);
	E ln10(10); ln10.set_precision(kReferenceBits); ln10 = log(ln10);
	fails += VerifyFunction<T>(tag, "exp",   [](const T& x) { return exp(x); },   [](const E& v) { return exp(v); },   -40.0, 40.0, false, false, n, report);
	fails += VerifyFunction<T>(tag, "exp2",  [](const T& x) { return exp2(x); },  [](const E& v) { return exp2(v); },  -60.0, 60.0, false, false, n, report);
	fails += VerifyFunction<T>(tag, "exp10", [](const T& x) { return exp10(x); }, [](const E& v) { return exp10(v); }, -18.0, 18.0, false, false, n, report);
	fails += VerifyFunction<T>(tag, "expm1", [](const T& x) { return expm1(x); }, [](const E& v) { return expm1(v); }, -30.0, 3.0, true, false, n, report);
	fails += VerifyFunction<T>(tag, "expm1-",[](const T& x) { return expm1(x); }, [](const E& v) { return expm1(v); }, -30.0, 3.0, true, true, n, report);
	fails += VerifyFunction<T>(tag, "log",   [](const T& x) { return log(x); },   [](const E& v) { return log(v); },   -60.0, 60.0, true, false, n, report);
	fails += VerifyFunction<T>(tag, "log~1", [](const T& x) { return log(x); },   [](const E& v) { return log(v); },   0.999, 1.001, false, false, n, report);
	fails += VerifyFunction<T>(tag, "log2",  [](const T& x) { return log2(x); },  [&](const E& v) { return log(v) / ln2; },  -60.0, 60.0, true, false, n, report);
	fails += VerifyFunction<T>(tag, "log10", [](const T& x) { return log10(x); }, [&](const E& v) { return log(v) / ln10; }, 0.99, 1.01, false, false, n, report);
	fails += VerifyFunction<T>(tag, "log1p", [](const T& x) { return log1p(x); }, [](const E& v) { return log1p(v); }, -30.0, 4.0, true, false, n, report);
	fails += VerifyFunction<T>(tag, "log1p-",[](const T& x) { return log1p(x); }, [](const E& v) { return log1p(v); }, 0.01, 0.999, false, true, n, report);
	{
		const T y(-2.75);
		const E yv = value_of(y);
		fails += VerifyFunction<T>(tag, "pow(x,y)", [&](const T& x) { return pow(x, y); }, [&](const E& v) { return pow(v, yv); }, -10.0, 10.0, true, false, n, report);
		fails += VerifyFunction<T>(tag, "pow(x,2.5)", [](const T& x) { return pow(x, 2.5); }, [](const E& v) { E e(2.5); e.set_precision(kReferenceBits); return pow(v, e); }, -10.0, 10.0, true, false, n, report);
		fails += VerifyFunction<T>(tag, "pow(-x,3.0)", [](const T& x) { return pow(x, 3.0); }, [](const E& v) { return v * v * v; }, -6.0, 6.0, true, true, n, report);
	}
	return fails;
}

// next to 1 for log, log2 and log10, and next to 0 for log1p and expm1
template<typename T>
int VerifyNearOneAndZero(const std::string& tag, bool report) {
	int fails = 0;
	auto check = [&](const T& y, const E& exact, const char* name, const T& x) {
		if (nearest(y, ref_of(exact))) return;
		++fails;
		if (report) std::cout << "FAIL " << tag << ' ' << name << '(' << x << ") = " << y << '\n';
	};
	E ln2(2); ln2.set_precision(kReferenceBits); ln2 = log(ln2);
	E ln10(10); ln10.set_precision(kReferenceBits); ln10 = log(ln10);
	T up(1.0), dn(1.0);
	for (int k = 0; k < 8; ++k) {
		++up; --dn;
		for (const T& x : { up, dn }) {
			const E v = value_of(x);
			check(log(x), log(v), "log", x);
			check(log2(x), log(v) / ln2, "log2", x);
			check(log10(x), log(v) / ln10, "log10", x);
		}
		check(log1p(-dn), log1p(-value_of(dn)), "log1p(-x)", -dn);   // next to -1, from above
	}
	// exact midpoints: sqrt(x) = x^0.5 halves l, and x^2.5 scales it by 5/2, so for x = 1 + k ulps
	// with k odd the result's l lies halfway between two encodings: ties to even
	T x1(1.0);
	for (int k = 1; k <= 8; ++k) {
		++x1;
		const E v = value_of(x1);
		E half(0.5), five_halves(2.5);
		half.set_precision(kReferenceBits); five_halves.set_precision(kReferenceBits);
		check(pow(x1, 0.5), pow(v, half), "pow(x,0.5)", x1);
		check(pow(x1, 2.5), pow(v, five_halves), "pow(x,2.5)", x1);
	}
	for (int k = 20; k <= 58; k += 6) {
		for (double s : { 1.0, -1.0 }) {
			const T x(s * std::ldexp(1.0, -k));
			const E v = value_of(x);
			check(log1p(x), log1p(v), "log1p", x);
			check(expm1(x), expm1(v), "expm1", x);
		}
	}
	return fails;
}

template<typename T>
int VerifySpecialCases(const std::string& tag, bool report) {
	using sw::universal::SpecificValue;
	int fails = 0;
	auto expect = [&](bool ok, const char* what) {
		if (ok) return;
		++fails;
		if (report) std::cout << "FAIL " << tag << ' ' << what << '\n';
	};
	const T maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos), nar(SpecificValue::nar);
	expect(exp(T(0.0)) == T(1.0),           "exp(0) == 1");
	expect(log(T(1.0)).iszero(),            "log(1) == 0");
	expect(log2(T(1.0)).iszero(),           "log2(1) == 0");
	expect(expm1(T(0.0)).iszero(),          "expm1(0) == 0");
	expect(log1p(T(0.0)).iszero(),          "log1p(0) == 0");
	expect(log(T(0.0)).isnar(),             "log(0) is NaR");
	expect(log(T(-2.0)).isnar(),            "log(-2) is NaR");
	expect(log1p(T(-1.0)).isnar(),          "log1p(-1) is NaR");
	expect(log1p(T(-2.0)).isnar(),          "log1p(-2) is NaR");
	expect(exp(nar).isnar(),                "exp(NaR) is NaR");
	expect(exp(T(800.0)) == maxpos,         "exp(800) is maxpos");
	expect(exp(T(-800.0)) == minpos,        "exp(-800) is minpos");
	expect(pow(T(10.0), T(400.0)) == maxpos, "pow(10, 400) is maxpos");
	expect(pow(T(-2.0), T(2.5)).isnar(),    "pow(-2, 2.5) is NaR");
	expect(pow(T(-2.0), 2.5).isnar(),       "pow(-2, 2.5 double) is NaR");
	expect(pow(T(0.0), T(-1.0)).isnar(),    "pow(0, -1) is NaR");
	expect(pow(T(0.0), T(2.0)).iszero(),    "pow(0, 2) is 0");
	expect(pow(T(3.0), T(0.0)) == T(1.0),   "pow(3, 0) == 1");
	expect(pow(T(-3.0), T(1.0)) == T(-3.0), "pow(-3, 1) == -3");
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

// trunc, floor, ceil, round and frac take shortcuts where l exceeds a double (takum/math/exact_rounding.hpp
// integral_shortcut and frac_log): past characteristic 2 (nbits - 2) x is its own rounding, |x| < 1
// rounds to 0 or +-1 with round deciding at the encoding next to 1/2, and the fraction of |x| < 1 is x.
// Each boundary's both sides, against the exact rounding of the stored value, compared exactly (#2371).
template<typename T>
int VerifyIntegralShortcuts(const std::string& tag, bool report) {
	static_assert(sw::universal::takum_exact::log_exceeds_double<T>, "the shortcuts run where l exceeds a double");
	using sw::universal::takum_wide_range::characteristic;
	int fails = 0;
	E half(1); half.set_precision(kReferenceBits); half = ldexp(half, -1);
	auto check = [&](const T& x) {
		const E v = value_of(x);
		const E av = abs(v);
		E rounded = floor(av + half);
		if (v.sign() < 0) rounded = -rounded;
		struct Case { const char* name; T got; E exact; };
		for (const Case& c : { Case{ "trunc", trunc(x), trunc(v) }, Case{ "floor", floor(x), floor(v) }, Case{ "ceil", ceil(x), ceil(v) },
		                       Case{ "round", round(x), rounded }, Case{ "frac", frac(x), v - trunc(v) } }) {
			if (!nearest(c.got, ref_of(c.exact))) {
				++fails;
				if (report && fails < 20) std::cout << "FAIL " << tag << ' ' << c.name << '(' << x << ") = " << c.got << " (characteristic " << characteristic(abs(x)) << ")\n";
			}
		}
	};
	// both sides of characteristic 2 (nbits - 2): its first and last encodings, and those of the next
	const std::int64_t boundary = 2 * (static_cast<std::int64_t>(T::nbits) - 2);
	int seen[2] = { 0, 0 };
	for (std::int64_t c : { boundary, boundary + 1 }) {
		for (double t : { 0.0, 1.0 }) {
			T x(std::exp((static_cast<double>(c) + t) / 2.0));
			for (int k = -3; k <= 3; ++k) {
				T y = x;
				for (int i = 0; i < (k < 0 ? -k : k); ++i) { if (k < 0) --y; else ++y; }
				const std::int64_t cy = characteristic(y);
				if (cy == boundary) ++seen[0];
				if (cy == boundary + 1) ++seen[1];
				check(y);
				check(-y);
			}
		}
	}
	if (seen[0] == 0 || seen[1] == 0) {
		++fails;
		if (report) std::cout << "FAIL " << tag << " the probes missed characteristic " << boundary << " or " << boundary + 1 << '\n';
	}
	// round at the encoding next to 1/2 and its neighbours, and |x| < 1 of both signs
	const T h(0.5);
	for (int k = -3; k <= 3; ++k) {
		T y = h;
		for (int i = 0; i < (k < 0 ? -k : k); ++i) { if (k < 0) --y; else ++y; }
		check(y);
		check(-y);
	}
	T below_one(1);
	--below_one;
	for (const T x : { T(0.3), T(0.75), T(1.0e-30), below_one, T(1), T(1.5), T(2.5) }) {
		check(x);
		check(-x);
	}
	return fails;
}

int main()
try {
	using namespace sw::universal;
	std::string test_suite = "takum_log exp, log and pow correctly rounded in the log domain (#2286)";
	std::string test_tag   = "correctly rounded";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);

	static_assert(takum_log_math::double_fast_path<takum_log<48, 3, std::uint64_t>>, "takum_log<48,3> tries libm first");
	static_assert(!takum_log_math::double_fast_path<takum_log<64, 3, std::uint64_t>>, "takum_log<64,3> evaluates in efloat only");

	using T16 = takum_log<16, 3, std::uint16_t>;
	using T32 = takum_log<32, 3, std::uint32_t>;
	using T48 = takum_log<48, 3, std::uint64_t>;
	using T56 = takum_log<56, 3, std::uint64_t>;
	using T64 = takum_log<64, 3, std::uint64_t>;

#if MANUAL_TESTING

	nrOfFailedTestCases += VerifyNearOneAndZero<T64>("takum_log<64,3>", true);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyIntegralShortcuts<T64>("takum_log<64,3>", reportTestCases), "takum_log<64,3> trunc floor ceil round frac shortcuts", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<T16>("takum_log<16,3>", reportTestCases), "takum_log<16,3> special", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPowDoubleExhaustive<T16>("takum_log<16,3>", reportTestCases), "takum_log<16,3> pow(x, double)", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<T32>("takum_log<32,3>", reportTestCases), "takum_log<32,3> special", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<T48>("takum_log<48,3>", reportTestCases), "takum_log<48,3> special", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<T64>("takum_log<64,3>", reportTestCases), "takum_log<64,3> special", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOneAndZero<T64>("takum_log<64,3>", reportTestCases), "takum_log<64,3> near 1 and 0", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyNearOneAndZero<T48>("takum_log<48,3>", reportTestCases), "takum_log<48,3> near 1 and 0", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum_log<64,3>", 40, reportTestCases), "takum_log<64,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T56>("takum_log<56,3>", 20, reportTestCases), "takum_log<56,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T48>("takum_log<48,3>", 200, reportTestCases), "takum_log<48,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T32>("takum_log<32,3>", 100, reportTestCases), "takum_log<32,3> sampled", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T16>("takum_log<16,3>", 100, reportTestCases), "takum_log<16,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum_log<64,3>", 400, reportTestCases), "takum_log<64,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T48>("takum_log<48,3>", 2000, reportTestCases), "takum_log<48,3> sampled", test_tag);
#endif
#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyCorrectRounding<T64>("takum_log<64,3>", 4000, reportTestCases), "takum_log<64,3> sampled", test_tag);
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
