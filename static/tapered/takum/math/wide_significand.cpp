// wide_significand.cpp: trunc, floor, ceil, round, frac, fmod, remainder and hypot where a double cannot hold the takum
//
// takum<64,3> carries 60 significand bits and takum_log<64,3> 59 fraction bits of l, more than a
// double's 53. These functions evaluated f(double(x)) wherever the RANGE fits a double, so they lost
// the low bits (#2335):
//
//   x = takum<64,3>(2^40) - takum<64,3>(2^-15)    trunc(x) = 2^40 (expected 2^40 - 1)
//                                                 frac(x) = fmod(x, 1) = 0 (expected 1 - 2^-15)
//   hypot(1 + 2^-58, 0)                           != 1 + 2^-58
//
// Each function is checked here against an efloat reference at 1200 to 2000 bits, computed from
// the encoding's exact value by a different route than the implementation: the linear takum's
// integer rounding is done by efloat's trunc/floor/ceil/round, not by integer shifts, and fmod by
// an exact quotient instead of modular exponentiation. The takum_log references form v = e^(l/2)
// at 1000 bits and round the result once.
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

using namespace sw::universal;
using E = takum_math::efloat_t;
using takum_wide_range::integral_mode;

const char* mode_name(integral_mode m) {
	switch (m) {
	case integral_mode::trunc: return "trunc";
	case integral_mode::floor: return "floor";
	case integral_mode::ceil:  return "ceil";
	default:                   return "round";
	}
}

template<typename T>
T apply(const T& x, integral_mode m) {
	switch (m) {
	case integral_mode::trunc: return trunc(x);
	case integral_mode::floor: return floor(x);
	case integral_mode::ceil:  return ceil(x);
	default:                   return round(x);
	}
}

E apply(const E& v, integral_mode m) {
	switch (m) {
	case integral_mode::trunc: return trunc(v);
	case integral_mode::floor: return floor(v);
	case integral_mode::ceil:  return ceil(v);
	default:                   return round(v);
	}
}

// ---------------------------------------------------------------------------------------------
// references
// ---------------------------------------------------------------------------------------------

// the linear takum nearest v (one rounding)
template<typename T>
T linear_round(const E& v) { T t; return takum_math::from_efloat(t, v); }

// x's exact value at P bits
template<typename T>
E linear_value(const T& x, unsigned P) { return takum_math::argument(x, P); }

// the takum_log nearest a value r
template<typename TL>
TL log_round(const E& r) {
	TL t;
	if (r.iszero()) { t.setzero(); return t; }
	return takum_log_math::encode<TL>(ldexp(log(abs(r)), 1), r.sign() < 0);
}

template<typename TL>
E log_value(const TL& x, unsigned P) {
	if (x.iszero()) { E z(0); z.set_precision(P); return z; }
	E v = takum_log_math::magnitude(abs(x), P);
	return x.sign() ? -v : v;
}

// x mod y and the IEEE remainder of exact x, y at P bits, by the quotient: q = x / y holds every
// integer bit at P bits, since |q| < 2^(P/2)
E fmod_ref(const E& x, const E& y, bool ieee) {
	const E q = x / y;
	E n = trunc(q);
	if (ieee) {
		E f = abs(q - n);
		E half(1); half.set_precision(q.get_precision()); half = ldexp(half, -1);
		const E two(2);
		// round half to even: n's parity from n / 2
		const bool odd = !(trunc(n / two) * two == n);
		if (f > half || (f == half && odd)) {
			E one(1); one.set_precision(q.get_precision());
			n = (q.sign() < 0) ? n - one : n + one;
		}
	}
	return x - n * y;
}

// ---------------------------------------------------------------------------------------------
// samples: values with every significand bit in use, and integers and half-integers next to them
// ---------------------------------------------------------------------------------------------
template<typename T>
std::vector<T> samples(std::mt19937_64& rng, int count, int minc, int maxc) {
	std::vector<T> out;
	using Codec = typename T::Codec;
	while (static_cast<int>(out.size()) < count) {
		T x; x.setbits(rng() & Codec::nbits_mask());
		if (x.isnar() || x.iszero()) continue;
		const int64_t c = Codec::characteristic_of(x.magnitude_bits());
		if (c < minc || c > maxc) continue;
		out.push_back(x);
	}
	return out;
}

// ---------------------------------------------------------------------------------------------
// the reported cases
// ---------------------------------------------------------------------------------------------
template<typename T>
int VerifyReportedCases(bool report) {
	int fails = 0;
	auto check = [&](bool ok, const std::string& what) { if (!ok) { ++fails; if (report) std::cout << "FAIL " << what << '\n'; } };
	const T x = T(std::ldexp(1.0, 40)) - T(std::ldexp(1.0, -15));
	const T below = T(std::ldexp(1.0, 40)) - T(1.0);
	const T fraction = T(1.0) - T(std::ldexp(1.0, -15));
	check(trunc(x) == below, "trunc(2^40 - 2^-15) == 2^40 - 1");
	check(floor(x) == below, "floor(2^40 - 2^-15) == 2^40 - 1");
	check(ceil(x) == T(std::ldexp(1.0, 40)), "ceil(2^40 - 2^-15) == 2^40");
	check(round(x) == T(std::ldexp(1.0, 40)), "round(2^40 - 2^-15) == 2^40");
	check(frac(x) == fraction, "frac(2^40 - 2^-15) == 1 - 2^-15");
	check(fmod(x, T(1.0)) == fraction, "fmod(2^40 - 2^-15, 1) == 1 - 2^-15");
	check(remainder(x, T(1.0)) == -T(std::ldexp(1.0, -15)), "remainder(2^40 - 2^-15, 1) == -2^-15");
	const T e = T(1.0) + T(std::ldexp(1.0, -58));
	check(hypot(e, T(0.0)) == e, "hypot(1 + 2^-58, 0) == 1 + 2^-58");
	check(hypot(-e, T(0.0)) == e, "hypot(-(1 + 2^-58), 0) == 1 + 2^-58");
	check(hypot(T(3.0), T(4.0)) == T(5.0), "hypot(3, 4) == 5");
	return fails;
}

// round's halfway cases go away from zero (#2360: random samples are never exactly halfway, and
// rounding the tie to the integer below passed level 1). 2^40 + 1/2 needs 42 significand bits, past
// double's tie handling at the takum's precision.
template<typename T>
int VerifyRoundHalfway(bool report) {
	int fails = 0;
	auto check = [&](bool ok, const std::string& what) { if (!ok) { ++fails; if (report) std::cout << "FAIL " << type_tag(T()) << ' ' << what << '\n'; } };
	check(round(T(0.5)) == T(1.0) && round(T(-0.5)) == T(-1.0), "round(+-0.5) == +-1");
	check(round(T(1.5)) == T(2.0) && round(T(-1.5)) == T(-2.0), "round(+-1.5) == +-2");
	check(round(T(2.5)) == T(3.0) && round(T(-2.5)) == T(-3.0), "round(+-2.5) == +-3");
	for (int k : { 20, 30, 40 }) {
		const T a = T(std::ldexp(1.0, k));
		const T half = a + T(0.5);
		check(round(half) == a + T(1.0) && round(-half) == -(a + T(1.0)), "round(2^" + std::to_string(k) + " + 1/2) == 2^k + 1");
		check(round(a + T(0.25)) == a && round(a + T(0.75)) == a + T(1.0), "round(2^" + std::to_string(k) + " + 1/4, + 3/4)");
	}
	return fails;
}

// ---------------------------------------------------------------------------------------------
// linear takum
// ---------------------------------------------------------------------------------------------
template<typename T>
int VerifyLinearIntegral(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	const auto xs = samples<T>(rng, count, -6, 70);
	for (const T& x : xs) {
		const E v = linear_value(x, 256);
		for (integral_mode m : { integral_mode::trunc, integral_mode::floor, integral_mode::ceil, integral_mode::round }) {
			const T got = apply(x, m), want = linear_round<T>(apply(v, m));
			if (!(got == want)) { ++fails; if (report) std::cout << "FAIL " << mode_name(m) << '(' << to_binary(x) << ") = " << got << ", expected " << want << '\n'; }
		}
		const T fgot = frac(x), fwant = linear_round<T>(v - trunc(v));
		if (!(fgot == fwant)) { ++fails; if (report) std::cout << "FAIL frac(" << to_binary(x) << ") = " << fgot << ", expected " << fwant << '\n'; }
	}
	return fails;
}

template<typename T>
int VerifyLinearFmod(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	const auto xs = samples<T>(rng, count, -10, 80);
	const auto ys = samples<T>(rng, count, -10, 40);
	for (size_t i = 0; i < xs.size(); ++i) {
		const T& x = xs[i];
		const T& y = ys[i];
		const E vx = linear_value(x, 1200), vy = linear_value(y, 1200);
		const T fg = fmod(x, y), fw = linear_round<T>(fmod_ref(vx, vy, false));
		const T rg = remainder(x, y), rw = linear_round<T>(fmod_ref(vx, vy, true));
		if (!(fg == fw)) { ++fails; if (report) std::cout << "FAIL fmod(" << to_binary(x) << ", " << to_binary(y) << ")\n"; }
		if (!(rg == rw)) { ++fails; if (report) std::cout << "FAIL remainder(" << to_binary(x) << ", " << to_binary(y) << ")\n"; }
	}
	return fails;
}

template<typename T>
int VerifyLinearHypot(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	const auto xs = samples<T>(rng, count, -100, 100);
	const auto ys = samples<T>(rng, count, -100, 100);
	for (size_t i = 0; i < xs.size(); ++i) {
		// pair each x with a far and a near y: the near one makes x^2 + y^2 use every bit
		for (const T& y : { ys[i], xs[i] * T(0.75) }) {
			const T& x = xs[i];
			const E vx = linear_value(x, 2000), vy = linear_value(y, 2000);
			const T got = hypot(x, y), want = linear_round<T>(sqrt(vx * vx + vy * vy));
			if (!(got == want)) { ++fails; if (report) std::cout << "FAIL hypot(" << to_binary(x) << ", " << to_binary(y) << ") = " << to_binary(got) << ", expected " << to_binary(want) << '\n'; }
		}
	}
	return fails;
}

// ---------------------------------------------------------------------------------------------
// takum_log
// ---------------------------------------------------------------------------------------------
template<typename TL>
int VerifyLogIntegral(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	const auto xs = samples<TL>(rng, count, -4, 120);   // |v| = e^(l/2): up to 2^86
	for (const TL& x : xs) {
		const E v = log_value(x, 1000);
		for (integral_mode m : { integral_mode::trunc, integral_mode::floor, integral_mode::ceil, integral_mode::round }) {
			const TL got = apply(x, m), want = log_round<TL>(apply(v, m));
			if (!(got == want)) { ++fails; if (report) std::cout << "FAIL takum_log " << mode_name(m) << '(' << to_binary(x) << ")\n"; }
		}
		const TL fgot = frac(x), fwant = log_round<TL>(v - trunc(v));
		if (!(fgot == fwant)) { ++fails; if (report) std::cout << "FAIL takum_log frac(" << to_binary(x) << ")\n"; }
	}
	return fails;
}

template<typename TL>
int VerifyLogFmod(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	const auto xs = samples<TL>(rng, count, -8, 110);
	const auto ys = samples<TL>(rng, count, -8, 60);
	for (size_t i = 0; i < xs.size(); ++i) {
		const TL& x = xs[i];
		const TL& y = ys[i];
		const E vx = log_value(x, 1000), vy = log_value(y, 1000);
		const TL fg = fmod(x, y), fw = log_round<TL>(fmod_ref(vx, vy, false));
		const TL rg = remainder(x, y), rw = log_round<TL>(fmod_ref(vx, vy, true));
		if (!(fg == fw)) { ++fails; if (report) std::cout << "FAIL takum_log fmod(" << to_binary(x) << ", " << to_binary(y) << ")\n"; }
		if (!(rg == rw)) { ++fails; if (report) std::cout << "FAIL takum_log remainder(" << to_binary(x) << ", " << to_binary(y) << ")\n"; }
	}
	return fails;
}

template<typename TL>
int VerifyLogHypot(std::mt19937_64& rng, int count, bool report) {
	int fails = 0;
	const auto xs = samples<TL>(rng, count, -200, 200);
	const auto ys = samples<TL>(rng, count, -200, 200);
	for (size_t i = 0; i < xs.size(); ++i) {
		for (const TL& y : { ys[i], xs[i] * TL(0.75) }) {
			const TL& x = xs[i];
			const E vx = log_value(x, 1000), vy = log_value(y, 1000);
			const TL got = hypot(x, y), want = log_round<TL>(sqrt(vx * vx + vy * vy));
			if (!(got == want)) { ++fails; if (report) std::cout << "FAIL takum_log hypot(" << to_binary(x) << ", " << to_binary(y) << ")\n"; }
		}
	}
	const TL e = TL(1.0) * TL(1.0000000000000002);
	if (!(hypot(e, TL(0.0)) == e)) { ++fails; if (report) std::cout << "FAIL takum_log hypot(x, 0) != x\n"; }
	return fails;
}

// huge values at rbits 4 and 5, where the takum_log exact path meets its precision limits (#2338
// review): rounding a huge x to an integer is x itself, and a quotient past 4096 bits is NaR
// without undefined behaviour on the way
int VerifyLogHugeLimits(bool report) {
	int fails = 0;
	auto check = [&](bool ok, const std::string& what) { if (!ok) { ++fails; if (report) std::cout << "FAIL " << what << '\n'; } };
	using L644 = takum_log<64, 4, std::uint64_t>;
	using L645 = takum_log<64, 5, std::uint64_t>;
	L644 huge;
	huge.setbits(L644::Codec::encode_fraction(4096, 0, 0).magnitude);   // e^2048
	check(!huge.isnar() && !huge.iszero(), "takum_log<64,4> e^2048 is a value");
	check(trunc(huge) == huge, "trunc(e^2048) == e^2048");
	check(floor(huge) == huge, "floor(e^2048) == e^2048");
	check(ceil(huge) == huge, "ceil(e^2048) == e^2048");
	check(round(-huge) == -huge, "round(-e^2048) == -e^2048");
	const L645 maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
	check(fmod(maxpos, minpos).isnar(), "takum_log<64,5> fmod(maxpos, minpos) is NaR");
	check(remainder(maxpos, minpos).isnar(), "takum_log<64,5> remainder(maxpos, minpos) is NaR");
	check(fmod(minpos, maxpos) == minpos, "takum_log<64,5> fmod(minpos, maxpos) == minpos");
	return fails;
}

} // anonymous namespace

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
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

int main()
try {
	using namespace sw::universal;
	std::string test_suite = "takum rounding, fractional and hypot past a double's 53 bits (#2335)";
	int nrOfFailedTestCases = 0;
	bool reportTestCases = true;
	ReportTestSuiteHeader(test_suite, reportTestCases);

	using T64  = takum<64, 3, std::uint64_t>;
	using T60  = takum<60, 3, std::uint64_t>;
	using TL64 = takum_log<64, 3, std::uint64_t>;
	std::mt19937_64 rng(2335);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyReportedCases<T64>(true), "takum<64,3>", "reported cases");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyReportedCases<T64>(reportTestCases), "takum<64,3>", "reported cases");
	nrOfFailedTestCases += ReportTestResult(VerifyRoundHalfway<T64>(reportTestCases), "takum<64,3>", "round halfway cases");
	nrOfFailedTestCases += ReportTestResult(VerifyRoundHalfway<T60>(reportTestCases), "takum<60,3>", "round halfway cases");
	nrOfFailedTestCases += ReportTestResult(VerifyLinearIntegral<T64>(rng, 400, reportTestCases), "takum<64,3>", "trunc floor ceil round frac");
	nrOfFailedTestCases += ReportTestResult(VerifyLinearIntegral<T60>(rng, 200, reportTestCases), "takum<60,3>", "trunc floor ceil round frac");
	nrOfFailedTestCases += ReportTestResult(VerifyLinearFmod<T64>(rng, 200, reportTestCases), "takum<64,3>", "fmod remainder");
	nrOfFailedTestCases += ReportTestResult(VerifyLinearHypot<T64>(rng, 200, reportTestCases), "takum<64,3>", "hypot");
	nrOfFailedTestCases += ReportTestResult(VerifyLogIntegral<TL64>(rng, 100, reportTestCases), "takum_log<64,3>", "trunc floor ceil round frac");
	nrOfFailedTestCases += ReportTestResult(VerifyLogFmod<TL64>(rng, 60, reportTestCases), "takum_log<64,3>", "fmod remainder");
	nrOfFailedTestCases += ReportTestResult(VerifyLogHypot<TL64>(rng, 100, reportTestCases), "takum_log<64,3>", "hypot");
	nrOfFailedTestCases += ReportTestResult(VerifyLogHugeLimits(reportTestCases), "takum_log<64,4..5>", "huge values, precision limits");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyLinearIntegral<T64>(rng, 4000, reportTestCases), "takum<64,3>", "trunc floor ceil round frac");
	nrOfFailedTestCases += ReportTestResult(VerifyLinearFmod<T64>(rng, 2000, reportTestCases), "takum<64,3>", "fmod remainder");
	nrOfFailedTestCases += ReportTestResult(VerifyLinearHypot<T64>(rng, 2000, reportTestCases), "takum<64,3>", "hypot");
#endif

#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyLogIntegral<TL64>(rng, 1000, reportTestCases), "takum_log<64,3>", "trunc floor ceil round frac");
	nrOfFailedTestCases += ReportTestResult(VerifyLogFmod<TL64>(rng, 600, reportTestCases), "takum_log<64,3>", "fmod remainder");
	nrOfFailedTestCases += ReportTestResult(VerifyLogHypot<TL64>(rng, 1000, reportTestCases), "takum_log<64,3>", "hypot");
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << msg << std::endl;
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
