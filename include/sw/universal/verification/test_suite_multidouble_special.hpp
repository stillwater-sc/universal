#pragma once
// test_suite_multidouble_special.hpp: verification of the hyperbolic, error and gamma functions
// of the multi-double types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Shared by the regression suites of dd, qd, dd_cascade, td_cascade and qd_cascade (#1667).  Every
// reference is far more precise than the type under test, P = numeric_limits<Real>::digits:
//
//   erf, erfc, lgamma, tgamma   mpmath at 300 digits, six doubles each (multidouble_special_vectors.hpp);
//                               required to agree to P - 22 bits, relative (lgamma relative to
//                               max(|lgamma|, 1), since it vanishes at 1 and 2)
//   the hyperbolic functions    ereal<8>, about 424 bits; required to agree to P - 12 bits
//   log near 1, exp's range     ereal<8>; required to agree to P - 3 bits (#2168)
//   exp2, exp10                 ereal<8>, P - 3 bits; 2^k and the representable 10^k exactly (#2179)
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <universal/number/ereal/ereal.hpp>
#include <universal/verification/multidouble_special_vectors.hpp>

namespace sw { namespace universal { namespace multidouble_verification {

	using Oracle = ereal<8>;

	template<typename Real>
	constexpr int precision = std::numeric_limits<Real>::digits;

	template<typename Real>
	Oracle to_oracle(const Real& x) {
		Oracle e(0.0);
		for (int i = 0; i < precision<Real> / 53; ++i) e += Oracle(x[i]);
		return e;
	}

	// bits of agreement between got and ref, relative to max(|ref|, floor)
	template<typename Real>
	double agreement(const Real& got, const Oracle& ref, double floor) {
		if (got.isnan() || got.isinf()) return 0.0;
		const Oracle diff = to_oracle(got) - ref;
		if (diff.iszero()) return 1000.0;
		const double scale = std::fmax(std::fabs(double(ref)), floor);
		return -std::log2(std::fabs(double(diff)) / scale);
	}

	inline Oracle six(const double (&v)[6]) {
		Oracle e(0.0);
		for (double d : v) e += Oracle(d);
		return e;
	}

	template<typename Real>
	int VerifySpecialFunction(const std::string& tag, const char* name, Real (*f)(const Real&),
	                          const double (SpecialVector::*field)[6], double floor, bool report) {
		const double required = precision<Real> - 22.0;
		int fails = 0;
		double worst = 1000.0;
		for (const auto& v : special_vectors) {
			const double (&ref)[6] = v.*field;
			if (ref[0] == 0.0 && ref[1] == 0.0) continue;              // not finite, or below double, there
			const double bits = agreement(f(Real(v.x)), six(ref), floor);
			worst = std::fmin(worst, bits);
			if (bits < required) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << ' ' << name << '(' << v.x << "): " << bits << " bits, want " << required << '\n';
			}
		}
		if (report) std::cout << "  " << tag << ' ' << name << ": worst agreement " << worst << " of " << precision<Real> << " bits\n";
		return fails;
	}

	template<typename Real> Real call_erf(const Real& x)    { return erf(x); }
	template<typename Real> Real call_erfc(const Real& x)   { return erfc(x); }
	template<typename Real> Real call_lgamma(const Real& x) { return lgamma(x); }
	template<typename Real> Real call_tgamma(const Real& x) { return tgamma(x); }

	template<typename Real>
	int VerifyErrorAndGamma(const std::string& tag, bool report) {
		int fails = 0;
		fails += VerifySpecialFunction<Real>(tag, "erf", call_erf<Real>, &SpecialVector::erf, 0.0, report);
		fails += VerifySpecialFunction<Real>(tag, "erfc", call_erfc<Real>, &SpecialVector::erfc, 0.0, report);
		fails += VerifySpecialFunction<Real>(tag, "lgamma", call_lgamma<Real>, &SpecialVector::lgamma, 1.0, report);
		fails += VerifySpecialFunction<Real>(tag, "tgamma", call_tgamma<Real>, &SpecialVector::tgamma, 0.0, report);
		return fails;
	}

	// identities and special values
	template<typename Real>
	int VerifyErrorAndGammaSpecialValues(const std::string& tag, bool report) {
		int fails = 0;
		auto expect = [&](bool ok, const char* what) { if (!ok) { ++fails; if (report) std::cerr << "  FAIL " << tag << ' ' << what << '\n'; } };
		expect(erf(Real(0.0)).iszero(), "erf(0) = 0");
		expect(lgamma(Real(1.0)).iszero(), "lgamma(1) = 0");
		expect(lgamma(Real(2.0)).iszero(), "lgamma(2) = 0");
		expect(lgamma(Real(0.0)).isinf() && lgamma(Real(-3.0)).isinf(), "lgamma at the poles is +inf");
		expect(tgamma(Real(0.0)).isnan() && tgamma(Real(-3.0)).isnan(), "tgamma at the poles is NaN");
		// Gamma(n) = (n - 1)!
		Real factorial(1.0);
		for (int n = 1; n <= 30; ++n) {
			if (n > 1) factorial *= Real(static_cast<double>(n - 1));
			const Real d = tgamma(Real(static_cast<double>(n))) - factorial;
			expect(std::fabs(d[0]) <= std::ldexp(factorial[0], -(precision<Real> - 17)), "tgamma(n) = (n - 1)!");
		}
		// close to a large negative integer Gamma(1 - x) overflows double, but Gamma(x) does not
		// underflow: Gamma(-171 + 2^-20) = -8.449e-304 (mpmath)
		{
			const Real x = Real(-171.0) + Real(std::ldexp(1.0, -20));
			const double ref[6] = { -0x1.28aacdd8c4b60p-1007, -0x0.000000000188dp-1022, 0.0, 0.0, 0.0, 0.0 };
			expect(agreement(tgamma(x), six(ref), 0.0) >= precision<Real> - 22.0, "tgamma(-171 + 2^-20) = -8.449e-304");
		}
		// a small negative argument whose value needs every limb (#2321): the reflection took sin(pi x)
		// from x - floor(x) = 1 - |x|, which rounded the low limbs away.  Gamma(x) = 1/x - gamma + O(x)
		// and lgamma(x) = -log|x| - gamma x + O(x^2), whose remainders are below 2^-219 relative here
		{
			Real x(0.0);
			for (int e : { -110, -170, -230, -290 }) x += Real(-std::ldexp(1.0, e));
			const Oracle xo = to_oracle(x);
			Oracle gamma(0.0);
			for (double c : multidouble::constants::euler_gamma) gamma += Oracle(c);
			expect(agreement(tgamma(x), Oracle(1.0) / xo - gamma, 0.0) >= precision<Real> - 22.0, "tgamma(-2^-110 - 2^-170 - ...) = 1/x - gamma");
			expect(agreement(lgamma(x), -log(-xo) - gamma * xo, 1.0) >= precision<Real> - 22.0, "lgamma(-2^-110 - 2^-170 - ...) = -log|x| - gamma x");
		}
		// sin(pi x) of the reflection, taken off limb by limb (#2332, from QA sweep #2334). The test
		// above has |x| < 2^-109, so its loop never runs. Here it does: a leading limb over 1/2 with
		// low limbs below it, and a leading limb past 2^53, whose low limbs carry the fraction. The
		// reference is (-1)^n sin(pi f) in the oracle, f = x - n exact there; a single pass leaves a
		// large f to pi * f, and an inexact f - n loses the low limbs
		{
			auto check_sin_pi = [&](const Real& x, double n, bool odd, const char* what) {
				const Oracle f = to_oracle(x) - Oracle(n);
				const Oracle s = sin(ereal_pi<8>() * f);
				expect(agreement(multidouble::special_detail::sin_pi(x), odd ? Oracle(-s) : s, 0.0) >= precision<Real> - 12.0, what);
			};
			Real x(-3.25);
			for (int e : { -60, -120, -180 }) x += Real(-std::ldexp(1.0, e));
			check_sin_pi(x, -3.0, true, "sin_pi(-(3.25 + 2^-60 + 2^-120 + 2^-180))");
			Real y = Real(-std::ldexp(1.0, 100)) + Real(-(std::ldexp(1.0, 46) + 0.25));
			for (int e : { -60, -120 }) y += Real(-std::ldexp(1.0, e));
			check_sin_pi(y, -(std::ldexp(1.0, 100) + std::ldexp(1.0, 46)), false, "sin_pi(-(2^100 + 2^46 + 0.25 + 2^-60 + 2^-120))");
		}
		// erf is odd, and erf + erfc = 1
		for (double x : { 0.1, 0.7, 1.3, 2.9, 3.1, 5.0, 7.5 }) {
			expect(erf(Real(-x)) == -erf(Real(x)), "erf is odd");
			const Real s = erf(Real(x)) + erfc(Real(x)) - Real(1.0);
			expect(std::fabs(s[0]) <= std::ldexp(1.0, -(precision<Real> - 12)), "erf + erfc = 1");
		}
		return fails;
	}

	// the hyperbolic functions against ereal<8>, at the arguments where their textbook forms fail
	template<typename Real>
	int VerifyHyperbolic(const std::string& tag, bool report) {
		const double required = precision<Real> - 12.0;
		int fails = 0;
		double worst = 1000.0;
		auto check = [&](const char* name, double x, const Real& got, const Oracle& ref) {
			const double bits = agreement(got, ref, 0.0);
			worst = std::fmin(worst, bits);
			if (bits < required) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << ' ' << name << '(' << x << "): " << bits << " bits, want " << required << '\n';
			}
		};
		// tiny, small, either side of the 1/2 switch, moderate, and large enough that e^-x vanishes
		for (double v : { 1.0e-300, 1.0e-30, 0.001, 0.4999, 0.5, 2.5, 30.0, 300.0 }) {
			for (double x : { v, -v }) {
				const Oracle o(x);
				check("sinh", x, sinh(Real(x)), sinh(o));
				check("cosh", x, cosh(Real(x)), cosh(o));
				check("tanh", x, tanh(Real(x)), tanh(o));
				check("asinh", x, asinh(Real(x)), asinh(o));
				if (std::fabs(x) < 1.0) check("atanh", x, atanh(Real(x)), atanh(o));
			}
		}
		for (double v : { 1.0e100, 1.0e300 }) {
			check("asinh", v, asinh(Real(v)), asinh(Oracle(v)));
			check("acosh", v, acosh(Real(v)), acosh(Oracle(v)));
		}
		// near 1: acosh(1 + d) and atanh(1 - d), d exact
		for (int k : { 1, 30, 60, 100 }) {
			if (k >= precision<Real> - 10) continue;
			const Real d = Real(std::ldexp(1.0, -k));
			const Oracle od(std::ldexp(1.0, -k));
			check("acosh(1 + 2^-k)", k, acosh(Real(1.0) + d), acosh(Oracle(1.0) + od));
			check("atanh(1 - 2^-k)", k, atanh(Real(1.0) - d), atanh(Oracle(1.0) - od));
		}
		for (double v : { 1.5, 3.0, 50.0 }) check("acosh", v, acosh(Real(v)), acosh(Oracle(v)));
		if (report) std::cout << "  " << tag << " hyperbolic: worst agreement " << worst << " of " << precision<Real> << " bits\n";
		// the odd functions are exactly odd
		for (double v : { 0.3, 0.6, 4.0 }) {
			if (!(sinh(Real(-v)) == -sinh(Real(v))) || !(tanh(Real(-v)) == -tanh(Real(v))) || !(asinh(Real(-v)) == -asinh(Real(v)))) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << " odd symmetry at " << v << '\n';
			}
		}
		return fails;
	}

	// log across the exponent range: beyond 2^500 the Newton step's exp(-x) used to reach the
	// bottom of double's range and lose its low limbs
	template<typename Real>
	int VerifyLogRange(const std::string& tag, bool report) {
		const double required = precision<Real> - 8.0;
		int fails = 0;
		for (double v : { 1.0e-300, std::ldexp(1.0, -600), 1.0e-200, 1.0e-5, 0.75, 3.0, 1.0e5, 1.0e200, std::ldexp(1.5, 600), 1.0e300, std::numeric_limits<double>::max() }) {
			const double bits = agreement(log(Real(v)), log(Oracle(v)), 0.0);
			if (bits < required) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << " log(" << v << "): " << bits << " bits, want " << required << '\n';
			}
		}
		return fails;
	}

	// a random value with every limb filled: sum of u_j 2^(-53 j) for u_j uniform in (-1, 1)
	template<typename Real>
	Real full_limbs(std::mt19937_64& rng) {
		std::uniform_real_distribution<double> u(-1.0, 1.0);
		Real r(0.0);
		for (int j = 0; j < precision<Real> / 53; ++j) r += Real(std::ldexp(u(rng), -53 * j));
		return r;
	}

	// log, log2 and log10 near 1, where the Newton step x + a exp(-x) - 1 cancelled and kept only the
	// precision of 1: log(dd(1) + 2^-60) had 18 of 32 digits (#2168).  The arguments are 1 +/- 2^-k up
	// to past the precision, and random full-limb values within 2^-k of 1.
	template<typename Real>
	int VerifyLogNearOne(const std::string& tag, bool report) {
		const double required = precision<Real> - 3.0;
		int fails = 0;
		double worst = 1000.0;
		auto check = [&](const Real& a) {
			const Oracle ea = to_oracle(a);
			const Oracle ref = log(ea);
			const double b[3] = { agreement(log(a), ref, 0.0),
			                      agreement(log2(a), ref / log(Oracle(2.0)), 0.0),
			                      agreement(log10(a), ref / log(Oracle(10.0)), 0.0) };
			for (int i = 0; i < 3; ++i) {
				worst = std::fmin(worst, b[i]);
				if (b[i] < required) {
					++fails;
					if (report) std::cerr << "  FAIL " << tag << ' ' << (i == 0 ? "log" : (i == 1 ? "log2" : "log10"))
					                      << "(1 + " << double(a - Real(1.0)) << "): " << b[i] << " bits, want " << required << '\n';
				}
			}
		};
		for (int k = 1; k <= precision<Real> + 4; ++k) {
			check(Real(1.0) + Real(std::ldexp(1.0, -k)));
			check(Real(1.0) - Real(std::ldexp(1.0, -k)));
		}
		std::mt19937_64 rng(2168);
		for (int i = 0; i < 200; ++i) {
			const int k = 2 + static_cast<int>(rng() % static_cast<unsigned>(precision<Real>));
			check(Real(1.0) + full_limbs<Real>(rng) * Real(std::ldexp(1.0, -k)));
		}
		// a - 1 below 2^-962: log1p_small's stopping bound underflowed to 0 there, so the series ran
		// its full 1000 terms (#2204)
		// The result is about 2^-k, so only its bits above 2^-1074 exist.
		for (int k : { 963, 1000, 1060 }) {
			const Real a = Real(1.0) + Real(std::ldexp(1.0, -k));
			const double want = std::fmin(required, 1074.0 - k - 3.0);
			const double b = agreement(log(a), log(to_oracle(a)), 0.0);
			if (b < want) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << " log(1 + 2^-" << k << "): " << b << " bits, want " << want << '\n';
			}
		}
		if (report) std::cout << "  " << tag << " log near 1: worst agreement " << worst << " of " << precision<Real> << " bits\n";
		return fails;
	}

	// exp across its range: the reduction x - m ln 2 used a multi-double ln 2, whose rounding error
	// times m became a relative error of the result: dd exp kept 99 of 106 bits at x = 331 (#2168)
	template<typename Real>
	int VerifyExpRange(const std::string& tag, bool report) {
		const double required = precision<Real> - 3.0;
		int fails = 0;
		double worst = 1000.0;
		auto check = [&](const Real& x) {
			const Oracle ref = exp(to_oracle(x));
			// near the bottom of double's range the low limbs fall below 2^-1074: only the bits
			// above it exist, about 65 of qd's 212 at exp(-699)
			const double above = std::log2(double(ref)) + 1074.0 - 3.0;
			const double want = std::fmin(required, above);
			const double b = agreement(exp(x), ref, 0.0);
			worst = std::fmin(worst, b - want + required);
			if (b < want) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << " exp(" << double(x) << "): " << b << " bits, want " << want << '\n';
			}
		};
		std::mt19937_64 rng(2168);
		for (double s : { 1.0, 8.0, 64.0, 350.0, 700.0 }) {
			for (int i = 0; i < 40; ++i) check(full_limbs<Real>(rng) * Real(s));
		}
		// the edges of double's range (#2204): just below the overflow the result is finite and full
		// precision; past it the canonical infinity (ldexp made every limb infinite, which isinf()
		// accepts but == inf does not); at the bottom, e^x rounds to the smallest subnormal down to
		// ln(2^-1075) = -745.13 (dd and qd flushed to 0 from -744.5)
		check(Real(709.5));
		check(Real(709.78));
		const Real inf(std::numeric_limits<double>::infinity());
		if (!(exp(Real(709.79)) == inf)) {
			++fails;
			if (report) std::cerr << "  FAIL " << tag << " exp(709.79) is not the canonical infinity\n";
		}
		const double tiny = std::numeric_limits<double>::denorm_min();
		for (double x : { -744.6, -745.1 }) {
			const Real e = exp(Real(x));
			if (!(double(e) == tiny)) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << " exp(" << x << ") is " << double(e) << ", not 2^-1074\n";
			}
		}
		if (report) std::cout << "  " << tag << " exp range: worst agreement " << worst << " of " << precision<Real> << " bits\n";
		return fails;
	}

	// exp2 and exp10 across their range, and their exact cases.  They were exp(x * ln 2) and
	// exp(x * ln 10): the rounded product's error, relative to |x ln 2|, became a relative error of
	// the result, so dd exp2 kept 98.5 of 106 bits at x = 772.8 and exp10 97.9 at x = 249.7, and
	// exp2(dd(100)) was not 2^100 (#2179)
	template<typename Real>
	int VerifyExp2Exp10(const std::string& tag, bool report) {
		const double required = precision<Real> - 3.0;
		int fails = 0;
		double worst = 1000.0;
		const Oracle ln2 = log(Oracle(2.0));
		const Oracle ln10 = log(Oracle(10.0));
		auto check = [&](const Real& got, const Oracle& ref, const char* fn, const Real& x) {
			// near the bottom of double's range only the bits above 2^-1074 exist
			const double above = std::log2(double(ref)) + 1074.0 - 3.0;
			const double want = std::fmin(required, above);
			const double b = agreement(got, ref, 0.0);
			worst = std::fmin(worst, b - want + required);
			if (b < want) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << ' ' << fn << '(' << double(x) << "): " << b << " bits, want " << want << '\n';
			}
		};
		std::mt19937_64 rng(2179);
		for (double s : { 1.0, 8.0, 64.0, 300.0, 1000.0 }) {
			for (int i = 0; i < 40; ++i) {
				const Real x = full_limbs<Real>(rng) * Real(s);
				check(exp2(x), exp(to_oracle(x) * ln2), "exp2", x);
				if (s <= 300.0) check(exp10(x), exp(to_oracle(x) * ln10), "exp10", x);
			}
		}
		// exp10 down through the subnormal band, 10^-308 to 10^-322.9 (#2204): the random range above
		// stopped at |x| = 300. Below about 10^-322.5 check()'s precision target is negative and
		// accepts anything, so every result is also held to its leading limb: finite, nonzero (the
		// band stays above 2^-1074 = 10^-323.3), and within an ulp of the reference (a subnormal unit
		// in the band)
		for (int i = 0; i < 40; ++i) {
			const Real u = full_limbs<Real>(rng);
			const Real x = Real(-300.0) - (u < Real(0.0) ? -u : u) * Real(22.9);
			const Real got = exp10(x);
			const Oracle ref = exp(to_oracle(x) * ln10);
			check(got, ref, "exp10", x);
			const double g = double(got), r = double(ref);
			if (!std::isfinite(g) || g == 0.0 || std::fabs(g - r) > std::fabs(r - std::nextafter(r, 0.0))) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << " exp10(" << double(x) << ") is " << g << ", expected " << r << '\n';
			}
		}
		// 2^k for every integer k in range, and 10^k while 5^k fits the precision, exactly
		for (int k = -1074; k <= 1023; ++k) {
			if (!(exp2(Real(static_cast<double>(k))) == ldexp(Real(1.0), k))) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << " exp2(" << k << ") is not 2^" << k << " exactly\n";
			}
		}
		Oracle p(1.0);
		for (int k = 1; static_cast<double>(k) * 2.321928094887362 < static_cast<double>(precision<Real>); ++k) {
			p *= Oracle(10.0);
			if (!(to_oracle(exp10(Real(static_cast<double>(k)))) - p).iszero()) {
				++fails;
				if (report) std::cerr << "  FAIL " << tag << " exp10(" << k << ") is not 10^" << k << " exactly\n";
			}
		}
		// an overflow is the canonical infinity (ldexp made every limb of dd infinite), and just
		// below it the result is finite
		const Real inf(std::numeric_limits<double>::infinity());
		const Real big[] = { Real(1100.5), Real(1024.25), Real(5000.0) };
		for (const Real& x : big) {
			if (!(exp2(x) == inf)) { ++fails; if (report) std::cerr << "  FAIL " << tag << " exp2(" << double(x) << ") is not the canonical infinity\n"; }
		}
		const Real big10[] = { Real(308.5), Real(320.5), Real(399.0) };
		for (const Real& x : big10) {
			if (!(exp10(x) == inf)) { ++fails; if (report) std::cerr << "  FAIL " << tag << " exp10(" << double(x) << ") is not the canonical infinity\n"; }
		}
		// just below the overflow the results are finite and full precision: the oracle check rejects an
		// infinity and a NaN alike
		check(exp2(Real(1023.75)), exp(Oracle(1023.75) * ln2), "exp2", Real(1023.75));
		check(exp10(Real(308.25)), exp(Oracle(308.25) * ln10), "exp10", Real(308.25));
		if (report) std::cout << "  " << tag << " exp2/exp10: worst agreement " << worst << " of " << precision<Real> << " bits\n";
		return fails;
	}

}}}  // namespace sw::universal::multidouble_verification
