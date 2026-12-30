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

// pow(x, y) of a layout that fits a double went through pow(double(x), double(y)): the rounding of
// double(x), up to 2^-53 relative, reached the result's exponent y log2|x| multiplied by |y|, 914
// ULPs at lns<40,30> (#2310). The reference is in the exponent domain, independent of efloat's
// pow: log2|x| = k 2^-rbits is exact, so the result's field is z = k y, here with y at the reference
// precision, rounded to the nearest integer, ties to even, then the layout's range rule.
template<typename L>
L pow_reference(const L& x, const E& y, bool negative) {
	int64_t k = 0;
	lr::exponentInt64(x, k);
	E kk(static_cast<long long>(k));
	kk.set_precision(kReferenceBits);
	L t;
	lr::encode(lr::nearestEven(kk * y), negative, t);
	return t;
}

template<typename L>
bool check_pow(const std::string& tag, const char* name, const L& x, const L& got, const L& want, bool report) {
	const bool ok = (want.isnan() && got.isnan()) || got == want;
	if (!ok && report) std::cout << "FAIL " << tag << ' ' << name << '(' << x << ") = " << got << ", expected " << want << '\n';
	return ok;
}

template<typename L>
int VerifyPow(const std::string& tag, unsigned n, bool report) {
	int fails = 0;
	std::mt19937_64 rng(2310);
	constexpr unsigned ebits = L::nbits - 1u;
	const double kmax = std::ldexp(1.0, static_cast<int>(ebits) - 1);
	// x a few units from 1, y large: z = k y aimed inside the range, at its end and past it
	for (int64_t k : { 1ll, -1ll, 3ll, -3ll, 9ll, -9ll, 1000003ll }) {
		if (std::fabs(static_cast<double>(k)) >= kmax / 4) continue;
		L x;
		lr::encodeInt(k, false, x);
		for (double target : { 1000.3, 0.37 * kmax, 0.99 * kmax, 1.5 * kmax }) {
			for (int s : { 1, -1 }) {
				const L y(s * target / static_cast<double>(k));
				const E ye = value_of(y);
				if (!check_pow(tag, "pow near 1", x, pow(x, y), pow_reference(x, ye, false), report)) ++fails;
				const double yd = s * target / static_cast<double>(k);
				E yde(yd); yde.set_precision(kReferenceBits);
				if (!check_pow(tag, "pow(x, double) near 1", x, pow(x, yd), pow_reference(x, yde, false), report)) ++fails;
			}
		}
	}
	// random x and y, exponents spread so that z covers the range
	std::uniform_real_distribution<double> ux(-8.0, 8.0), uy(-12.0, 12.0);
	for (unsigned i = 0; i < n; ++i) {
		const L x = full<L>(std::exp2(ux(rng)), rng);
		double v = std::exp2(uy(rng));
		if (rng() & 1u) v = -v;
		const L y = full<L>(v, rng);
		if (x.iszero() || x.isnan() || y.iszero() || y.isnan() || x == L(1.0)) continue;
		if (!check_pow(tag, "pow", x, pow(x, y), pow_reference(x, value_of(y), false), report)) ++fails;
		E vd(v); vd.set_precision(kReferenceBits);
		if (!check_pow(tag, "pow(x, double)", x, pow(x, v), pow_reference(x, vd, false), report)) ++fails;
	}
	// exact ties: y = 2^-m with k an odd multiple of 2^(m-1) puts z on a half-integer, to even
	for (int m = 1; m <= 3; ++m) {
		for (int64_t odd : { 1ll, 3ll, 5ll, -7ll }) {
			L x;
			lr::encodeInt(odd << (m - 1), false, x);
			const L y = sw::universal::ldexp(L(1.0), -m);
			E ye(std::ldexp(1.0, -m)); ye.set_precision(kReferenceBits);
			const L want = pow_reference(x, ye, false);
			if (!check_pow(tag, "pow tie", x, pow(x, y), want, report)) ++fails;
			if (!check_pow(tag, "pow(x, double) tie", x, pow(x, std::ldexp(1.0, -m)), want, report)) ++fails;
		}
	}
	// a negative x: an integer y keeps the sign of an odd power, any other y is NaN
	{
		const L x(-1.7), one(1.0), two(2.0), four(4.0);
		if (!check_pow(tag, "pow(-x, 1)", x, pow(x, one), x, report)) ++fails;
		if (!check_pow(tag, "pow(-x, 2)", x, pow(x, two), pow_reference(x, value_of(two), false), report)) ++fails;
		if (!check_pow(tag, "pow(-x, 4)", x, pow(x, four), pow_reference(x, value_of(four), false), report)) ++fails;
		E three(3.0); three.set_precision(kReferenceBits);
		if (!check_pow(tag, "pow(-x, 3.0)", x, pow(x, 3.0), pow_reference(x, three, true), report)) ++fails;
		L nan; nan.setnan();
		if (!check_pow(tag, "pow(-x, lns(3))", x, pow(x, L(3.0)), nan, report)) ++fails;
		if (!check_pow(tag, "pow(-x, 0.5)", x, pow(x, 0.5), nan, report)) ++fails;
		// a large odd double y: z = k y is an integer, the sign restored, inside the range and past it
		// (#2325). An integer z of a layout that fits a double is exact near every cutoff (|z| <=
		// 2^50), so a negative result never reaches the efloat fallback.
		L nearOne;
		lr::encodeInt(-1, true, nearOne);    // -(2^-2^-rbits), just below -1 in magnitude
		for (double y : { 1000001.0, -999999.0, 0.75 * kmax + 1.0, 4.0 * kmax + 1.0 }) {
			E ye(y); ye.set_precision(kReferenceBits);
			if (!check_pow(tag, "pow(-x, odd double)", nearOne, pow(nearOne, y), pow_reference(nearOne, ye, true), report)) ++fails;
		}
		const L big = x * x * x;             // -(1.7^3): z = k y far past the range for a large odd y
		E y3(9007199254740991.0); y3.set_precision(kReferenceBits);   // 2^53 - 1
		if (!check_pow(tag, "pow(-x, 2^53 - 1)", big, pow(big, 9007199254740991.0), pow_reference(big, y3, true), report)) ++fails;
	}
	return fails;
}

// pow(lns, lns) with z = k y within the margin of the cutoff at 2^1024 (hiCut = 1024 2^rbits) or
// 2^-1075, so exactCompare decides on the exact product (#2325). y is irrational, so z is never on the
// cutoff; k = round(cut / y) puts it within y/2, and about one y in 2^10 lands inside the margin,
// so the search over j finds several. At or past 2^1024 the result is maxpos, as libm's inf
// converted; below, the layout's own range rule (Wrapping) applies to the nearest integer.
int VerifyPowNearCutoff(bool report) {
	using W = lns<40, 30, std::uint64_t, sw::universal::Behavior::Wrapping>;
	static_assert(lm::fits_double<W>(), "lns<40,30> takes the log-domain path");
	constexpr int rbits = 30;
	int fails = 0, found = 0;
	const double cuts[] = { std::ldexp(1024.0, rbits), std::ldexp(-1075.0, rbits) };
	for (double cut : cuts) {
		int foundHere = 0;
		// y from 4 for the upper cutoff, from 2^2.5 for the lower one, where k = |cut| / y fits the field
		const int64_t j0 = (cut > 0.0) ? (int64_t(2) << rbits) : (int64_t(5) << (rbits - 1));
		for (int64_t j = j0; j < j0 + 200000 && foundHere < 4; ++j) {
			const double yd = std::exp2(static_cast<double>(j) / std::ldexp(1.0, rbits));   // y in [4, 8)
			const double ys = (cut < 0.0) ? -yd : yd;
			const double k = std::nearbyint(cut / ys);
			const double z = k * ys;
			if (std::fabs(z - cut) >= std::fabs(z) * 0x1p-50 || k <= 0.0 || k >= std::ldexp(1.0, 38)) continue;   // the 39-bit field
			++foundHere;
			W x, y;
			lr::encodeInt(static_cast<int64_t>(k), false, x);
			lr::encodeInt(j, cut < 0.0, y);
			E kk(static_cast<long long>(k)); kk.set_precision(kReferenceBits);
			const E ze = kk * value_of(y);
			E c(cut); c.set_precision(kReferenceBits);
			const E d = ze - c;
			W want;
			if (cut > 0.0 && d.sign() >= 0) want = W(sw::universal::SpecificValue::maxpos);
			else if (cut < 0.0 && d.sign() <= 0) want.setzero();
			else want = pow_reference(x, value_of(y), false);
			if (!check_pow("lns<40,30,Wrapping>", "pow near a cutoff", x, pow(x, y), want, report)) ++fails;
		}
		found += foundHere;
	}
	if (found < 8) {   // the search must reach exactCompare, or the test checks nothing
		++fails;
		if (report) std::cout << "FAIL pow near a cutoff: only " << found << " cases found\n";
	}
	return fails;
}

// pow(lns, lns) with z = k y next to a half-integer (#2329, from QA sweep #2334). y is not exact in a
// double: the log domain takes z = k yd, with yd = exp2(j 2^-rbits) from libm, off by about |z| 2^-52, and is sure of the nearest
// integer only beyond its margin of |z| 2^-50. Here |z| is near 2^45, so that margin is about 2^-5,
// and the search keeps the pairs where the double z, decided with a margin of |z| 2^-60 + 2^-60
// instead, would give an integer the exact z does not round to. Each must be decided correctly; the
// search must find some, or the test checks nothing.
int VerifyPowNearHalf(bool report) {
	using L = lns<48, 40, std::uint64_t>;
	int fails = 0, found = 0;
	std::mt19937_64 rng(2329);
	// k's significand near 2 and y's near 1: the error of yd, scaled by k, is then near a unit of z's
	// last place, and the double z can fall one unit on the wrong side of a half-integer
	std::uniform_real_distribution<double> uk(20.96, 21.0), uy(24.0, 24.01);
	for (unsigned i = 0; i < 400000u && found < 8; ++i) {
		const int64_t k = static_cast<int64_t>(std::exp2(uk(rng)));
		L x;
		lr::encodeInt(k, false, x);
		double v = std::exp2(uy(rng));
		if (rng() & 1u) v = -v;
		const L y(v);
		int64_t j = 0;
		lr::exponentInt64(y, j);
		double yd = std::exp2(static_cast<double>(j) / std::ldexp(1.0, 40));   // as pow.hpp takes it
		if (y.sign()) yd = -yd;
		const double z = yd * static_cast<double>(k);
		const double n = std::floor(z + 0.5);
		if (std::fabs(z - n) >= 0.5 - (std::fabs(z) * 0x1p-60 + 0x1p-60)) continue;   // a cut margin would decide it too
		if (std::fabs(z - n) < 0.5 - std::fabs(z) * 0x1p-48) continue;                 // far from a half-integer
		const L want = pow_reference(x, value_of(y), false);
		L fast;
		lr::encodeInt(static_cast<int64_t>(n), false, fast);
		if (fast == want) continue;
		++found;
		if (!check_pow("lns<48,40>", "pow near a half-integer", x, pow(x, y), want, report)) ++fails;
	}
	// The search predicts the hard cases with this platform's exp2, as pow.hpp computes yd; another
	// libm can find other cases, or none. VerifyPowNearHalfCases checks the cases glibc finds on
	// every platform, so the count is reported here, not required (#2360).
	if (report && found < 4) std::cout << "pow near a half-integer: the search found " << found << " cases with this libm\n";
	return fails;
}

// The cases VerifyPowNearHalf finds with glibc's exp2 (x by its exponent field k, y by its encoding):
// with a cut margin of |z| 2^-60 + 2^-60 each rounded z to the wrong integer (#2329). The reference
// is efloat, so they are checked the same way with any libm.
int VerifyPowNearHalfCases(bool report) {
	using L = lns<48, 40, std::uint64_t>;
	struct Case { int64_t k; std::uint64_t y; };
	const Case cases[] = {
		{ 2045280, 0x180157968473ull }, { 2062167, 0x1800dfd9457cull }, { 2072073, 0x98021e4653f9ull },
		{ 2074054, 0x9801d4050617ull }, { 2041331, 0x9800d5cc9a52ull }, { 2082147, 0x98002d9d4499ull },
		{ 2086007, 0x980005159a30ull }, { 2054598, 0x980070901a90ull },
	};
	int fails = 0;
	for (const Case& c : cases) {
		L x, y;
		lr::encodeInt(c.k, false, x);
		y.setbits(c.y);
		if (!check_pow("lns<48,40>", "pow near a half-integer, recorded case", x, pow(x, y), pow_reference(x, value_of(y), false), report)) ++fails;
	}
	return fails;
}

// a Wrapping layout: a result past double's range is maxpos (maxneg) or zero, as libm's inf or 0
// converted, and within it the exponent wraps by the range rule, as the conversion of the double did
int VerifyPowWrapping(bool report) {
	using W = lns<16, 5, std::uint16_t, sw::universal::Behavior::Wrapping>;
	int fails = 0;
	auto expect = [&](bool ok, const char* what) { if (!ok) { ++fails; if (report) std::cout << "FAIL lns<16,5,Wrapping> " << what << '\n'; } };
	W big, tiny, maxpos(sw::universal::SpecificValue::maxpos), maxneg(sw::universal::SpecificValue::maxneg);
	lr::encodeInt(500 * 32, false, big);     // 2^500
	lr::encodeInt(-500 * 32, false, tiny);   // 2^-500
	expect(pow(big, 2.1) == maxpos, "pow(2^500, 2.1) = 2^1050 is past double: maxpos");
	expect(pow(-big, 3.0) == maxneg, "pow(-2^500, 3) = -2^1500: maxneg");
	expect(pow(tiny, 2.2).iszero(), "pow(2^-500, 2.2) = 2^-1100 is below double: zero");
	expect(pow(W(0.5), 1075.0).iszero(), "pow(0.5, 1075) = 2^-1075, the tie below double's least subnormal: zero");
	expect(pow(W(0.5), 1074.0) == W(std::ldexp(1.0, -1074)), "pow(0.5, 1074) is the conversion of 2^-1074");
	// a product that rounds onto a cutoff while the exact z is inside: z = 96 y is 32768 - 2^-39,
	// which wraps to the field of 1, and -34400 + 2^-39, which wraps too
	const double yHi = 0x1.5555555555555p+8, yLo = -1075.0 / 3.0;
	E eHi(yHi), eLo(yLo); eHi.set_precision(kReferenceBits); eLo.set_precision(kReferenceBits);
	expect(pow(W(8.0), yHi) == pow_reference(W(8.0), eHi, false), "pow(8, 0x1.5555555555555p+8) has an exact log2 just below 1024: wraps");
	expect(pow(W(8.0), yLo) == pow_reference(W(8.0), eLo, false), "pow(8, -1075/3) has an exact log2 just above -1075: wraps");
	// the same at a 32-bit efloat default precision: the exact product must not round at it
	const W wantHi = pow_reference(W(8.0), eHi, false), wantLo = pow_reference(W(8.0), eLo, false);
	const unsigned saved = sw::universal::get_default_precision();
	sw::universal::set_default_precision(32);
	const W gotHi = pow(W(8.0), yHi), gotLo = pow(W(8.0), yLo);
	sw::universal::set_default_precision(saved);
	expect(gotHi == wantHi, "pow(8, 0x1.5555555555555p+8) at a 32-bit efloat default: wraps");
	expect(gotLo == wantLo, "pow(8, -1075/3) at a 32-bit efloat default: wraps");
	E two(2.0); two.set_precision(kReferenceBits);
	expect(pow(big, 2.0) == pow_reference(big, two, false), "pow(2^500, 2) = 2^1000 wraps by the range rule");
	expect(pow(big, 2.0) == W(std::ldexp(1.0, 1000)), "pow(2^500, 2) is the conversion of 2^1000");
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
	using L48w = lns<48, 40, std::uint64_t>;   // fits a double: pow is in the log domain, 7 integer bits
	using L64 = lns<64, 48, std::uint64_t>;
	static_assert(lns_math::fits_double<L40>(), "lns<40,30> evaluates through libm");
	static_assert(lns_math::fits_double<L48w>(), "lns<48,40> takes pow's log-domain path");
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
	nrOfFailedTestCases += ReportTestResult(VerifyPow<L16>("lns<16,5>", 200, reportTestCases), "lns<16,5> pow", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPow<L32>("lns<32,24>", 200, reportTestCases), "lns<32,24> pow", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPow<L40>("lns<40,30>", 200, reportTestCases), "lns<40,30> pow", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPow<L48>("lns<48,36>", 200, reportTestCases), "lns<48,36> pow", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPow<L48w>("lns<48,40>", 200, reportTestCases), "lns<48,40> pow", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPowWrapping(reportTestCases), "lns<16,5,Wrapping> pow", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPowNearCutoff(reportTestCases), "lns<40,30,Wrapping> pow near a cutoff", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPowNearHalf(reportTestCases), "lns<48,40> pow near a half-integer", test_tag);
	nrOfFailedTestCases += ReportTestResult(VerifyPowNearHalfCases(reportTestCases), "lns<48,40> pow near a half-integer, recorded cases", test_tag);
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
