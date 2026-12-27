#pragma once
// qd_kernels.hpp: quad-double evaluations of the elementary functions at an exact b-posit argument
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Each kernel returns the function's value with a relative error far below 2^-170, the
// budget of correctly_rounded.hpp.  quad-double's own functions meet it where their result
// does not cancel; the kernels below take over where it would:
//
//   log near 1             log1p of the exact x - 1, as 2 atanh(u / (2 + u))
//   1 - x, 1 + x, x - 1    formed exactly from the b-posit's fields (one_plus)
//   sin, cos, tan          Payne-Hanek reduction (reduce_pio2.hpp), then qd on |r| <= pi/4
//   asin, acos             atan2 of exact differences, never 1 - x^2
//   sinh, tanh, near 0     from expm1, whose Taylor series is relative-accurate
//   asinh, acosh, atanh    log1p forms, with the asymptotic correction for huge arguments
//   cbrt                   Newton in qd from a double seed
//   hypot                  scaled by a power of two, so the squares stay in range
//
// The dd stage of correctly_rounded.hpp uses dd's own functions, except log and log1p: dd's log
// takes two Newton steps where its 2^-90 budget needs one (log_dd, log1p_dd).  sin, cos and tan
// share the exact reduction with the qd stage, and asin and acos its exact differences.  The
// hyperbolic functions repeat the qd forms in dd (#2316), with an expm1 that multiplies by 1/n!
// where dd's divides by n; erf and erfc are multidouble's forms, with the series dividing by a
// double and the continued fraction set for dd's precision, which erfc takes from 2 instead of 3.
//
// hypot, tgamma and lgamma (#2321) repeat the qd forms in dd; the gamma functions with a fixed
// 12-term Stirling sum in Horner form, and lgamma reports where its error is absolute.
//
// Callers have screened out NaR, the domain errors and the results that saturate.
#include <algorithm>
#include <cmath>
#include <universal/number/bposit/math/correctly_rounded.hpp>
#include <universal/number/bposit/math/reduce_pio2.hpp>

namespace sw { namespace universal { namespace bposit_math {

// log(1 + u) for |u| <= 1/4: 2 atanh(s), s = u / (2 + u), |s| <= 1/7
inline qd log1p_small(const qd& u) {
	const qd s = u / (qd(2.0) + u);
	const qd s2 = sw::universal::sqr(s);
	qd term = s, sum = s;
	for (int k = 3; k < 200; k += 2) {
		term *= s2;
		const qd t = term / qd(static_cast<double>(k));
		sum += t;
		if (std::fabs(t[0]) < std::ldexp(std::fabs(sum[0]), -220)) break;
	}
	return sw::universal::mul_pwr2(sum, 2.0);
}

// log(1 + u) for u > -1, where 1 + u involves no cancellation beyond |u| <= 1/4
inline qd log1p_qd(const qd& u) {
	if (std::fabs(u[0]) <= 0.25) return log1p_small(u);
	return sw::universal::log(qd(1.0) + u);
}

// log(x) for x > 0
template<typename B>
qd log_kernel(const B& x) {
	const double v = double(x);
	if (v > 0.75 && v < 1.25) return log1p_small(-one_plus(x, -1));    // x - 1, exact
	return sw::universal::log(to_qd(x));
}

// log(1 + x) for x > -1
template<typename B>
qd log1p_kernel(const B& x) {
	const double v = double(x);
	if (std::fabs(v) <= 0.25) return log1p_small(to_qd(x));
	return sw::universal::log(one_plus(x, 1));                        // exact 1 + x
}

// log(a) in double-double for the dd stage (#2281), a > 0 exact.  dd's own log takes two Newton
// steps from the double log; one is enough for the 2^-90 budget.  Its error is about e0^2 / 2 for
// e0 <= 1 ulp of the double log, 2^-105 x0^2 absolute, and the cancellation of a e^-x0 - 1, about
// 2^-103 absolute: relative to |x0|, below 2^-96 for 2^-6 <= |a - 1| and |x0| <= 416 (the range
// of the qd engine).  Closer to 1, a - 1 is exact and the atanh series is relative-accurate in
// about 8 terms.
inline dd log_dd(const dd& a) {
	if (std::fabs(a.high() - 1.0) < 0.015625) return multidouble::log1p_small(a - 1.0);
	const dd x0(std::log(a.high()));
	return x0 + a * sw::universal::exp(-x0) - 1.0;
}

// log(1 + a) in double-double for a > -1, a exact: 1 + a is exact past |a| >= 2^-6 up to the
// limbs below 2^-106 relative, which the budget absorbs
inline dd log1p_dd(const dd& a) {
	if (std::fabs(a.high()) < 0.015625) return multidouble::log1p_small(a);
	return log_dd(dd(1.0) + a);
}

// e^t - 1, relative-accurate near 0
inline qd expm1_qd(const qd& t) {
	if (std::fabs(t[0]) < 0.5) return sw::universal::expm1(t);       // Taylor series
	return sw::universal::exp(t) - qd(1.0);
}

// sin and cos of x from the reduction x = (q + 4k) pi/2 + r, given sin and cos of r
template<typename T>
void sincos_quadrant(int q, const T& sr, const T& cr, T& s, T& c) {
	switch (q & 3) {
	case 0: s = sr;  c = cr;  break;
	case 1: s = cr;  c = -sr; break;
	case 2: s = -sr; c = -cr; break;
	default: s = -cr; c = sr; break;
	}
}

// sin and cos of x, from the exact reduction (reduce_pio2)
inline void sincos_qd(int q, const qd& r, qd& s, qd& c) {
	qd sr, cr;
	sw::universal::sincos(r, sr, cr);
	sincos_quadrant(q, sr, cr, s, c);
}

// sin and cos in double-double for the dd stage (#2315), from the same exact reduction.  r keeps
// its relative error of 2^-106 when it is rounded to dd, and near a zero of sin or cos that is
// the error of the result, so the reduction itself stays in qd.  dd's sincos does no reduction of
// its own on |r| <= pi/4.
inline void sincos_dd(int q, const qd& r, dd& s, dd& c) {
	dd sr, cr;
	sw::universal::sincos(dd(r[0], r[1]), sr, cr);
	sincos_quadrant(q, sr, cr, s, c);
}

// asin(x), |x| < 1: atan2(x, sqrt((1 - x)(1 + x)))
template<typename B>
qd asin_kernel(const B& x) {
	return sw::universal::atan2(to_qd(x), sw::universal::sqrt(one_plus(x, -1) * one_plus(x, 1)));
}

// acos(x), |x| < 1: 2 atan2(sqrt(1 - x), sqrt(1 + x))
template<typename B>
qd acos_kernel(const B& x) {
	const qd a = sw::universal::atan2(sw::universal::sqrt(one_plus(x, -1)), sw::universal::sqrt(one_plus(x, 1)));
	return sw::universal::mul_pwr2(a, 2.0);
}

// 1 + s x exactly, in double-double: one_plus has two nonzero limbs
template<typename B>
dd one_plus_dd(const B& x, int s) {
	const qd v = one_plus(x, s);
	return dd(v[0], v[1]);
}

// asin and acos in double-double for the dd stage, from the same exact differences
template<typename B>
dd asin_dd(const B& x) {
	return sw::universal::atan2(to_dd(x), sw::universal::sqrt(one_plus_dd(x, -1) * one_plus_dd(x, 1)));
}

template<typename B>
dd acos_dd(const B& x) {
	const dd a = sw::universal::atan2(sw::universal::sqrt(one_plus_dd(x, -1)), sw::universal::sqrt(one_plus_dd(x, 1)));
	return sw::universal::mul_pwr2(a, 2.0);
}

// sinh(x), |x| inside the range screen
inline qd sinh_qd(const qd& x) {
	if (std::fabs(x[0]) < 0.5) {
		const qd e = sw::universal::expm1(x);
		return sw::universal::mul_pwr2(e + e / (e + qd(1.0)), 0.5);
	}
	return sw::universal::mul_pwr2(sw::universal::exp(x) - sw::universal::exp(-x), 0.5);
}

inline qd cosh_qd(const qd& x) {
	return sw::universal::mul_pwr2(sw::universal::exp(x) + sw::universal::exp(-x), 0.5);
}

// tanh(x) = expm1(2x) / (expm1(2x) + 2), and 1 - 2 e^(-2|x|) once that is all that is left
inline qd tanh_qd(const qd& x) {
	const bool negative = x[0] < 0.0;
	const qd a = negative ? -x : x;
	qd t;
	if (a[0] > 40.0) {
		t = qd(1.0) - sw::universal::mul_pwr2(sw::universal::exp(sw::universal::mul_pwr2(-a, 2.0)), 2.0);
	}
	else {
		const qd e = expm1_qd(sw::universal::mul_pwr2(a, 2.0));
		t = e / (e + qd(2.0));
	}
	return negative ? -t : t;
}

// asinh(x) = sign(x) log1p(|x| + x^2 / (1 + sqrt(1 + x^2))), log(2|x|) + 1/(4x^2) when huge
inline qd asinh_qd(const qd& x) {
	const bool negative = x[0] < 0.0;
	const qd a = negative ? -x : x;
	qd r;
	if (a[0] > 0x1p60) {
		r = sw::universal::log(sw::universal::mul_pwr2(a, 2.0)) + qd(0.25) / sw::universal::sqr(a);
	}
	else {
		const qd a2 = sw::universal::sqr(a);
		r = log1p_qd(a + a2 / (qd(1.0) + sw::universal::sqrt(qd(1.0) + a2)));
	}
	return negative ? -r : r;
}

// acosh(x), x > 1: log1p(t + sqrt(t (t + 2))) with t = x - 1 exact, log(2x) - 1/(4x^2) when huge
template<typename B>
qd acosh_kernel(const B& x) {
	const qd xq = to_qd(x);
	if (xq[0] > 0x1p60) return sw::universal::log(sw::universal::mul_pwr2(xq, 2.0)) - qd(0.25) / sw::universal::sqr(xq);
	const qd t = -one_plus(x, -1);
	return log1p_qd(t + sw::universal::sqrt(t * (t + qd(2.0))));
}

// atanh(x), |x| < 1: sign(x) log1p(2|x| / (1 - |x|)) / 2, 1 - |x| exact
template<typename B>
qd atanh_kernel(const B& x) {
	const B a = abs(x);
	const qd aq = to_qd(a);
	const qd r = sw::universal::mul_pwr2(log1p_qd(sw::universal::mul_pwr2(aq, 2.0) / one_plus(a, -1)), 0.5);
	return x.isneg() ? -r : r;
}

// a / b in double-double for a double b: one correction step on the double quotient, about 2^-104
// relative.  dd's operator/(dd, double) promotes b and divides dd by dd, at three times the cost.
inline dd div_double(const dd& a, double b) {
	const double q1 = a.high() / b;
	const double p = q1 * b;
	const double e = std::fma(q1, b, -p);                         // q1 b = p + e exactly
	const double q2 = (((a.high() - p) - e) + a.low()) / b;
	const double s = q1 + q2;
	return dd(s, q2 - (s - q1));
}

// e^a - 1 in double-double for |a| < 1/2, relative-accurate near 0: y = a / 2^k at most 2^-4,
// its Taylor series with the 1/n! of dd's exp, and k doublings e(2y) = e(y) (e(y) + 2), which do
// not cancel.  dd's expm1 divides by n at every term, 6 times slower; both measure 2^-103.
inline dd expm1_dd(const dd& a) {
	int k = 0;
	dd y = a;
	while (std::fabs(y.high()) > 0.0625) { y = sw::universal::mul_pwr2(y, 0.5); ++k; }
	dd p = sw::universal::sqr(y);
	dd s = y + sw::universal::mul_pwr2(p, 0.5);
	for (int i = 0; i < dd_inverse_factorial_table_size; ++i) {    // 1/3! to 1/17!: y^17 / 17! < 2^-116 |y|
		p *= y;
		const dd t = p * dd_inverse_factorial[i];
		s += t;
		if (std::fabs(t.high()) < 0x1p-110 * std::fabs(s.high())) break;
	}
	for (int j = 0; j < k; ++j) s = s * (s + dd(2.0));
	return s;
}

// The hyperbolic functions in double-double for the dd stage (#2316), in the forms of the qd
// kernels above: sinh and tanh near 0 from expm1, the inverse functions through log1p_dd of
// arguments that do not cancel, and 1 - x, x - 1 exact from one_plus_dd.
inline dd sinh_dd(const dd& x) {
	const bool negative = x.high() < 0.0;
	const dd a = negative ? -x : x;
	dd r;
	if (a.high() < 0.5) {
		const dd e = expm1_dd(a);
		r = sw::universal::mul_pwr2(e + e / (e + dd(1.0)), 0.5);
	}
	else {
		const dd e = sw::universal::exp(a);
		r = sw::universal::mul_pwr2(e - dd(1.0) / e, 0.5);
	}
	return negative ? -r : r;
}

inline dd cosh_dd(const dd& x) {
	const dd e = sw::universal::exp(x.high() < 0.0 ? -x : x);
	return sw::universal::mul_pwr2(e + dd(1.0) / e, 0.5);
}

// tanh(x) = expm1(2x) / (expm1(2x) + 2) below 1/2, 1 - 2 / (e^2|x| + 1) above, and 1 past 40,
// where 2 e^-80 is below 2^-114 of it
inline dd tanh_dd(const dd& x) {
	const bool negative = x.high() < 0.0;
	const dd a2 = sw::universal::mul_pwr2(negative ? -x : x, 2.0);
	dd t;
	if (a2.high() < 1.0) {
		const dd e = expm1_dd(a2);
		t = e / (e + dd(2.0));
	}
	else if (a2.high() > 80.0) {
		t = dd(1.0);
	}
	else {
		t = dd(1.0) - dd(2.0) / (sw::universal::exp(a2) + dd(1.0));
	}
	return negative ? -t : t;
}

// asinh(x) = sign(x) log1p(|x| + x^2 / (1 + sqrt(1 + x^2))), log(2|x|) + 1/(4x^2) when huge
inline dd asinh_dd(const dd& x) {
	const bool negative = x.high() < 0.0;
	const dd a = negative ? -x : x;
	dd r;
	if (a.high() > 0x1p60) {
		r = log_dd(sw::universal::mul_pwr2(a, 2.0)) + dd(0.25) / sw::universal::sqr(a);
	}
	else {
		const dd a2 = sw::universal::sqr(a);
		r = log1p_dd(a + a2 / (dd(1.0) + sw::universal::sqrt(dd(1.0) + a2)));
	}
	return negative ? -r : r;
}

// acosh(x), x > 1: log1p(t + sqrt(t (t + 2))) with t = x - 1 exact, log(2x) - 1/(4x^2) when huge
template<typename B>
dd acosh_dd(const B& x) {
	const dd xd = to_dd(x);
	if (xd.high() > 0x1p60) return log_dd(sw::universal::mul_pwr2(xd, 2.0)) - dd(0.25) / sw::universal::sqr(xd);
	const dd t = -one_plus_dd(x, -1);
	return log1p_dd(t + sw::universal::sqrt(t * (t + dd(2.0))));
}

// atanh(x), |x| < 1: sign(x) log1p(2|x| / (1 - |x|)) / 2, 1 - |x| exact
template<typename B>
dd atanh_dd(const B& x) {
	const B a = abs(x);
	const dd r = sw::universal::mul_pwr2(log1p_dd(sw::universal::mul_pwr2(to_dd(a), 2.0) / one_plus_dd(a, -1)), 0.5);
	return x.isneg() ? -r : r;
}

// erfc(a) in double-double for a >= 1, by the continued fraction of multidouble::erfc.  Its depth
// is set for dd: 640 / a^2 + 14 terms reach 2^-100 (measured against qd's erfc, a = 1 to 20), and
// 1000 / a^2 + 30 leaves a margin of 1.5 or more.  qd's depth, 4200 / a^2 + 40, is 4 times longer.
inline dd erfc_cf_dd(const dd& a) {
	const double x = a.high();
	const int depth = static_cast<int>(1000.0 / (x * x)) + 30;
	dd t = a;
	for (int n = depth; n >= 1; --n) t = a + dd(0.5 * n) / t;
	return sw::universal::exp(-sw::universal::sqr(a)) * multidouble::constant<dd>(multidouble::constants::one_over_sqrtpi) / t;
}

// erf(a) for 0 <= a < 6: (2a / sqrt(pi)) e^-a^2 sum_n (2a^2)^n / (2n + 1)!!, multidouble's series
// with the division by the odd integers in div_double, which makes it 3 times faster
inline dd erf_positive_dd(const dd& a) {
	const dd t = sw::universal::mul_pwr2(sw::universal::sqr(a), 2.0);
	dd term(1.0), sum(1.0);
	for (int n = 1; n < 4000; ++n) {
		term = div_double(term * t, static_cast<double>(2 * n + 1));
		sum += term;
		if (std::fabs(term.high()) < 0x1p-110 * std::fabs(sum.high())) break;
	}
	const dd two_over_sqrtpi = sw::universal::mul_pwr2(multidouble::constant<dd>(multidouble::constants::one_over_sqrtpi), 2.0);
	return two_over_sqrtpi * a * sw::universal::exp(-sw::universal::sqr(a)) * sum;
}

// erf and erfc in double-double for the dd stage (#2316), as multidouble's, with three changes:
// erf_positive_dd, the continued fraction of erfc_cf_dd, and erfc taking it from 2 instead of 3.  1 - erf(x) below 3
// cancels: at x = 3 it loses 15 bits, and dd's erfc there is off by 2^-88, past the budget.  At 2
// it loses 8.
inline dd erf_dd(const dd& x) {
	const bool negative = x.high() < 0.0;
	const dd a = negative ? -x : x;
	dd r;
	if (a.high() < 6.0)       r = erf_positive_dd(a);
	else if (a.high() > 27.3) r = dd(1.0);
	else                      r = dd(1.0) - erfc_cf_dd(a);
	return negative ? -r : r;
}

inline dd erfc_dd(const dd& x) {
	if (x.high() < 0.0) {
		const dd a = -x;
		if (a.high() < 6.0)  return dd(1.0) + erf_positive_dd(a);
		if (a.high() > 27.3) return dd(2.0);
		return dd(2.0) - erfc_cf_dd(a);
	}
	if (x.high() < 2.0) return dd(1.0) - erf_positive_dd(x);
	return erfc_cf_dd(x);
}

// the cube root, by Newton from a double seed: 53 -> 106 -> 212 bits, and one more for margin
inline qd cbrt_qd(const qd& a) {
	const bool negative = a[0] < 0.0;
	const qd m = negative ? -a : a;
	qd c(std::cbrt(m[0]));
	for (int i = 0; i < 3; ++i) {
		const qd c2 = sw::universal::sqr(c);
		c = c - (c2 * c - m) / (qd(3.0) * c2);
	}
	return negative ? -c : c;
}

// sqrt(x^2 + y^2 [+ z^2]), scaled so that the squares neither overflow nor underflow
inline qd hypot_qd(const qd& x, const qd& y, const qd& z = qd(0.0)) {
	int k = -100000;
	for (const qd* v : { &x, &y, &z }) if ((*v)[0] != 0.0) k = std::max(k, std::ilogb((*v)[0]));
	if (k == -100000) return qd(0.0);
	const qd xs = sw::universal::ldexp(x, -k), ys = sw::universal::ldexp(y, -k), zs = sw::universal::ldexp(z, -k);
	return sw::universal::ldexp(sw::universal::sqrt(sw::universal::sqr(xs) + sw::universal::sqr(ys) + sw::universal::sqr(zs)), k);
}

// the same in double-double for the dd stage (#2321): the scaling is exact, the squares and their
// sum of positive terms round at about 2^-105 relative, and the root halves that
inline dd hypot_dd(const dd& x, const dd& y, const dd& z = dd(0.0)) {
	int k = -100000;
	for (const dd* v : { &x, &y, &z }) if (v->high() != 0.0) k = std::max(k, std::ilogb(v->high()));
	if (k == -100000) return dd(0.0);
	const dd xs = sw::universal::ldexp(x, -k), ys = sw::universal::ldexp(y, -k), zs = sw::universal::ldexp(z, -k);
	return sw::universal::ldexp(sw::universal::sqrt(sw::universal::sqr(xs) + sw::universal::sqr(ys) + sw::universal::sqr(zs)), k);
}

// The gamma functions in double-double for the dd stage (#2321), in the forms of multidouble's
// (number/shared/multidouble_special.hpp), which the qd stage uses: Stirling from 30, the Taylor
// series at 1 and at 2 within 1/32, the shift lgamma(x + n) - log(x (x + 1) ... (x + n - 1))
// elsewhere in (0, 30), and the reflection for x < 0.  The Stirling sum is in Horner form in 1/y^2
// with its 12 terms fixed, where dd's own divides by y^(2k - 1) term by term: at y = 30 the 12th
// term is 2^-111 of the sum, and the first one left out 2^-118.  The logarithms are dd's own, with
// two Newton steps: log_dd's one step errs by about 2^-105 l^2, 2^-93 at the l = 72 of the shift's
// product, where the result can be far smaller than l.
inline dd lgamma_stirling_dd(const dd& y) {                       // y >= 30
	using multidouble::constant;
	namespace mc = multidouble::constants;
	constexpr int terms = 12;
	const dd u = dd(1.0) / y;
	const dd u2 = sw::universal::sqr(u);
	dd s = constant<dd>(mc::stirling[terms - 1]);
	for (int k = terms - 2; k >= 0; --k) s = s * u2 + constant<dd>(mc::stirling[k]);
	return (y - dd(0.5)) * sw::universal::log(y) - y + constant<dd>(mc::half_log_2pi) + s * u;
}

// lgamma(x) for x > 0, with the floor of its error bound (from_dd's magnitude_floor): the shift
// subtracts log(x ... (x + n - 1)) from a Stirling value near 70, so where lgamma is small its
// error, about 2^-98, is absolute.  Near 1 and 2 the Taylor series is relative-accurate (floor 0),
// and so is Stirling, whose value is at least 70.
inline dd lgamma_positive_dd(const dd& x, double& floor) {
	using multidouble::constant;
	namespace mc = multidouble::constants;
	floor = 0.0;
	if (x.high() >= 30.0) return lgamma_stirling_dd(x);
	const dd gamma = constant<dd>(mc::euler_gamma);
	const dd e1 = x - dd(1.0), e2 = x - dd(2.0);
	if (std::fabs(e1.high()) < 0.03125) return -gamma * e1 + multidouble::special_detail::lgamma_taylor(mc::lgamma_taylor_at_1, e1);
	if (std::fabs(e2.high()) < 0.03125) return (dd(1.0) - gamma) * e2 + multidouble::special_detail::lgamma_taylor(mc::lgamma_taylor_at_2, e2);
	floor = 1.0;
	dd product(1.0), y = x;
	while (y.high() < 30.0) { product *= y; y += dd(1.0); }
	return lgamma_stirling_dd(y) - sw::universal::log(product);
}

// lgamma(x) for a b-posit x that is not a pole, with the floor of its error bound.  For x < 0 the
// reflection log(pi / |sin(pi x)|) - lgamma(1 - x) cancels near the negative zeros of lgamma
// (x near -2.457 and -2.747, and next to each pole -n, about -n +- 1/n!, down to n near 18, past
// which no b-posit lies that close to a pole).  There both terms are at most about 40, the error is
// absolute, about 2^-100, and the floor is 1.
inline dd lgamma_dd(const dd& x, double& floor) {
	if (x.high() > 0.0) return lgamma_positive_dd(x, floor);
	const dd s = multidouble::special_detail::sin_pi(x);
	const dd pi = multidouble::constant<dd>(multidouble::constants::pi);
	double ignored = 0.0;
	const dd r = sw::universal::log(pi / multidouble::abs_value(s)) - lgamma_positive_dd(dd(1.0) - x, ignored);
	floor = 1.0;
	return r;
}

// Gamma(x) for a b-posit x that is not a pole and whose |Gamma(x)| is inside the b-posit's range:
// e^lgamma(x) for x > 0, pi / (sin(pi x) Gamma(1 - x)) for x < 0.  The relative error is that of
// e^l, the absolute error of l, at most about 2^-97 for l <= 180, the largest the range screen lets
// through; Gamma(1 - x) beyond double's range is formed in logarithms, as multidouble does.
inline dd tgamma_dd(const dd& x) {
	double floor = 0.0;
	if (x.high() > 0.0) return sw::universal::exp(lgamma_positive_dd(x, floor));
	const dd pi = multidouble::constant<dd>(multidouble::constants::pi);
	const dd one_minus = dd(1.0) - x;
	const dd s = multidouble::special_detail::sin_pi(x);
	if (one_minus.high() > 171.0) {
		const dd magnitude = sw::universal::exp(sw::universal::log(pi / multidouble::abs_value(s)) - lgamma_positive_dd(one_minus, floor));
		return s.high() < 0.0 ? -magnitude : magnitude;
	}
	return pi / (s * sw::universal::exp(lgamma_positive_dd(one_minus, floor)));
}

// atan2(y, x) for x > 0 and |y / x| < 2^-84.  atan(q) = q (1 - q^2/3 + ...) lies within
// 2^-168 of q (relative), too close for the engine to tell apart from q, so the general rule (ambiguous means on a
// midpoint) would be wrong whenever q itself is exactly a midpoint: atan(q) is then just
// below it in magnitude, and rounds toward zero.  Otherwise q is at least 2^-120 (relative)
// from every midpoint, being a ratio of two b-posits, and atan(q) rounds as q does.
template<typename B>
B atan2_tiny(const B& y, const B& x) {
	const qd q = to_qd(y) / to_qd(x);
	const B c = round_to<B>(q);
	// the midpoints on both sides of c, as odd integer m times 2^e
	struct dyadic { std::uint64_t m; int e; };
	auto value = [](const B& v) {
		const auto d = v.decode_fields();
		return dyadic{ (std::uint64_t(1) << d.nf) | d.frac, d.scale - static_cast<int>(d.nf) };
	};
	auto odd = [](dyadic v) { while (v.m != 0u && (v.m & 1u) == 0u) { v.m >>= 1; ++v.e; } return v; };
	const dyadic dy = odd(value(abs(y))), dx = odd(value(x));
	const B ac = abs(c);
	for (int side = 0; side < 2; ++side) {
		B nb(ac);
		if (side == 0) { if (ac == B(SpecificValue::maxpos)) continue; ++nb; }
		else           { if (ac == B(SpecificValue::minpos)) continue; --nb; }
		const dyadic a = value(ac), b = value(nb);
		const int e = std::min(a.e, b.e) - 1;
		const std::uint64_t sum = (a.m << (a.e - e)) + (b.m << (b.e - e));   // 2 mid / 2^e, below 2^63
		const dyadic mid = odd(dyadic{ sum, e - 1 });
		// |y| == mid * x exactly?
		std::uint64_t hi, lo;
		mul64(mid.m, dx.m, hi, lo);
		if (hi == 0u && lo == dy.m && mid.e + dx.e == dy.e) {
			const B toward_zero = (nb < ac) ? nb : ac;
			return y.isneg() ? -toward_zero : toward_zero;
		}
	}
	return c;
}

// -1 when y is not an integer, 0 when it is even, 1 when it is odd
template<typename B>
int integer_parity(const B& y) {
	if (y.iszero()) return 0;
	const auto d = y.decode_fields();
	const std::uint64_t sig = (std::uint64_t(1) << d.nf) | d.frac;
	const int e = d.scale - static_cast<int>(d.nf);              // y = sig 2^e
	if (e > 0) return 0;
	if (e == 0) return static_cast<int>(sig & 1u);
	if (-e > 62) return -1;                                      // |y| < 1
	const std::uint64_t mask = (std::uint64_t(1) << (-e)) - 1u;
	if ((sig & mask) != 0u) return -1;
	return static_cast<int>((sig >> (-e)) & 1u);
}

inline int integer_parity(double y) {
	if (std::isinf(y)) return 0;
	if (std::floor(y) != y) return -1;
	return (std::fmod(y, 2.0) != 0.0) ? 1 : 0;
}

}}} // namespace sw::universal::bposit_math
