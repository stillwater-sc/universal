#pragma once
// exponent.hpp: exponent functions for double-double (dd) floating-point
//
// base algorithm strategy courtesy Scibuilder, Jack Poulson
// 
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <universal/number/shared/multidouble_exact.hpp>

namespace sw { namespace universal {

	// fwd reference
	inline dd ldexp(const dd&, int);

	constexpr int dd_inverse_factorial_table_size = 15;
	constexpr dd dd_inverse_factorial[dd_inverse_factorial_table_size] = {
		dd(1.66666666666666657e-01,  9.25185853854297066e-18),  // 1/3!
		dd(4.16666666666666644e-02,  2.31296463463574266e-18),  // 1/4!
		dd(8.33333333333333322e-03,  1.15648231731787138e-19),  // 1/5!
		dd(1.38888888888888894e-03, -5.30054395437357706e-20),  // 1/6!
		dd(1.98412698412698413e-04,  1.72095582934207053e-22),  // 1/7!
		dd(2.48015873015873016e-05,  2.15119478667758816e-23),  // 1/8!
		dd(2.75573192239858925e-06, -1.85839327404647208e-22),  // 1/9!
		dd(2.75573192239858883e-07,  2.37677146222502973e-23),  // 1/10!
		dd(2.50521083854417202e-08, -1.44881407093591197e-24),  // 1/11!
		dd(2.08767569878681002e-09, -1.20734505911325997e-25),  // 1/12!
		dd(1.60590438368216133e-10,  1.25852945887520981e-26),  // 1/13!
		dd(1.14707455977297245e-11,  2.06555127528307454e-28),  // 1/14!
		dd(7.64716373181981641e-13,  7.03872877733453001e-30),  // 1/15!
		dd(4.77947733238738525e-14,  4.39920548583408126e-31),  // 1/16!
		dd(2.81145725434552060e-15,  1.65088427308614326e-31)   // 1/17!
	};

	// Base-e exponential function
	inline dd exp(const dd& a) {
		/* Strategy:  We first reduce the size of x by noting that
     
			exp(kr + m * log(2)) = 2^m * exp(r)^k

		where m and k are integers.  By choosing m appropriately
		we can make |kr| <= log(2) / 2 = 0.347.  Then exp(r) is 
		evaluated using the familiar Taylor series.  Reducing the 
		argument substantially speeds up the convergence.       */  

		const double k = 512.0;
		const double inv_k = 1.0 / k;

		// e^x rounds to 0 below ln(2^-1075) = -745.13, half the smallest subnormal (#1709, #2204)
		if (a.high() <= -745.2) return dd(0.0);

		if (a.high() >=  709.8) return dd(SpecificValue::infpos);  // ln(DBL_MAX) ~= 709.78

		if (a.iszero()) return dd(1.0);

		if (a.isone()) return dd_e;

		double m = std::floor(a.high() / dd_log2.high() + 0.5);
		dd r = mul_pwr2(multidouble::reduce_ln2(a, m), inv_k);
		dd s, t, p;

		p = sqr(r);
		s = r + mul_pwr2(p, 0.5);
		p *= r;
		t = p * dd_inverse_factorial[0];
		int i = 0;
		do {
			s += t;
			p *= r;
			++i;
			t = p * dd_inverse_factorial[i];
		} while (std::abs(double(t)) > inv_k * dd_eps && i < 14);

		s += t;

		s = mul_pwr2(s, 2.0) + sqr(s);
		s = mul_pwr2(s, 2.0) + sqr(s);
		s = mul_pwr2(s, 2.0) + sqr(s);
		s = mul_pwr2(s, 2.0) + sqr(s);
		s = mul_pwr2(s, 2.0) + sqr(s);
		s = mul_pwr2(s, 2.0) + sqr(s);
		s = mul_pwr2(s, 2.0) + sqr(s);
		s = mul_pwr2(s, 2.0) + sqr(s);
		s = mul_pwr2(s, 2.0) + sqr(s);
		s += 1.0;

		return multidouble::scale_or_inf(s, static_cast<int>(m));   // an overflow is the canonical inf (#2204)
	}

	// Base-2 exponential function
	inline dd exp2(const dd& x) {
		return multidouble::exp2(x);   // the reduction formed exactly (#2179)
	}

	// Base-10 exponential function
	inline dd exp10(const dd& x) {
		return multidouble::exp10(x);   // the reduction formed exactly (#2179)
	}

	// Base-e exponential function exp(x)-1
	// For small |x|, use Taylor series to avoid catastrophic cancellation in exp(x)-1
	inline dd expm1(const dd& x) {
		if (x.iszero()) return x;   // expm1(-0) is -0 (#2032)
		if (std::abs(x.high()) < 0.5) {
			// Taylor series: expm1(x) = x + x^2/2! + x^3/3! + ...
			dd s = x;
			dd term = x;
			for (int i = 2; i < 30; ++i) {
				term *= x / dd(i);
				s += term;
				if (std::abs(term.high()) < dd_eps * std::abs(s.high())) break;
			}
			return s;
		}
		return exp(x) - 1.0;
	}


}} // namespace sw::universal
