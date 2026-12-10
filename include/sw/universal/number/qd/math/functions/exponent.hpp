#pragma once
// exponent.hpp: exponent functions for quad-double (qd) floating-point
//
// algorithms courtesy Scibuilders, Jack Poulson
// 
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <universal/number/shared/multidouble_exact.hpp>

namespace sw { namespace universal {

	// fwd reference
	qd ldexp(const qd&, int);

    constexpr unsigned qd_inverse_factorial_table_size = 15;
    static const qd qd_inverse_factorial[qd_inverse_factorial_table_size] = {
        qd(1.66666666666666657e-01,  9.25185853854297066e-18,  5.13581318503262866e-34,  2.85094902409834186e-50),  // 1/3!
        qd(4.16666666666666644e-02,  2.31296463463574266e-18,  1.28395329625815716e-34,  7.12737256024585466e-51),  // 1/4!
        qd(8.33333333333333322e-03,  1.15648231731787138e-19,  1.60494162032269652e-36,  2.22730392507682967e-53),  // 1/5!
        qd(1.38888888888888894e-03, -5.30054395437357706e-20, -1.73868675534958776e-36, -1.63335621172300840e-52),  // 1/6!
        qd(1.98412698412698413e-04,  1.72095582934207053e-22,  1.49269123913941271e-40,  1.29470326746002471e-58),  // 1/7!
        qd(2.48015873015873016e-05,  2.15119478667758816e-23,  1.86586404892426588e-41,  1.61837908432503088e-59),  // 1/8!
        qd(2.75573192239858925e-06, -1.85839327404647208e-22,  8.49175460488199287e-39, -5.72661640789429621e-55),  // 1/9!
        qd(2.75573192239858883e-07,  2.37677146222502973e-23, -3.26318890334088294e-40,  1.61435111860404415e-56),  // 1/10!
        qd(2.50521083854417202e-08, -1.44881407093591197e-24,  2.04267351467144546e-41, -8.49632672007163175e-58),  // 1/11!
        qd(2.08767569878681002e-09, -1.20734505911325997e-25,  1.70222792889287100e-42,  1.41609532150396700e-58),  // 1/12!
        qd(1.60590438368216133e-10,  1.25852945887520981e-26, -5.31334602762985031e-43,  3.54021472597605528e-59),  // 1/13!
        qd(1.14707455977297245e-11,  2.06555127528307454e-28,  6.88907923246664603e-45,  5.72920002655109095e-61),  // 1/14!
        qd(7.64716373181981641e-13,  7.03872877733453001e-30, -7.82753927716258345e-48,  1.92138649443790242e-64),  // 1/15!
        qd(4.77947733238738525e-14,  4.39920548583408126e-31, -4.89221204822661465e-49,  1.20086655902368901e-65),  // 1/16!
        qd(2.81145725434552060e-15,  1.65088427308614326e-31, -2.87777179307447918e-50,  4.27110689256293549e-67)   // 1/17!
    };

    inline qd exp(const qd& x) {
        /* Strategy:  We first reduce the size of x by noting that

                exp(kr + m * log(2)) = 2^m * exp(r)^k

           where m and k are integers.  By choosing m appropriately
           we can make |kr| <= log(2) / 2 = 0.347.  Then exp(r) is
           evaluated using the familiar Taylor series.  Reducing the
           argument substantially speeds up the convergence.
         */

        constexpr double k = double(1ull << 16);
        constexpr double inv_k = 1.0 / k;

        // e^x rounds to 0 below ln(2^-1075) = -745.13, half the smallest subnormal (#1709, #2204)
        if (x[0] <= -745.2) return qd(0.0);

        if (x[0] >= 709.8) return qd(SpecificValue::infpos);  // ln(DBL_MAX) ~= 709.78

        if (x.iszero()) return qd(1.0);

        if (x.isone()) return qd_e;

        double m = std::floor(x[0] / qd_ln2[0] + 0.5);
        qd r = mul_pwr2(multidouble::reduce_ln2(x, m), inv_k);
        qd s, p, t;
        double thresh = inv_k * qd_eps;

        p = sqr(r);
        s = r + mul_pwr2(p, 0.5);
        int i = 0;
        do {
            p *= r;
            t = p * qd_inverse_factorial[i++];
            s += t;
        } while (std::abs(double(t)) > thresh && i < 14);

        s = mul_pwr2(s, 2.0) + sqr(s);
        s = mul_pwr2(s, 2.0) + sqr(s);
        s = mul_pwr2(s, 2.0) + sqr(s);
        s = mul_pwr2(s, 2.0) + sqr(s);
        s = mul_pwr2(s, 2.0) + sqr(s);
        s = mul_pwr2(s, 2.0) + sqr(s);
        s = mul_pwr2(s, 2.0) + sqr(s);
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
    inline qd exp2(const qd& x) {
	    return multidouble::exp2(x);   // the reduction formed exactly (#2179)
    }

    // Base-10 exponential function
    inline qd exp10(const qd& x) {
	    return multidouble::exp10(x);   // the reduction formed exactly (#2179)
    }

    // Base-e exponential function exp(x)-1
    // For small |x|, use Taylor series to avoid catastrophic cancellation
    inline qd expm1(const qd& x) {
        if (x.iszero()) return x;   // expm1(-0) is -0 (#2032)
        if (std::abs(x[0]) < 0.5) {
            qd s = x;
            qd term = x;
            for (int i = 2; i < 50; ++i) {
                term *= x / qd(i);
                s += term;
                if (std::abs(double(term)) < qd_eps * std::abs(double(s))) break;
            }
            return s;
        }
        return exp(x) - 1.0;
    }


}} // namespace sw::universal
