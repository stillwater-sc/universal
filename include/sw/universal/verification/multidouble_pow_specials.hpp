#pragma once
// multidouble_pow_specials.hpp: the C99 Annex F special cases of pow for the multi-double types
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Shared by the pow suites of dd, qd, dd_cascade, td_cascade and qd_cascade. pow was exp(y log x)
// alone, so pow(-2, 2) and pow(1, inf) and pow(NaN, 0) were NaN, and pow(-0, 3) was +0 (#2325).
// Each expected value is the one C99 Annex F (F.10.4.4) gives, sign of zero included.
#include <cmath>
#include <iostream>
#include <limits>
#include <string>

namespace sw { namespace universal { namespace multidouble_verification {

	template<typename Real>
	int VerifyPowSpecialCases(const std::string& tag, bool reportTestCases) {
		int nrOfFailedTests = 0;
		const double inf = std::numeric_limits<double>::infinity();
		const double nan = std::numeric_limits<double>::quiet_NaN();
		// the result as a double: NaN, an infinity or a signed zero keep their identity
		auto check = [&](double x, double y, double want) {
			const double got = double(pow(Real(x), Real(y)));
			const bool ok = std::isnan(want) ? std::isnan(got)
			              : (got == want && std::signbit(got) == std::signbit(want));
			if (!ok) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << " pow(" << x << ", " << y << ") = " << got << ", expected " << want << '\n';
			}
		};
		// pow(x, +-0) = 1 and pow(1, y) = 1, NaN included
		for (double x : { 2.0, -2.0, 0.0, -0.0, inf, -inf, nan }) { check(x, 0.0, 1.0); check(x, -0.0, 1.0); }
		for (double y : { 2.5, -3.0, inf, -inf, nan }) check(1.0, y, 1.0);
		// otherwise a NaN operand gives NaN
		check(nan, 2.0, nan); check(2.0, nan, nan); check(-1.0, nan, nan);
		// a zero base: a pole for y < 0, the sign of zero kept for an odd integer y
		check(0.0, -3.0, inf);  check(-0.0, -3.0, -inf); check(-0.0, -2.0, inf); check(-0.0, -0.5, inf);
		check(0.0, 3.0, 0.0);   check(-0.0, 3.0, -0.0);  check(-0.0, 2.0, 0.0);  check(-0.0, 0.5, 0.0);
		check(-0.0, -inf, inf); check(0.0, inf, 0.0);
		// an infinite exponent
		check(-1.0, inf, 1.0);  check(-1.0, -inf, 1.0);
		check(0.5, inf, 0.0);   check(-0.5, inf, 0.0);   check(0.5, -inf, inf);  check(-0.5, -inf, inf);
		check(2.0, inf, inf);   check(-2.0, inf, inf);   check(2.0, -inf, 0.0);  check(-2.0, -inf, 0.0);
		// an infinite base
		check(inf, -1.0, 0.0);  check(inf, 0.5, inf);
		check(-inf, -3.0, -0.0); check(-inf, -2.0, 0.0); check(-inf, -0.5, 0.0);
		check(-inf, 3.0, -inf); check(-inf, 2.0, inf);   check(-inf, 0.5, inf);
		// a finite negative base: an integer y is |x|^y, negated for an odd y; otherwise NaN
		check(-2.0, 2.0, 4.0);  check(-2.0, 3.0, -8.0);  check(-2.0, -1.0, -0.5); check(-2.0, -2.0, 0.25);
		check(-8.0, 1.0 / 3.0, nan); check(-1.0, 0.5, nan);
		check(-1.0, 1e300, 1.0);   // an integer y beyond 2^53 is even
		// the negative-base results equal the positive-base ones, limb for limb
		for (double y : { 2.0, 3.0, 7.0, -5.0, 31.0 }) {
			const Real p = pow(Real(1.375), Real(y)), n = pow(Real(-1.375), Real(y));
			const bool odd = std::fmod(y, 2.0) != 0.0;
			if (!(odd ? (n == -p) : (n == p))) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << " pow(-1.375, " << y << ") != " << (odd ? "-" : "") << "pow(1.375, " << y << ")\n";
			}
		}
		// an odd y whose parity is in a lower limb: 2^60 + 1 is y[0] = 2^60 and y[1] = 1, so the parity
		// of y[0] alone says even (#2329, from QA sweep #2334); 2^60 + 2 is even
		{
			const Real big = Real(std::ldexp(1.0, 60)) + Real(1.0), bigEven = Real(std::ldexp(1.0, 60)) + Real(2.0);
			auto expect = [&](const Real& x, const Real& y, double want, const char* what) {
				const double got = double(pow(x, y));
				if (got != want || std::signbit(got) != std::signbit(want)) {
					++nrOfFailedTests;
					if (reportTestCases) std::cerr << "FAIL: " << tag << ' ' << what << " = " << got << ", expected " << want << '\n';
				}
			};
			if (big[1] == 1.0) {   // the type holds 2^60 + 1 exactly
				expect(Real(-1.0), big, -1.0, "pow(-1, 2^60 + 1)");
				expect(Real(-1.0), -big, -1.0, "pow(-1, -(2^60 + 1))");
				expect(Real(-0.0), big, -0.0, "pow(-0, 2^60 + 1)");
				expect(Real(-0.0), -big, -inf, "pow(-0, -(2^60 + 1))");
				expect(Real(-inf), -big, -0.0, "pow(-inf, -(2^60 + 1))");
				expect(Real(-inf), big, -inf, "pow(-inf, 2^60 + 1)");
				expect(Real(-1.0), bigEven, 1.0, "pow(-1, 2^60 + 2)");
				expect(Real(-0.0), bigEven, 0.0, "pow(-0, 2^60 + 2)");
			}
			else {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << " does not hold 2^60 + 1\n";
			}
		}
		// pow(x, double) goes through the same cases
		{
			const double got = double(pow(Real(-2.0), 3.0));
			if (got != -8.0) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << " pow(-2, 3.0) = " << got << '\n';
			}
		}
		return nrOfFailedTests;
	}

}}} // namespace sw::universal::multidouble_verification
