#pragma once
// multidouble_api_checks.hpp: decimal parsing and stored-constant checks shared by the api tests of
// the multi-double types (dd, qd, dd_cascade, td_cascade, qd_cascade)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// These checks were the manual branches of the constants and identities tests, which printed their
// cases and returned success whatever they printed (#2205). Whether each stored constant is the
// nearest expansion of its value is checked separately, against an exact oracle, by
// multidouble_constants.hpp (#1849).
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <string>

namespace sw { namespace universal { namespace multidouble_verification {

	// |a - b| <= ulps * epsilon * |b|
	template<typename Real>
	bool within_eps(const Real& a, const Real& b, double ulps) {
		const Real tolerance = Real(ulps) * std::numeric_limits<Real>::epsilon() * abs(b);
		return abs(a - b) <= tolerance;
	}

	// 12.5e<k> in every exponent spelling (sign, leading zeros) parses to the same value: an exact
	// double for small k, and the same value as its normalized spelling 1.25e<k+1> for large k
	template<typename Real>
	int VerifyScientificParse(const std::string& tag, bool reportTestCases) {
		int nrOfFailedTests = 0;
		auto check = [&](const std::string& text, const Real& expected) {
			Real v{};
			if (!parse(text, v) || !(v == expected)) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << " parse(\"" << text << "\") is " << v << ", expected " << expected << '\n';
			}
		};
		const char* minus2[] = { "12.5e-2", "12.5e-02", "12.5e-002" };
		const char* minus1[] = { "12.5e-1", "12.5e-01", "12.5e-001" };
		const char* zero[]   = { "12.5e-0", "12.5e00", "12.5e000", "12.5e+0" };
		const char* plus1[]  = { "12.5e+1", "12.5e1", "12.5e+01", "12.5e+001" };
		const char* plus2[]  = { "12.5e2", "12.5e02", "12.5e002", "12.5e+2" };
		for (const char* t : minus2) check(t, Real(0.125));
		for (const char* t : minus1) check(t, Real(1.25));
		for (const char* t : zero)   check(t, Real(12.5));
		for (const char* t : plus1)  check(t, Real(125.0));
		for (const char* t : plus2)  check(t, Real(1250.0));
		const int large[] = { -200, -100, 100, 200 };
		for (int k : large) {
			Real normalized{};
			parse("1.25e" + std::to_string(k + 1), normalized);
			check("12.5e" + std::to_string(k), normalized);
			check("125e" + std::to_string(k - 1), normalized);
			check("0.125e" + std::to_string(k + 2), normalized);
		}
		return nrOfFailedTests;
	}

	// each entry's decimal digits parse to the stored constant, within ulps epsilons
	template<typename Real, typename Entry, std::size_t N>
	int VerifyDigitTable(const std::string& tag, const Entry (&table)[N], double ulps, bool reportTestCases) {
		int nrOfFailedTests = 0;
		for (const Entry& e : table) {
			const Real parsed(e.digits);
			if (!within_eps(parsed, e.value, ulps)) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << ' ' << e.name << ": " << e.digits << " parses to " << parsed << ", stored " << e.value << '\n';
			}
		}
		return nrOfFailedTests;
	}

	// one third built four ways, and 1 / sqrt(pi / 4) = 2 / sqrt(pi), agree within a few epsilons
	template<typename Real>
	int VerifyConstructions(const std::string& tag, const Real& pi_4, bool reportTestCases) {
		int nrOfFailedTests = 0;
		auto check = [&](const std::string& what, const Real& v, const Real& ref, double ulps) {
			if (!within_eps(v, ref, ulps)) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << ' ' << what << " is " << v << ", expected " << ref << '\n';
			}
		};
		const Real third = reciprocal(Real(3.0));
		check("1 / 3 parsed from 70 digits", Real("0.3333333333333333333333333333333333333333333333333333333333333333333333"), third, 1.0);
		check("1 / 3 as 1 / 3.0", Real(1.0) / Real(3.0), third, 1.0);
		check("3 * (1 / 3)", Real(3.0) * third, Real(1.0), 2.0);
		const Real two_over_sqrt_pi("1.12837916709551257389615890312154517168810125865799771368817144342128493688");
		check("1 / sqrt(pi / 4)", reciprocal(sqrt(pi_4)), two_over_sqrt_pi, 4.0);
		return nrOfFailedTests;
	}

}}} // namespace sw::universal::multidouble_verification
