#pragma once
// multidouble_decimal_output.hpp: decimal output of the multi-double types (dd, qd, dd_cascade,
// td_cascade, qd_cascade) is correctly rounded, and reads back
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The multi-doubles printed by scaling with a power of ten and peeling off one digit at a time in
// their own arithmetic, so the last digits were not correctly rounded: dd printed at 34
// significant digits did not parse back to itself for 1 value in 3, and print, parse, print
// changed the string at 31 to 33 digits. Fixed notation took its digit count from log10 truncated
// toward zero, so every |x| < 1 printed a decade off, patched by moving the point (#2226).
//
// The checks, for a Real holding N limbs:
//   - a value a double holds prints exactly as std::ostream prints that double, scientific and fixed;
//   - multi-limb values print their exact decimal expansion, a tie and the sticky bit across limbs
//     included;
//   - print, parse, print gives the same string at every precision;
//   - a value whose limbs are all in use, printed with enough digits to resolve half a unit in the
//     last place of its last limb, parses back to itself, and any value parses back from its exact
//     expansion. No fixed digit count does this for every value: the limbs of a multi-double are
//     not one fixed-width significand, and a value with a small or zero last limb has neighbours
//     closer than 2^-digits.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <iomanip>
#include <ios>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>

namespace sw { namespace universal { namespace multidouble_verification {

	template<typename T>
	std::string print_as(const T& v, std::ios_base::fmtflags floatfield, int precision) {
		std::ostringstream os;
		os.setf(floatfield, std::ios_base::floatfield);
		os << std::setprecision(precision) << v;
		return os.str();
	}

	template<typename Real>
	int VerifyDecimalOutput(const std::string& tag, bool reportTestCases) {
		constexpr unsigned N = static_cast<unsigned>(sizeof(Real) / sizeof(double));
		static_assert(N >= 2 && N <= 4, "a multi-double of 2 to 4 limbs");
		int nrOfFailedTests = 0;
		auto check = [&](bool ok, const std::string& what) {
			if (!ok) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << ' ' << what << '\n';
			}
		};
		auto expect = [&](const std::string& got, const std::string& want, const std::string& what) {
			check(got == want, what + ": " + got + " != " + want);
		};

		// a value a double holds prints as the double does
		{
			std::mt19937_64 rng(2226);
			auto viaDouble = [&](double d) {
				const Real a(d);
				for (int p : { 0, 1, 2, 5, 16, 17, 20, 30 }) {
					std::ostringstream at;
					at << std::hexfloat << d << " at precision " << p;
					expect(print_as(a, std::ios_base::scientific, p), print_as(d, std::ios_base::scientific, p), "scientific " + at.str());
					if (std::fabs(d) < 1.0e30) {
						expect(print_as(a, std::ios_base::fixed, p), print_as(d, std::ios_base::fixed, p), "fixed " + at.str());
					}
				}
			};
			// ties at the last digit, carries into a new decade, |x| < 1, the ends of the range
			for (double d : { 0.5, 1.5, 2.5, 0.125, 0.375, 1.25, 9.5, 99.5, 0.05, 0.95, 9.999999, 0.0009999,
			                  2.1280577413550459e-06, 0.0108512301779915, 1.0e22, 1.0e23, 5.0e-324,
			                  2.2250738585072014e-308, 1.7976931348623157e308, 1.0, 10.0, 123456789.0 }) {
				viaDouble(d);
				viaDouble(-d);
			}
			for (int k = 0; k < 500; ++k) {
				const std::uint64_t bits = rng();
				double d;
				std::memcpy(&d, &bits, sizeof d);
				if (std::isfinite(d) && d != 0.0) viaDouble(d);
			}
		}

		// the exact expansion of a multi-limb value: a tie, and the sticky bit in a lower limb
		{
			const Real tiny(std::ldexp(1.0, -200));
			expect(print_as(Real(0.125), std::ios_base::fixed, 2), "0.12", "0.125 fixed 2 (tie to even)");
			expect(print_as(Real(0.125) + tiny, std::ios_base::fixed, 2), "0.13", "0.125 + 2^-200 fixed 2");
			expect(print_as(Real(0.125) - tiny, std::ios_base::fixed, 2), "0.12", "0.125 - 2^-200 fixed 2");
			expect(print_as(Real(1.25) + tiny, std::ios_base::scientific, 1), "1.3e+00", "1.25 + 2^-200 scientific 1");
			expect(print_as(Real(1.25) - tiny, std::ios_base::scientific, 1), "1.2e+00", "1.25 - 2^-200 scientific 1");
			expect(print_as(Real(9007199254740993LL), std::ios_base::fixed, 0), "9007199254740993", "2^53 + 1 fixed 0");
			expect(print_as(Real(1.0) + Real(std::ldexp(1.0, -100)), std::ios_base::scientific, 40),
			       "1.0000000000000000000000000000007888609052e+00", "1 + 2^-100 scientific 40");
			expect(print_as(Real(1.0) - Real(std::ldexp(1.0, -80)), std::ios_base::scientific, 33),
			       "9.999999999999999999999991728193874e-01", "1 - 2^-80 scientific 33");
			expect(print_as(Real(1.0) - Real(std::ldexp(1.0, -80)), std::ios_base::fixed, 20),
			       "1.00000000000000000000", "1 - 2^-80 fixed 20 (carries into the units)");
		}

		// a limb that is not finite decides the output, whichever limb it is: a raw {1, inf} printed 0
		{
			const double inf = std::numeric_limits<double>::infinity();
			Real a(1.0);
			a[1] = inf;
			expect(print_as(a, std::ios_base::scientific, 5), "inf", "{1, +inf} scientific");
			expect(print_as(a, std::ios_base::fixed, 5), "inf", "{1, +inf} fixed");
			a[1] = -inf;
			expect(print_as(a, std::ios_base::scientific, 5), "-inf", "{1, -inf} scientific");
			a[1] = std::numeric_limits<double>::quiet_NaN();
			expect(print_as(a, std::ios_base::fixed, 5), "nan", "{1, nan} fixed");
		}

		// a precision past int: 2^32 - 1 narrowed to -1 and wrote the terminator into the string
		if constexpr (sizeof(std::streamsize) > sizeof(int)) {
			const std::streamsize huge = static_cast<std::streamsize>(0xFFFFFFFFll);
			std::ostringstream os;
			os << std::scientific;
			os.precision(huge);   // std::setprecision takes an int
			os << Real(1.25);
			const std::string out = os.str();
			check(out.find('\0') == std::string::npos && out.rfind("1.25000", 0) == 0 && out.size() > 1000,
			      "scientific at precision 2^32 - 1");
		}

		// a lower limb far below the leading one reads back from the exact expansion, k + 1 digits:
		// the parse kept 53 * N + 20 bits and dropped it
		for (int k : { 120, 200, 400, 700 }) {
			const Real a = Real(1.0) + Real(std::ldexp(1.0, -k));
			Real b;
			parse(print_as(a, std::ios_base::scientific, k), b);
			bool same = true;
			for (unsigned i = 0; i < N; ++i) same = same && (b[i] == a[i]);
			check(same, "1 + 2^-" + std::to_string(k) + " reads back from its " + std::to_string(k + 1) + " digits");
		}

		// the widest span an expansion can take, {2^1023, 2^-1074}, reads back from its exact
		// expansion, and a padded spelling of a value parses as the short one does: the parse
		// capped its width at 1984 bits and counted trailing zeros toward it
		{
			Real a(std::ldexp(1.0, 1023));
			a[1] = std::ldexp(1.0, -1074);
			Real b;
			parse(print_as(a, std::ios_base::scientific, 1500), b);
			bool same = true;
			for (unsigned i = 0; i < N; ++i) same = same && (b[i] == a[i]);
			check(same, "{2^1023, 2^-1074} reads back from its exact expansion");

			const Real c = Real(1.0) + Real(std::ldexp(1.0, -54));
			Real shortForm, padded;
			const bool okShort = parse(print_as(c, std::ios_base::fixed, 54), shortForm);
			const bool okPadded = parse(print_as(c, std::ios_base::fixed, 5600), padded);
			same = okShort && okPadded;
			for (unsigned i = 0; i < N; ++i) same = same && (shortForm[i] == c[i]) && (padded[i] == c[i]);
			check(same, "1 + 2^-54 parses at 54 and at 5600 fraction digits");
		}

		// products as #2226 measured them, and the same with a lower limb pushed further down
		{
			Real base;
			parse("125.125125125125125125125125125125125125125125125125125125125125125", base);
			std::mt19937_64 rng(2205);
			std::uniform_real_distribution<double> dist(-1048576.0, 1048576.0);
			std::uniform_int_distribution<int> shift(40, 80);
			for (int k = 0; k < 300; ++k) {
				Real a = base * Real(dist(rng));
				if (k & 1) a += Real(dist(rng)) * Real(std::ldexp(1.0, -shift(rng)));

				// print, parse, print is stable at every precision
				for (int p = 1; p <= static_cast<int>(16 * N) + 2; ++p) {
					const std::string s1 = print_as(a, std::ios_base::scientific, p);
					Real b;
					parse(s1, b);
					expect(print_as(b, std::ios_base::scientific, p), s1, "print, parse, print at precision " + std::to_string(p));
				}

				// with every limb in use, enough digits to resolve half a unit in the last place of the
				// last limb: a reads back. A zero limb is a spare one, and the nearest value to the
				// string uses it for the string's own rounding error.
				bool allLimbs = true;
				for (unsigned i = 0; i < N; ++i) allLimbs = allLimbs && (a[i] != 0.0);
				if (!allLimbs) continue;
				int top = 0, bottom = 0;
				(void)std::frexp(a[0], &top);
				for (unsigned i = 0; i < N; ++i) {
					if (a[i] != 0.0) { (void)std::frexp(a[i], &bottom); }
				}
				bottom -= 54;   // half an ulp of the last nonzero limb
				const int digits = static_cast<int>(std::ceil((top - bottom) * 0.30103)) + 2;
				const std::string s = print_as(a, std::ios_base::scientific, digits);
				Real b;
				parse(s, b);
				bool same = true;
				for (unsigned i = 0; i < N; ++i) same = same && (b[i] == a[i]);
				check(same, "round trip at " + std::to_string(digits + 1) + " digits: " + s);
			}
		}
		return nrOfFailedTests;
	}

}}} // namespace sw::universal::multidouble_verification
