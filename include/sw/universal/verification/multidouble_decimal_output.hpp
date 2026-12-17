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
//   - a value a double holds prints exactly as std::ostream prints that double, scientific, fixed and
//     with no float field, which is %g (#2252), showpoint included;
//   - max_digits10 is ceil((digits + 2 (N - 1)) * log10(2)) + 1, and the densest expansions read
//     back at it (#2253, #2259);
//   - width, fill, left and internal place the padding as for a double, after a '+' too (#2259);
//   - a zero is negative only when every limb is zero and the leading one is -0.0, in print and
//     parse alike; limbs that cancel exactly print +0 (#2246);
//   - multi-limb values print their exact decimal expansion, a tie and the sticky bit across limbs
//     included;
//   - print, parse, print gives the same string at every precision, for values inside the range:
//     a first print that rounds past the largest finite value (dd(DBL_MAX) at precision 0 is
//     2e+308) parses to an infinite limb;
//   - a value whose limbs are all in use, printed with enough digits to resolve half a unit in the
//     last place of its last limb, parses back to itself, and any value parses back from its exact
//     expansion. Parsing gives the nearest leading limb, so a value whose leading limb sits on a
//     midpoint can read back as other limbs of the same sum: dd(1, 2^-53) printed to 38 digits is
//     a little above the midpoint, and reads back as {1 + 2^-52, -2^-53}. No fixed digit count does this for every value: the limbs of a multi-double are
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

	template<typename T>
	std::string print_with(const T& v, std::ios_base::fmtflags flags, int precision) {
		std::ostringstream os;
		os.flags(flags);
		os << std::setprecision(precision) << v;
		return os.str();
	}

	// %g without showpoint removes the trailing zeros of the fraction and a bare '.' (C17 7.21.6.1).
	// Apple's libc keeps one when rounding carries into a new power of ten (%.2g of -199.6 prints
	// -2.0e+02 there), so a host's %g string is normalized to the standard before a comparison; on a
	// conforming host this changes nothing (#2231)
	inline std::string standard_general(std::string s) {
		const std::size_t ePos = s.find_first_of("eE");
		const std::string tail = (ePos == std::string::npos) ? std::string() : s.substr(ePos);
		std::string body = (ePos == std::string::npos) ? s : s.substr(0, ePos);
		if (body.find('.') != std::string::npos) {
			while (!body.empty() && body.back() == '0') body.pop_back();
			if (!body.empty() && body.back() == '.') body.pop_back();
		}
		return body + tail;
	}

	// the decimal digits of 5^k, most significant first: 2^-k = 5^k * 10^-k
	inline std::string five_to_the(unsigned k) {
		std::string d = "1";   // least significant first while multiplying
		for (unsigned i = 0; i < k; ++i) {
			int carry = 0;
			for (char& c : d) {
				const int v = (c - '0') * 5 + carry;
				c = static_cast<char>('0' + v % 10);
				carry = v / 10;
			}
			while (carry) { d.push_back(static_cast<char>('0' + carry % 10)); carry /= 10; }
		}
		return std::string(d.rbegin(), d.rend());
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
		// parse into b and compare every limb with a; a parse failure is a failure, not a read of b
		auto readsBack = [&](const std::string& text, const Real& a, const std::string& what) {
			Real b(0.0);
			if (!parse(text, b)) { check(false, what + ": parse refused the text"); return; }
			bool same = true;
			for (unsigned i = 0; i < N; ++i) same = same && (b[i] == a[i]);
			check(same, what);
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
					// no float field is %g, as for a double (#2252)
					expect(print_as(a, std::ios_base::fmtflags(0), p), standard_general(print_as(d, std::ios_base::fmtflags(0), p)), "defaultfloat " + at.str());
				}
				const std::ios_base::fmtflags style = std::ios_base::uppercase | std::ios_base::showpos;
				expect(print_with(a, style, 6), standard_general(print_with(d, style, 6)), "defaultfloat uppercase showpos of " + std::to_string(d));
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

		// the sign and zero-ness of the sum, not of the leading limb: {0, 1} printed 0, {1, -2} printed 1
		{
			Real a(0.0);
			a[1] = 1.0;
			expect(print_as(a, std::ios_base::scientific, 1), "1.0e+00", "{0, 1} scientific");
			Real b(1.0);
			b[1] = -2.0;
			expect(print_as(b, std::ios_base::scientific, 1), "-1.0e+00", "{1, -2} scientific");
			expect(print_as(b, std::ios_base::fixed, 1), "-1.0", "{1, -2} fixed");
			Real c(1.0);
			c[1] = -1.0;
			expect(print_as(c, std::ios_base::fixed, 1), "0.0", "{1, -1} fixed");
		}

		// a zero's sign is the sign bit of its leading limb, and only an all-zero value has one:
		// -0 printed without its sign, parse("-0") gave +0, and {-1, 1} printed -0.0 while {1, -1}
		// printed 0.0 (#2246)
		{
			const std::ios_base::fmtflags defaultfloat = std::ios_base::fmtflags(0);
			const Real negZero(-0.0);
			expect(print_as(negZero, std::ios_base::scientific, 3), "-0.000e+00", "-0 scientific");
			expect(print_as(negZero, std::ios_base::fixed, 3), "-0.000", "-0 fixed");
			{
				const std::string s = print_as(negZero, defaultfloat, 6);
				check(s.size() > 1 && s[0] == '-' && s[1] == '0', "-0 default notation: " + s);
			}
			expect(print_as(Real(0.0), std::ios_base::scientific, 3), "0.000e+00", "+0 scientific");
			expect(print_as(Real(0.0), std::ios_base::fixed, 3), "0.000", "+0 fixed");
			// a -0 in a lower limb does not sign the value: the leading limb is +0
			Real lowNegZero(0.0);
			lowNegZero[N - 1] = -0.0;
			expect(print_as(lowNegZero, std::ios_base::fixed, 1), "0.0", "{+0, ..., -0} fixed");

			// limbs that cancel exactly are +0, in either order, in every notation
			for (double lead : { -1.0, 1.0 }) {
				Real c(lead);
				c[1] = -lead;
				const std::string what = std::string("{") + (lead < 0 ? "-1, 1" : "1, -1") + "}";
				expect(print_as(c, std::ios_base::scientific, 1), "0.0e+00", what + " scientific");
				expect(print_as(c, std::ios_base::fixed, 1), "0.0", what + " fixed");
				const std::string s = print_as(c, defaultfloat, 6);
				check(!s.empty() && s[0] == '0', what + " default notation: " + s);
			}

			// parse: a leading '-' on a zero gives a leading limb of -0.0, every limb zero
			for (const char* text : { "-0", "-0.0e+00", "-0.000", "-0e-400", "-1e-400" }) {
				Real b(1.0);
				if (!parse(text, b)) { check(false, std::string(text) + ": parse refused the text"); continue; }
				bool zero = true;
				for (unsigned i = 0; i < N; ++i) zero = zero && (b[i] == 0.0);
				check(zero && std::signbit(b[0]), std::string("parse(\"") + text + "\") is -0");
			}
			for (const char* text : { "0", "+0", "0.0e+00" }) {
				Real b(1.0);
				if (!parse(text, b)) { check(false, std::string(text) + ": parse refused the text"); continue; }
				check(b[0] == 0.0 && !std::signbit(b[0]), std::string("parse(\"") + text + "\") is +0");
			}

			// print, parse, print keeps -0
			for (std::ios_base::fmtflags f : { std::ios_base::scientific, std::ios_base::fixed }) {
				const std::string s1 = print_as(negZero, f, 4);
				Real b(1.0);
				if (!parse(s1, b)) { check(false, s1 + ": parse refused the text"); continue; }
				expect(print_as(b, f, 4), s1, "-0 print, parse, print");
			}
		}

		// no float field prints %g, as std::ostream prints a double: precision significant digits (0
		// counts as 1), fixed for a rounded decimal exponent in [-4, precision), scientific otherwise,
		// trailing zeros removed unless showpoint. It printed scientific, and ignored showpoint (#2252)
		{
			const std::ios_base::fmtflags general = std::ios_base::fmtflags(0);
			const std::ios_base::fmtflags showpoint = std::ios_base::showpoint;
			struct Case { double value; std::ios_base::fmtflags flags; int precision; const char* want; };
			const Case cases[] = {
				// the table of #2252
				{ 1.0, general, 6, "1" }, { 0.5, general, 6, "0.5" }, { 100.0, general, 6, "100" },
				{ 123.456, general, 6, "123.456" }, { 1.0e-05, general, 6, "1e-05" }, { 0.0, general, 6, "0" },
				{ 1.0, general, 0, "1" }, { 123.456, general, 0, "1e+02" }, { -0.0, general, 6, "-0" },
				// the exponent bounds: fixed for -4 <= X < P
				{ 0.0001, general, 6, "0.0001" }, { 0.00001234, general, 3, "1.23e-05" },
				{ 123456.0, general, 6, "123456" }, { 1234567.0, general, 6, "1.23457e+06" },
				// rounding carries into a new power of ten, and so out of the fixed range
				{ 9.9999996, general, 7, "10" }, { 999999.5, general, 6, "1e+06" }, { 9.5, general, 1, "1e+01" },
				{ -199.6, general, 2, "-2e+02" }, { 0.000099996, general, 4, "0.0001" },
				// ties to even
				{ 0.125, general, 2, "0.12" }, { 0.375, general, 2, "0.38" }, { 2.5, general, 1, "2" },
				// showpoint keeps the trailing zeros and the point, in every field (%#g, %#e, %#f)
				{ 1.0, showpoint, 6, "1.00000" }, { 0.0, showpoint, 6, "0.00000" }, { 1.0, showpoint, 0, "1." },
				{ 1.0e-05, showpoint, 3, "1.00e-05" }, { 99.625, showpoint, 2, "1.0e+02" },
				{ 1.0, showpoint | std::ios_base::scientific, 0, "1.e+00" },
				{ 1.0, showpoint | std::ios_base::fixed, 0, "1." }, { 0.0, showpoint | std::ios_base::fixed, 0, "0." },
				// uppercase and showpos
				{ 1.0e-05, std::ios_base::uppercase, 6, "1E-05" }, { 0.5, std::ios_base::showpos, 6, "+0.5" },
			};
			for (const Case& c : cases) {
				std::ostringstream what;
				what << c.value << " with flags " << c.flags << " at precision " << c.precision;
				expect(print_with(Real(c.value), c.flags, c.precision), c.want, what.str());
			}

			// the digits below a double's: a tie and the sticky bit across limbs, and 40 significant digits
			const Real tiny(std::ldexp(1.0, -200));
			expect(print_with(Real(1.25) + tiny, general, 2), "1.3", "1.25 + 2^-200 defaultfloat 2");
			expect(print_with(Real(1.25) - tiny, general, 2), "1.2", "1.25 - 2^-200 defaultfloat 2");
			expect(print_with(Real(1.0) + Real(std::ldexp(1.0, -100)), general, 40),
			       "1.000000000000000000000000000000788860905", "1 + 2^-100 defaultfloat 40");
			expect(print_with(Real(1.0) - Real(std::ldexp(1.0, -80)), general, 20), "1", "1 - 2^-80 defaultfloat 20 (carries to 1)");

			// to_string() called directly keeps its scientific default
			expect(Real(1.0).to_string(6, 0), "1.000000e+00", "to_string(6, 0) of 1");
		}

		// max_digits10 covers the densest expansions: each lower limb in its top binade, or one binade
		// below it, so N limbs span digits + 2 (N - 1) bits. ceil(digits * log10(2)) + 1 (#2253), 33 for
		// dd and 65 for qd, lost 13 to 1724 dd values in 20000 and up to 17039 qd values (#2259)
		{
			using limits = std::numeric_limits<Real>;
			const int span = limits::digits + 2 * static_cast<int>(N - 1);
			const int want = static_cast<int>(std::ceil(span * 0.30102999566398120)) + 1;
			const int literal = (N == 2) ? 34 : (N == 3) ? 51 : 67;
			check(limits::max_digits10 == want, "max_digits10 " + std::to_string(limits::max_digits10) + " != " + std::to_string(want));
			check(limits::max_digits10 == literal, "max_digits10 " + std::to_string(limits::max_digits10) + " != " + std::to_string(literal));
			check(limits::max_digits10 > limits::digits10, "max_digits10 > digits10");

			std::mt19937_64 rng(2259);
			std::uniform_int_distribution<std::uint64_t> bits(0, (std::uint64_t(1) << 52) - 1);
			std::uniform_int_distribution<int> binade(-300, 300);
			int lost = 0;
			for (int below : { 54, 55 }) {
				for (int k = 0; k < 2000; ++k) {
					// a significand in [1, 2) with 52 random bits, a sign, and an exponent
					auto limb = [&](int e) {
						const double m = 1.0 + static_cast<double>(bits(rng)) * 0x1p-52;
						return std::ldexp((rng() & 1) ? -m : m, e);
					};
					Real a(0.0);
					int e = binade(rng);
					a[0] = std::fabs(limb(e));
					for (unsigned i = 1; i < N; ++i) { e -= below; a[i] = limb(e); }
					const std::string s = print_as(a, std::ios_base::scientific, limits::max_digits10 - 1);
					Real b(0.0);
					bool same = parse(s, b);
					for (unsigned i = 0; same && i < N; ++i) same = (b[i] == a[i]);
					if (!same) ++lost;
				}
			}
			check(lost == 0, "the densest expansions read back at max_digits10: " + std::to_string(lost) + " of 4000 did not");
		}

		// width and fill as for a double: internal padding goes after the sign, the '+' of showpos too,
		// where the multi-doubles padded in front of a '+' (#2259)
		{
			const std::ios_base::fmtflags adjust[] = { std::ios_base::internal, std::ios_base::left, std::ios_base::right };
			const std::ios_base::fmtflags fields[] = { std::ios_base::fmtflags(0), std::ios_base::scientific, std::ios_base::fixed };
			for (double v : { 6e-24, -6e-24, 1.5, -1.5, 0.0, -0.0, 12345.678 }) {
				for (std::ios_base::fmtflags a : adjust) {
					for (std::ios_base::fmtflags f : fields) {
						for (bool plus : { false, true }) {
							const std::ios_base::fmtflags flags = a | f | (plus ? std::ios_base::showpos : std::ios_base::fmtflags(0));
							std::ostringstream od, om;
							od.flags(flags); om.flags(flags);
							od.fill('*'); om.fill('*');
							od << std::setprecision(6) << std::setw(30) << v;
							om << std::setprecision(6) << std::setw(30) << Real(v);
							std::ostringstream what;
							what << v << " in width 30 with flags " << flags;
							expect(om.str(), od.str(), what.str());
						}
					}
				}
			}
		}

		// a precision past int: 2^32 - 1 narrowed to -1 and wrote the terminator into the string
		if constexpr (sizeof(std::streamsize) > sizeof(int)) {
			const std::streamsize huge = static_cast<std::streamsize>(0xFFFFFFFFll);
			std::ostringstream os;
			os << std::scientific;
			os.precision(huge);   // std::setprecision takes an int
			os << Real(1.25);
			const std::string out = os.str();
			// capped at 65536 fraction digits, the exact expansion "1.25" and 65534 zeros. The literal,
			// not binary_to_decimal::max_precision, so a changed cap fails here; a NUL, a stray digit
			// or a wrong length all fail the one comparison
			const std::string want = "1.25" + std::string(65534, '0') + "e+00";
			check(out == want, "scientific at precision 2^32 - 1 prints 1.25 and 65534 zeros: size " + std::to_string(out.size()));
		}

		// a lower limb far below the leading one reads back from the exact expansion, k + 1 digits:
		// the parse kept 53 * N + 20 bits and dropped it
		for (int k : { 120, 200, 400, 700 }) {
			const Real a = Real(1.0) + Real(std::ldexp(1.0, -k));
			readsBack(print_as(a, std::ios_base::scientific, k), a, "1 + 2^-" + std::to_string(k) + " reads back from its " + std::to_string(k + 1) + " digits");
		}

		// the widest span an expansion can take, {2^1023, 2^-1074}, reads back from its exact
		// expansion, and a padded spelling of a value parses as the short one does: the parse
		// capped its width at 1984 bits and counted trailing zeros toward it
		{
			Real a(std::ldexp(1.0, 1023));
			a[1] = std::ldexp(1.0, -1074);
			readsBack(print_as(a, std::ios_base::scientific, 1500), a, "{2^1023, 2^-1074} reads back from its exact expansion");

			const Real c = Real(1.0) + Real(std::ldexp(1.0, -54));
			readsBack(print_as(c, std::ios_base::fixed, 54), c, "1 + 2^-54 at 54 fraction digits");
			readsBack(print_as(c, std::ios_base::fixed, 5600), c, "1 + 2^-54 at 5600 fraction digits");
		}

		// strings the parse accepted before the width followed the string still parse: trailing
		// integer zeros, and long fractions
		{
			Real shortForm(0.0);
			if (parse("12345678901234567891", shortForm)) {
				readsBack("12345678901234567891" + std::string(5500, '0') + "e-5500", shortForm, "an integer padded with 5500 zeros");
			}
			else check(false, "12345678901234567891 parses");
			Real third(0.0);
			if (parse("0." + std::string(1200, '3'), third)) {
				readsBack("0." + std::string(5500, '3'), third, "0.333... at 5500 digits");
			}
			else check(false, "0.333... at 1200 digits parses");
		}

		// a decimal past double's range parses to an infinity of its sign with zero lower limbs:
		// distill went on from the residual and left limbs such as {inf, -inf}, which print nan
		for (const char* text : { "2e308", "5e330", "3e350", "1e400", "1e1000", "-5e330", "-1e400" }) {
			Real a(0.0);
			if (!parse(text, a)) { check(false, std::string(text) + ": parse refused the text"); continue; }
			const bool negative = (text[0] == '-');
			bool ok = std::isinf(a[0]) && (std::signbit(a[0]) == negative);
			for (unsigned i = 1; i < N; ++i) ok = ok && (a[i] == 0.0);
			check(ok, std::string(text) + " parses to " + (negative ? "-inf" : "inf") + " with zero lower limbs");
			expect(print_as(a, std::ios_base::scientific, 5), negative ? "-inf" : "inf", std::string(text) + " prints");
		}

		// the tail below the parse width decides a later limb's tie: 1 + 2^-1075 is a tie between
		// {1, 0} and {1, 2^-1074}, and 10^-1500 more breaks it upward
		{
			const std::string f = five_to_the(1075);                 // 2^-1075 = f * 10^-1075
			const std::string tie = "1." + std::string(1075 - f.size(), '0') + f;
			const std::string above = tie + std::string(1500 - 1075 - 1, '0') + "1";
			Real one(1.0), up(1.0);
			up[1] = std::ldexp(1.0, -1074);
			readsBack(tie, one, "1 + 2^-1075 rounds to even, {1, 0}");
			readsBack(above, up, "1 + 2^-1075 + 10^-1500 rounds up, {1, 2^-1074}");
		}

		// products as #2226 measured them, and the same with a lower limb pushed further down
		{
			Real base(0.0);
			if (!parse("125.125125125125125125125125125125125125125125125125125125125125125", base)) {
				check(false, "the product seed parses");
				return nrOfFailedTests;
			}
			std::mt19937_64 rng(2205);
			std::uniform_real_distribution<double> dist(-1048576.0, 1048576.0);
			std::uniform_int_distribution<int> shift(40, 80);
			for (int k = 0; k < 300; ++k) {
				Real a = base * Real(dist(rng));
				if (k & 1) a += Real(dist(rng)) * Real(std::ldexp(1.0, -shift(rng)));

				// print, parse, print is stable at every precision
				for (int p = 1; p <= static_cast<int>(16 * N) + 2; ++p) {
					const std::string s1 = print_as(a, std::ios_base::scientific, p);
					Real b(0.0);
					if (!parse(s1, b)) { check(false, "parse refused " + s1); continue; }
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
				readsBack(s, a, "round trip at " + std::to_string(digits + 1) + " digits: " + s);
			}
		}
		return nrOfFailedTests;
	}

}}} // namespace sw::universal::multidouble_verification
