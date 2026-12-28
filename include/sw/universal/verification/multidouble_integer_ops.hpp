#pragma once
// multidouble_integer_ops.hpp: mixed operations between a multi-double (dd, qd, dd_cascade,
// td_cascade, qd_cascade) and an integer operand
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// An integer operand went through the double overloads, so an integer past 2^53 lost its low bits
// before the operation: dd(2^53 + 1) == 2^53 + 1 was false and dd(2^53 + 1) - (2^53 + 1) was 1
// (#2227). The integer constructors are exact since #2205, so each mixed result must equal the
// same operation on the multi-double built from the integer.
#include <cmath>
#include <concepts>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

namespace sw { namespace universal { namespace multidouble_verification {

	// An integer of more significant bits than the multi-double holds: dd and dd_cascade rounded it
	// to 106 bits before the comparison or subtraction, so x = dd(0) + w compared equal to a 127-bit
	// w and x - w was 0 (#2325). The exact residual w - x is small, so it is computed in integer
	// arithmetic from the limbs of x, and both differences must equal it exactly.
	template<typename Real, typename Wide>
	int VerifyWideIntegerResiduals(const std::string& tag, bool reportTestCases) {
		using U = std::make_unsigned_t<Wide>;
		int nrOfFailedTests = 0;
		auto check = [&](bool ok, const std::string& what) {
			if (!ok) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << ' ' << what << '\n';
			}
		};
		// alternating bits from bit n-1 down: n significant bits, too dense for two doubles past 107
		auto alternating = [](int n) { U v = 0; for (int b = n - 1; b >= 0; b -= 2) v |= U(1) << b; return v; };
		constexpr int topBits = std::is_signed_v<Wide> ? 127 : 128;
		struct Case { Wide v; int bits; std::string name; };   // bits: the dense span, 0 for a sparse value
		std::vector<Case> cases;
		for (int n : { 107, 113, 120, topBits }) {
			cases.push_back({ static_cast<Wide>(alternating(n)), n, std::to_string(n) + " alternating bits" });
			if constexpr (std::is_signed_v<Wide>) cases.push_back({ static_cast<Wide>(-static_cast<Wide>(alternating(n))), n, "-(" + std::to_string(n) + " alternating bits)" });
		}
		if constexpr (std::is_signed_v<Wide>) cases.push_back({ static_cast<Wide>(U(1) << 127), 0, "INT128_MIN" });
		else cases.push_back({ static_cast<Wide>(~U(0)), 0, "UINT128_MAX" });   // 2^128 - 1: two limbs hold it

		for (const Case& c : cases) {
			const std::string at = " at " + c.name;
			const Wide w = c.v;
			const Real x = Real(0.0) + w;
			const Real d = x - w, nd = w - x;
			check((x == w) == (d == Real(0.0)) && (x != w) == !(x == w), "x == w agrees with x - w == 0" + at);
			check((x < w) == (d < Real(0.0)) && (x > w) == (d > Real(0.0)), "x < w and x > w agree with the sign of x - w" + at);
			check((w > x) == (x < w) && (w < x) == (x > w) && (w <= x) == (x >= w) && (w >= x) == (x <= w), "w against x mirrors x against w" + at);
			check(nd == -d, "w - x == -(x - w)" + at);
			Real y = x; y -= w; check(y == d, "x -= w" + at);
			// the integer value of x from its limbs; the residual w - x fits a double
			U back = 0;
			bool representable = true;
			Real rem = x;
			for (int k = 0; k < 4; ++k) {
				const double limb = double(rem);
				if (limb == 0.0) break;
				if (std::fabs(limb) >= std::ldexp(1.0, 128) || limb != std::trunc(limb)) { representable = false; break; }
				if (limb < 0.0) back -= static_cast<U>(-limb); else back += static_cast<U>(limb);
				rem = rem - Real(limb);
			}
			if (representable) {
				const U r = static_cast<U>(static_cast<U>(w) - back);   // modular: the true residual is small
				const bool rneg = (r >> 127) != 0;
				const double residual = rneg ? -static_cast<double>(static_cast<U>(U(0) - r)) : static_cast<double>(r);
				check(nd == Real(residual) && d == Real(-residual), "x - w is the exact residual" + at);
			}
			if (c.bits >= 127 && std::numeric_limits<Real>::digits < c.bits) check(d != Real(0.0), "a 127-bit w is not exact in x" + at);
		}
		return nrOfFailedTests;
	}

	// An integer wider than 64 bits, where the compiler counts it as std::integral (__int128 under
	// gnu++20): the operand converted through long long and lost its high bits, so dd(1) + 2^100
	// was 1 (#2259). Each value has at most 101 significant bits, which every multi-double holds.
	template<typename Real, typename Wide>
	int VerifyWideIntegerOperands(const std::string& tag, bool reportTestCases) {
		int nrOfFailedTests = 0;
		auto check = [&](bool ok, const std::string& what) {
			if (!ok) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << ' ' << what << '\n';
			}
		};
		const Wide p100 = static_cast<Wide>(1) << 100;
		struct Case { Wide v; Real want; const char* name; };
		const Real two100(std::ldexp(1.0, 100)), two64(std::ldexp(1.0, 64));
		std::vector<Case> cases = {
			{ p100, two100, "2^100" },
			{ p100 + 1, two100 + Real(1.0), "2^100 + 1" },
			{ (static_cast<Wide>(12345) << 64) + 678, Real(12345.0) * two64 + Real(678.0), "12345 * 2^64 + 678" },
		};
		if constexpr (std::is_signed_v<Wide>) cases.push_back({ -(p100 + 1), -(two100 + Real(1.0)), "-(2^100 + 1)" });
		for (const Case& c : cases) {
			const std::string at = std::string(" at ") + c.name;
			const Wide v = c.v;
			check(Real(0.0) + v == c.want && v + Real(0.0) == c.want, "0 + v" + at);
			check(c.want == v && v == c.want && !(c.want != v), "x == v" + at);
			check(c.want - Real(1.0) < v && v < c.want + Real(1.0), "x - 1 < v < x + 1" + at);
			check((Real(1.0) + v) - c.want == Real(1.0), "(1 + v) - x == 1" + at);
			check(Real(2.0) * v == Real(2.0) * c.want, "2 * v" + at);
			check(c.want / v == Real(1.0), "x / v == 1" + at);
			Real y(0.0);
			y += v;  check(y == c.want, "y += v" + at);
		}
		if constexpr (std::is_signed_v<Wide>) {
			check(Real(0.0) + static_cast<Wide>(-1) == Real(-1.0), "a small negative wide integer");
		}
		// signed zeros: -0 - 0 keeps the sign the type's own -0 - 0 gives (-0 in IEEE 754), and w - x
		// for an exact zero is +0
		{
			const Wide z = 0, w = static_cast<Wide>(12345);
			const Real nz(-0.0), x(12345.0);
			const bool own = std::signbit(double(nz - Real(0.0)));
			check(std::signbit(double(nz - z)) == own && !std::signbit(double(nz + z)), "-0 - 0 and -0 + 0 as the type gives them");
			Real y = nz; y -= z; check(std::signbit(double(y)) == own, "y = -0; y -= 0 as the type gives it");
			check(!std::signbit(double(z - nz)) && !std::signbit(double(z - Real(0.0))), "0 - (-0) and 0 - 0 are +0");
			check(!std::signbit(double(w - x)) && !std::signbit(double(x - w)), "an exact cancellation is +0");
		}
		// NaN and the infinities against a wide integer with more bits than the type holds (#2329, from
		// QA sweep #2334): NaN is unordered and propagates, inf - w = inf and w - inf = -inf. The order
		// helper reports NaN apart from every sign, and a non-finite x skips the exact expansion
		{
			const Wide w = (static_cast<Wide>(1) << 120) + 12345;
			const Real nan(std::numeric_limits<double>::quiet_NaN()), inf(std::numeric_limits<double>::infinity());
			auto isnan_ = [](const Real& v) { return std::isnan(double(v)); };
			auto isinf_ = [](const Real& v, bool negative) { const double d = double(v); return std::isinf(d) && std::signbit(d) == negative; };
			check(!(nan == w) && nan != w && !(w == nan) && w != nan, "NaN == w is false, NaN != w is true");
			check(!(nan < w) && !(nan > w) && !(nan <= w) && !(nan >= w), "NaN is unordered against w");
			check(!(w < nan) && !(w > nan) && !(w <= nan) && !(w >= nan), "w is unordered against NaN");
			check(isnan_(nan + w) && isnan_(nan - w) && isnan_(w + nan) && isnan_(w - nan), "NaN + w, NaN - w, w + NaN, w - NaN are NaN");
			check(inf > w && w < inf && inf != w && !(inf == w) && inf >= w && !(inf <= w), "inf is above w");
			check(-inf < w && w > -inf && -inf != w && !(-inf == w) && -inf <= w && !(-inf >= w), "-inf is below w");
			check(isinf_(inf - w, false) && isinf_(inf + w, false) && isinf_(-inf + w, true) && isinf_(-inf - w, true), "inf +- w keeps the infinity");
			check(isinf_(w - inf, true) && isinf_(w + inf, false) && isinf_(w - (-inf), false), "w - inf is -inf, w + inf is inf");
			Real y = inf; y -= w; check(isinf_(y, false), "y = inf; y -= w is inf");
			y = nan; y += w; check(isnan_(y), "y = NaN; y += w is NaN");
		}
		nrOfFailedTests += VerifyWideIntegerResiduals<Real, Wide>(tag, reportTestCases);
		return nrOfFailedTests;
	}

	template<typename Real>
	int VerifyIntegerOperators(const std::string& tag, bool reportTestCases) {
		int nrOfFailedTests = 0;
		auto check = [&](bool ok, const std::string& what) {
			if (!ok) {
				++nrOfFailedTests;
				if (reportTestCases) std::cerr << "FAIL: " << tag << ' ' << what << '\n';
			}
		};

		// signed values past 2^53, where a double drops the low bits, and the 64-bit extremes
		const long long p53 = 9007199254740993LL;   // 2^53 + 1
		const long long signedValues[] = { p53, -p53, 4611686018427387905LL /* 2^62 + 1 */,
		                                   (std::numeric_limits<long long>::max)(), (std::numeric_limits<long long>::min)(), 7, -7, 0 };
		for (long long v : signedValues) {
			const Real x(v);   // exact since #2205
			const std::string at = " at " + std::to_string(v);
			check(x == v && v == x && !(x != v) && !(v != x), "x == v" + at);
			check(x <= v && x >= v && !(x < v) && !(x > v), "x <= v, x >= v" + at);
			check(v <= x && v >= x && !(v < x) && !(v > x), "v <= x, v >= x" + at);
			check((x - v) == Real(0.0) && (v - x) == Real(0.0), "x - v == 0" + at);
			check((Real(0.0) + v) == x && (v + Real(0.0)) == x, "0 + v == x" + at);
			check((Real(3.0) * v) == Real(3.0) * x && (v * Real(3.0)) == x * Real(3.0), "3 * v" + at);
			check(v == 0 || (Real(1.0) / v) == Real(1.0) / x, "1 / v" + at);   // v == 0 first: no division by zero
			check(v == 0 || (x / v) == Real(1.0), "x / v == 1" + at);
			check((v / Real(3.0)) == x / Real(3.0), "v / 3" + at);   // the integer on the left of /
			check((Real(0.5) + v) == Real(0.5) + x, "0.5 + v" + at);
			Real y(0.0);
			y += v;  check(y == x, "y += v" + at);
			y -= v;  check(y == Real(0.0), "y -= v" + at);
			y = Real(2.0);
			y *= v;  check(y == Real(2.0) * x, "y *= v" + at);
			if (v != 0) { y /= v; check(y == Real(2.0), "y /= v" + at); }
		}
		// a value one above or below: the double overloads rounded both to the same double
		{
			const Real x(p53);
			check(x > p53 - 1 && x < p53 + 1 && !(x == p53 - 1), "x against v - 1 and v + 1 at 2^53 + 1");
			check(p53 - 1 < x && p53 + 1 > x, "v - 1 < x and v + 1 > x at 2^53 + 1");
		}
		// NaN is unordered against an integer whose conversion has a nonzero lower limb: the multi-limb
		// operator< compared the lower limbs after the unordered leading ones, so NaN < 2^53 + 1 was true
		{
			const Real nan(std::numeric_limits<double>::quiet_NaN());
			const Real w(p53), nw(-p53);
			check(!(nan < p53) && !(nan > p53) && !(nan <= p53) && !(nan >= p53) && !(nan == p53) && (nan != p53), "NaN against 2^53 + 1");
			check(!(p53 < nan) && !(p53 > nan) && !(p53 <= nan) && !(p53 >= nan), "2^53 + 1 against NaN");
			check(!(nan < w) && !(nan > w) && !(w < nan) && !(w > nan) && !(nan < nw) && !(nan > nw), "NaN against multi-limb values");
		}
		// unsigned values past INT64_MAX
		const unsigned long long unsignedValues[] = { (std::numeric_limits<unsigned long long>::max)(), 9223372036854775809ULL /* 2^63 + 1 */ };
		for (unsigned long long v : unsignedValues) {
			const Real x(v);
			const std::string at = " at " + std::to_string(v);
			check(x == v && v == x, "x == v" + at);
			check((x - v) == Real(0.0) && (v - x) == Real(0.0), "x - v == 0" + at);
			check((Real(0.0) + v) == x, "0 + v == x" + at);
			check((v / Real(3.0)) == x / Real(3.0), "v / 3" + at);
			check(x > v - 1 && x - 1 < v, "x against v - 1" + at);
		}
		// the narrow integer types and literals keep choosing the integer path without ambiguity
		check(Real(0.0) == 0 && Real(2.5) > 2 && 2 < Real(2.5) && Real(-1.0) == short(-1) && Real(200.0) == static_cast<unsigned char>(200),
		      "narrow integer operands");
		check((Real(1.5) + 1) == Real(2.5) && (1 - Real(1.5)) == Real(-0.5) && (Real(3.0) / 2) == Real(1.5), "int literal arithmetic");
		check(Real(2.5) == 2.5 && (Real(1.5) + 1.0) == Real(2.5), "double operands still take the double path");
#if defined(__SIZEOF_INT128__)
		__extension__ typedef __int128 int128;             // __extension__: no -Wpedantic warning
		__extension__ typedef unsigned __int128 uint128;
		if constexpr (std::integral<int128>) {
			nrOfFailedTests += VerifyWideIntegerOperands<Real, int128>(tag, reportTestCases);
			nrOfFailedTests += VerifyWideIntegerOperands<Real, uint128>(tag, reportTestCases);
		}
#endif
		return nrOfFailedTests;
	}

}}} // namespace sw::universal::multidouble_verification
