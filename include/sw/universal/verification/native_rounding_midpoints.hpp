#pragma once
// native_rounding_midpoints.hpp: does a number system's conversion to float or double round once? (#2273)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A conversion that rounds twice gets the values just beside a midpoint of the target wrong:
// x = r + h/2 + delta, with h the spacing above r and delta far below h, first rounds onto the
// midpoint r + h/2, and the tie then goes to even. VerifyNativeRoundingMidpoints builds, for
// each anchor r of the target type,
//
//   r                      -> r
//   r + h/2 + delta        -> the neighbour above r
//   r + h/2 - delta        -> r
//   r + h/2                -> the even one of the two
//
// and the mirror images of all four, for a range of delta = h/2 * 2^-k. The expected results
// follow from the construction, not from any conversion. Each value is built in X, with X's own
// arithmetic, from r and h (values of the target) and powers of two (doubles):
//
//   H = X(h) * 1/2,  D = H * 2^-k,  x = X(r) + H +/- D
//
// and is used only when X holds r and h exactly and the arithmetic was exact: H + H == X(h),
// D * 2^k == H and (x - X(r)) - H == +/-D. A value X cannot hold says nothing about the
// conversion. A test needs every value it means to cover to be representable, so it reports how
// many cases it checked. Building in X, not in a native type, reaches the midpoints of a target
// as wide as the widest native type, long double, whose half spacing at the smallest
// subnormal is no native value at all (#2276).
//
// An anchor at the target's max has infinity above it: r + h/2 is the overflow threshold, and
// it and everything past it round to infinity.
//
// The target must be a binary IEEE-754 format. IBM extended double-double, the default long
// double on ppc64le, is a pair of doubles with no fixed precision: its spacing depends on the
// value of the low double, so "the midpoint between two neighbours" does not describe how it
// rounds. Tests skip their long double sections there (long_double_midpoints_supported), with
// the reason printed by long_double_midpoints_skip_reason.
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

namespace sw { namespace universal {

namespace native_rounding_detail {
	template<typename Real>
	bool same_bits(Real a, Real b) {
		if (std::isnan(a) || std::isnan(b)) return std::isnan(a) && std::isnan(b);
		return a == b && std::signbit(a) == std::signbit(b);
	}
	// the last significand bit of r, on the grid of spacing h
	template<typename Real>
	bool is_even(Real r, Real h) { return std::fmod(std::fabs(r / h), Real(2)) == Real(0); }
	// IBM extended double-double: 106 digits, two doubles
	template<typename Real>
	constexpr bool is_double_double() {
		return std::numeric_limits<Real>::radix == 2 && std::numeric_limits<Real>::digits == 2 * std::numeric_limits<double>::digits;
	}
}

// long double is a binary IEEE-754 format wider than double: x87 extended (64 digits) or
// binary128 (113 digits). Where it is double (MSVC, macOS arm64) a long double section
// repeats the double one, and where it is IBM double-double it has no midpoints to test.
constexpr bool long_double_midpoints_supported() {
	return std::numeric_limits<long double>::is_iec559 && std::numeric_limits<long double>::radix == 2
	    && std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits
	    && !native_rounding_detail::is_double_double<long double>();
}

inline std::string long_double_midpoints_skip_reason() {
	if (native_rounding_detail::is_double_double<long double>())
		return "long double is IBM extended double-double (the ppc64le default ABI): a pair of doubles with no "
		       "fixed precision has no single midpoint between neighbours to test; build with "
		       "-mabi=ieeelongdouble for a binary128 long double";
	if (std::numeric_limits<long double>::digits <= std::numeric_limits<double>::digits)
		return "long double is double on this platform: the double sections cover it";
	return "long double is not a binary IEEE-754 format";
}

// prints why a long double section was left out; returns 0, the number of failures it adds
inline int ReportLongDoubleMidpointsSkipped(const std::string& name, bool reportTestCases) {
	if (reportTestCases) std::cout << "SKIP: " << name << " -> long double: " << long_double_midpoints_skip_reason() << '\n';
	return 0;
}

// anchors: non-negative values of Real; ks: the delta exponents k (delta = h/2 * 2^-k, k >= 1).
// checked counts the cases built and compared.
template<typename X, typename Real>
int VerifyNativeRoundingMidpoints(const std::vector<Real>& anchors, const std::vector<int>& ks,
                                  const std::string& name, bool reportTestCases, unsigned& checked) {
	using namespace native_rounding_detail;
	static_assert(std::numeric_limits<Real>::is_iec559 && std::numeric_limits<Real>::radix == 2 && !is_double_double<Real>(),
		"VerifyNativeRoundingMidpoints: the target must be a binary IEEE-754 type; IBM double-double long double "
		"has no fixed precision (guard the call with long_double_midpoints_supported())");
	int nrOfFailedTestCases = 0;
	checked = 0;
	const Real inf = std::numeric_limits<Real>::infinity();

	auto check = [&](const X& x, Real expected, const char* what, Real r, int k) {
		const Real actual = static_cast<Real>(x);
		++checked;
		if (!same_bits(actual, expected)) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases <= 12) {
				std::cout << "FAIL: " << name << ' ' << what << " r = " << std::hexfloat << static_cast<long double>(r)
				          << " k = " << std::dec << k << " : got " << std::hexfloat << static_cast<long double>(actual)
				          << " expected " << static_cast<long double>(expected) << std::defaultfloat << '\n';
			}
		}
	};
	// X holds v exactly. A value out of X's range saturates or overflows, and would then pass the
	// arithmetic checks below as some other value.
	auto holds = [](Real v, X& x) {
		x = X(v);
		return same_bits(static_cast<Real>(x), v);
	};

	for (Real r : anchors) {
		const Real n = std::nextafter(r, inf);
		// h: the spacing above r; at max, the spacing below it
		const Real h = std::isinf(n) ? r - std::nextafter(r, Real(0)) : n - r;
		const Real tieWinner = std::isinf(n) ? n : (is_even(r, h) ? r : n);
		X xr, xh;
		if (!holds(r, xr) || !holds(h, xh)) continue;
		const X H = xh * X(0.5);
		if (H + H != xh || H == X(0)) continue;                         // X cannot halve h exactly
		for (bool negative : { false, true }) {
			const Real s = negative ? Real(-1) : Real(1);
			auto signed_x = [&](const X& v) { return negative ? X(-v) : v; };
			// the sign of an exact zero is the type's own business: not every type has -0
			if (r != Real(0)) check(signed_x(xr), s * r, "exact", r, 0);
			{
				const X x = xr + H;
				if (x - xr == H) check(signed_x(x), s * tieWinner, "tie", r, 0);
			}
			for (int k : ks) {
				const double down = std::ldexp(1.0, -k), up = std::ldexp(1.0, k);
				if (down == 0.0 || std::isinf(up)) continue;                // 2^-k or 2^k is no double
				const X D = H * X(down);
				if (D == X(0) || D * X(up) != H) continue;                  // X cannot hold delta
				const X above = xr + H + D, below = xr + H - D;
				X rest = above - xr;
				rest -= H;
				if (rest == D) check(signed_x(above), s * n, "above", r, k);
				rest = below - xr;
				rest -= H;
				if (rest == X(-D)) check(signed_x(below), s * r, "below", r, k);
			}
		}
	}
	return nrOfFailedTestCases;
}

// the anchors every float test uses: ties to even and to odd, a carry into the next binade,
// wide exponents, the subnormals (including the carry into the smallest normal), and max
inline std::vector<float> float_midpoint_anchors(bool subnormals, bool overflow, int maxScale = 120) {
	std::vector<float> a = { 1.0f, std::nextafter(1.0f, 2.0f), 1.5f, 0x1.fffffep0f, 0x1.abcdeep0f };
	if (maxScale >= 100) { a.push_back(0x1.abcdeep+100f); a.push_back(0x1.234566p-100f); }
	if (subnormals) {
		a.push_back(0.0f);                                             // rounds to 0 or the smallest subnormal
		a.push_back(std::numeric_limits<float>::denorm_min());
		a.push_back(3.0f * std::numeric_limits<float>::denorm_min());
		a.push_back(std::nextafter(std::numeric_limits<float>::min(), 0.0f));   // largest subnormal
		a.push_back(std::numeric_limits<float>::min());
	}
	if (overflow) a.push_back(std::numeric_limits<float>::max());
	return a;
}

inline std::vector<double> double_midpoint_anchors() {
	return { 1.0, std::nextafter(1.0, 2.0), 1.5, 0x1.fffffffffffffp0, 0x1.23456789abcdep0 };
}

// the long double anchors, for an x87 extended or binary128 long double: ties to even and to
// odd, a carry into the next binade, an irregular pattern that ends in a one, and optionally
// scales to 2^+/-maxScale, the subnormals and max. A test whose type cannot hold an anchor loses
// its cases, so a narrow type asks only for what it holds.
inline std::vector<long double> long_double_midpoint_anchors(bool subnormals, bool overflow, int maxScale = 0) {
	using L = long double;
	constexpr int P = std::numeric_limits<L>::digits;
	L pattern = L(1);                                                  // 1.001001...1, every bit to the last
	for (int i = 3; i < P - 1; i += 3) pattern += std::ldexp(L(1), -i);
	pattern += std::ldexp(L(1), -(P - 1));
	std::vector<L> a = { L(1), std::nextafter(L(1), L(2)), L(1.5), std::nextafter(L(2), L(1)), pattern };
	for (int scale : { 500, 1000, 16000 }) {
		if (scale > maxScale) break;
		a.push_back(std::ldexp(pattern, scale));
		a.push_back(std::ldexp(pattern, -scale));
	}
	if (subnormals) {
		a.push_back(L(0));                                             // rounds to 0 or the smallest subnormal
		a.push_back(std::numeric_limits<L>::denorm_min());
		a.push_back(L(3) * std::numeric_limits<L>::denorm_min());
		a.push_back(std::nextafter(std::numeric_limits<L>::min(), L(0)));   // largest subnormal
		a.push_back(std::numeric_limits<L>::min());
	}
	if (overflow) a.push_back(std::numeric_limits<L>::max());
	return a;
}

}} // namespace sw::universal
