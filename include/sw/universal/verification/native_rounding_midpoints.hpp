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
// follow from the construction, not from any conversion. Each value is built in X from doubles,
// with X's own arithmetic, and is used only when X holds each double exactly and
// (x - r) - h/2 == +/-delta in X: a value X cannot hold says nothing about the conversion. A test needs every value it means to cover to be
// representable, so it reports how many cases it checked.
//
// An anchor at the target's max has infinity above it: r + h/2 is the overflow threshold, and
// it and everything past it round to infinity.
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
}

// anchors: non-negative values of Real; ks: the delta exponents k (delta = h/2 * 2^-k, k >= 1).
// checked counts the cases built and compared.
template<typename X, typename Real>
int VerifyNativeRoundingMidpoints(const std::vector<Real>& anchors, const std::vector<int>& ks,
                                  const std::string& name, bool reportTestCases, unsigned& checked) {
	using namespace native_rounding_detail;
	static_assert(std::numeric_limits<double>::digits >= std::numeric_limits<Real>::digits,
		"VerifyNativeRoundingMidpoints: the values are built from doubles, which must hold every value of Real");
	int nrOfFailedTestCases = 0;
	checked = 0;
	const Real inf = std::numeric_limits<Real>::infinity();

	auto check = [&](const X& x, Real expected, const char* what, Real r, int k) {
		const Real actual = static_cast<Real>(x);
		++checked;
		if (!same_bits(actual, expected)) {
			++nrOfFailedTestCases;
			if (reportTestCases && nrOfFailedTestCases <= 12) {
				std::cout << "FAIL: " << name << ' ' << what << " r = " << std::hexfloat << static_cast<double>(r)
				          << " k = " << std::dec << k << " : got " << std::hexfloat << static_cast<double>(actual)
				          << " expected " << static_cast<double>(expected) << std::defaultfloat << '\n';
			}
		}
	};
	// x = a + b + c, in X, used only when X holds the pieces and the sum exactly. A piece out of
	// X's range saturates, and the sum check alone would then pass on the saturated value.
	auto build = [](double a, double b, double c, X& x) {
		for (double piece : { a, b, c }) if (static_cast<double>(X(piece)) != piece) return false;
		x = X(a) + X(b);
		if (c != 0.0) x += X(c);
		X rest = x - X(a);
		rest -= X(b);
		return rest == X(c);
	};

	for (Real r : anchors) {
		const Real n = std::nextafter(r, inf);
		// h: the spacing above r; at max, the spacing below it
		const double h = std::isinf(n) ? static_cast<double>(r) - static_cast<double>(std::nextafter(r, Real(0)))
		                               : static_cast<double>(n) - static_cast<double>(r);
		const double half = h / 2.0;                                   // r + half is built in X, from two doubles
		if (half * 2.0 != h) continue;                                 // h is the smallest double: no half of it
		const Real tieWinner = std::isinf(n) ? n : (is_even(r, static_cast<Real>(h)) ? r : n);
		for (double sign : { 1.0, -1.0 }) {
			const double rs = sign * static_cast<double>(r);
			const Real s = static_cast<Real>(sign);
			X x;
			// the sign of an exact zero is the type's own business: not every type has -0
			if (r != Real(0) && build(rs, 0.0, 0.0, x)) check(x, s * r, "exact", r, 0);
			if (build(rs, sign * half, 0.0, x)) check(x, s * tieWinner, "tie", r, 0);
			for (int k : ks) {
				const double delta = std::ldexp(half, -k);
				if (delta == 0.0 || std::ldexp(delta, k) != half) continue;   // delta itself is not a double
				if (build(rs, sign * half,  sign * delta, x)) check(x, s * n, "above", r, k);
				if (build(rs, sign * half, -sign * delta, x)) check(x, s * r, "below", r, k);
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

}} // namespace sw::universal
