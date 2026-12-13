#pragma once
// sorn_test_suite.hpp: tightness of SORN arithmetic against the exact result set
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// static/range/sorn/arithmetic/enclosure.cpp checks that a SORN result contains every x op y.
// VerifyTightness checks the other side: the result is no wider than the lattice intervals the
// exact set {x op y} meets.
#include <algorithm>
#include <bitset>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>
#include <universal/number/sorn/sorn.hpp>

namespace sw { namespace universal {

	// an interval of reals with open or closed ends; the bounds may be infinite
	struct exact_interval {
		double lo, hi;
		bool loOpen, hiOpen;
	};

	// is a lattice interval's intersection with e non-empty
	template<typename Interval>
	bool intersects(const Interval& i, const exact_interval& e) {
		const double lo = std::max<double>(i.lowerBound, e.lo), hi = std::min<double>(i.upperBound, e.hi);
		if (lo < hi) return true;
		if (lo > hi) return false;
		// a single point: it must be attained on both sides
		const bool inI = (lo > i.lowerBound || !i.lowerIsOpen) && (lo < i.upperBound || !i.upperIsOpen);
		const bool inE = (lo > e.lo || !e.loOpen) && (lo < e.hi || !e.hiOpen);
		return inI && inE;
	}

	// the exact set {x op y} of two finite intervals. For + and - the bounds come from the bounds; for
	// * the extremes of the bilinear x * y sit at the corners, attained when both corner coordinates
	// are attained, and a zero product is also attained whenever either operand contains 0
	template<typename Interval>
	exact_interval exact_op(const Interval& a, const Interval& b, char op) {
		exact_interval e{};
		if (op == '+') {
			e = { double(a.lowerBound) + b.lowerBound, double(a.upperBound) + b.upperBound, a.lowerIsOpen || b.lowerIsOpen, a.upperIsOpen || b.upperIsOpen };
		}
		else if (op == '-') {
			e = { double(a.lowerBound) - b.upperBound, double(a.upperBound) - b.lowerBound, a.lowerIsOpen || b.upperIsOpen, a.upperIsOpen || b.lowerIsOpen };
		}
		else {
			auto has0 = [](const Interval& i) { return (0.0 > i.lowerBound || (i.lowerBound == 0 && !i.lowerIsOpen)) && (0.0 < i.upperBound || (i.upperBound == 0 && !i.upperIsOpen)); };
			const bool zeroAttained = has0(a) || has0(b);
			struct corner { double v; bool attained; };
			const corner c[4] = {
				{ double(a.lowerBound) * b.lowerBound, !a.lowerIsOpen && !b.lowerIsOpen },
				{ double(a.lowerBound) * b.upperBound, !a.lowerIsOpen && !b.upperIsOpen },
				{ double(a.upperBound) * b.lowerBound, !a.upperIsOpen && !b.lowerIsOpen },
				{ double(a.upperBound) * b.upperBound, !a.upperIsOpen && !b.upperIsOpen },
			};
			e.lo = c[0].v; e.hi = c[0].v;
			for (const corner& k : c) { e.lo = std::min(e.lo, k.v); e.hi = std::max(e.hi, k.v); }
			bool loAtt = false, hiAtt = false;
			for (const corner& k : c) {
				if (k.v == e.lo && k.attained) loAtt = true;
				if (k.v == e.hi && k.attained) hiAtt = true;
			}
			if (e.lo == 0.0 && zeroAttained) loAtt = true;
			if (e.hi == 0.0 && zeroAttained) hiAtt = true;
			e.loOpen = !loAtt; e.hiOpen = !hiAtt;
		}
		return e;
	}

	// a op b is the tightest span of the lattice: exactly the lattice intervals the exact set meets,
	// for every pair of contiguous finite spans (#2207)
	template<typename SornType>
	int VerifyTightness(char op, bool reportTestCases) {
		int nrOfFailedTestCases = 0;
		const auto& dt = SornType::datatype();
		constexpr size_t N = SornType::sornBits;
		std::vector<SornType> ops;
		for (size_t i = 0; i < N; ++i) {
			for (size_t j = i; j < N; ++j) {
				if (std::isinf(dt[i].lowerBound) || std::isinf(dt[j].upperBound)) continue;
				std::bitset<N> bits;
				for (size_t k = i; k <= j; ++k) bits[k] = true;
				SornType s;
				s.setBits(bits);
				ops.push_back(s);
			}
		}
		for (const SornType& a : ops) {
			for (const SornType& b : ops) {
				SornType c;
				switch (op) {
				case '+': c = a + b; break;
				case '-': c = a - b; break;
				case '*': c = a * b; break;
				}
				const exact_interval e = exact_op(a.sornIntVal, b.sornIntVal, op);
				std::bitset<N> expected;
				for (size_t k = 0; k < N; ++k) expected[k] = intersects(dt[k], e);
				if (c.getBits() != expected) {
					++nrOfFailedTestCases;
					if (reportTestCases && nrOfFailedTestCases < 10) {
						SornType ref;
						ref.setBits(expected);
						std::cerr << "FAIL: " << a << ' ' << op << ' ' << b << " = " << c << " expected " << ref << '\n';
					}
				}
			}
		}
		return nrOfFailedTestCases;
	}

}}
