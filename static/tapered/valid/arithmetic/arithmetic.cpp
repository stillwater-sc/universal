// arithmetic.cpp: valid interval arithmetic encloses the exact results
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Every operation must return an interval that holds the exact result for every pair of members.
// The reference is long double arithmetic on members chosen inside the operands: each lattice
// point an operand reaches and a value strictly inside each open tile it reaches. The membership
// test is valid::contains, which is exact since #2336.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>
#include <universal/number/valid/valid.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

int expect(bool ok, const std::string& what, bool report) {
	if (ok) return 0;
	if (report) std::cerr << "FAIL: " << what << '\n';
	return 1;
}

template<typename Valid>
Valid from_keys(std::int64_t lo, std::int64_t hi) {
	typename Valid::poxel_type l, h;
	l.setkey(lo);
	h.setkey(hi);
	return Valid(l, h);
}

// a member of tile k: the lattice value of an even key, the midpoint of an open tile's ends, or
// twice the finite end of an end tile
template<typename Valid>
long double member(std::int64_t k) {
	const Valid t = from_keys<Valid>(k, k);
	const long double lo = t.template lower<long double>(), hi = t.template upper<long double>();
	if ((k & 1) == 0) return lo;
	if (std::isinf(hi)) return 2.0L * lo;
	if (std::isinf(lo)) return 2.0L * hi;
	return (lo + hi) / 2.0L;
}

// members of the interval [lo, hi]: both end tiles and up to three tiles between
template<typename Valid>
std::vector<long double> members(std::int64_t lo, std::int64_t hi) {
	std::vector<long double> m{ member<Valid>(lo), member<Valid>(hi) };
	for (std::int64_t k : { lo + 1, (lo + hi) / 2, hi - 1 })
		if (k > lo && k < hi) m.push_back(member<Valid>(k));
	return m;
}

enum class Op { add, sub, mul, div };

template<typename Valid>
Valid apply(Op op, const Valid& a, const Valid& b) {
	switch (op) {
	case Op::add: return a + b;
	case Op::sub: return a - b;
	case Op::mul: return a * b;
	default:      return a / b;
	}
}

long double apply(Op op, long double a, long double b) {
	switch (op) {
	case Op::add: return a + b;
	case Op::sub: return a - b;
	case Op::mul: return a * b;
	default:      return a / b;
	}
}

// the sign of the rounding error of apply(op, x, y) = z in long double, so that the exact result
// lies in (z, next(z)) in that direction: TwoSum for + and -, fma for * and /
int error_sign(Op op, long double x, long double y, long double z) {
	long double e;
	switch (op) {
	case Op::add: case Op::sub: {
		const long double w = (op == Op::sub) ? -y : y, b = z - x;
		e = (x - (z - b)) + (w - b);
		break;
	}
	case Op::mul: e = std::fma(x, y, -z); break;
	default:      e = std::fma(-z, y, x) * (y < 0.0L ? -1.0L : 1.0L); break;   // (x - z y) / y
	}
	return (e > 0.0L) - (e < 0.0L);
}

const char* name(Op op) { return op == Op::add ? "+" : op == Op::sub ? "-" : op == Op::mul ? "*" : "/"; }

// one pair of operands, given by their keys: a division by exact zero gives +-inf or the whole
// circle, the result encloses every member's result, and two points give one tile
template<typename Valid>
int CheckPair(std::int64_t alo, std::int64_t ahi, std::int64_t blo, std::int64_t bhi, bool report, int& shown) {
	int f = 0;
	const Valid a = from_keys<Valid>(alo, ahi), b = from_keys<Valid>(blo, bhi);
	const auto ma = members<Valid>(alo, ahi), mb = members<Valid>(blo, bhi);
	const bool points = alo == ahi && (alo & 1) == 0 && blo == bhi && (blo & 1) == 0;
	for (Op op : { Op::add, Op::sub, Op::mul, Op::div }) {
		const Valid r = apply(op, a, b);
		auto fail = [&](const char* why) {
			++f;
			if (report && ++shown <= 12) std::cerr << "FAIL " << sw::universal::type_tag(a) << ' ' << a << ' ' << name(op) << ' ' << b << " = " << r << ": " << why << '\n';
		};
		if (r.isnar()) { fail("unexpected NaR"); continue; }
		// x / 0 is the point at +-inf, and 0 / 0 the whole circle: every exceptional case is a set (#2001)
		if (op == Op::div && blo == 0 && bhi == 0) {
			if (alo <= 0 && 0 <= ahi ? !r.isfull() : !r.isinf()) fail("division by exact zero");
			continue;
		}
		if (points && r.lb() != r.ub()) fail("two points give more than one tile");
		for (long double x : ma)
			for (long double y : mb) {
				if (op == Op::div && y == 0.0L) continue;
				const long double z = apply(op, x, y);
				if (std::isinf(z) || z != z) continue;   // past long double: the end tiles are checked as points
				// an inexact z stands for the exact result only where z and its neighbor toward that
				// result lie in one tile; at a tile's boundary the result is checked by the others
				if (const int dir = error_sign(op, x, y, z); dir != 0) {
					const long double z2 = std::nextafter(z, dir > 0 ? HUGE_VALL : -HUGE_VALL);
					if (typename Valid::poxel_type(z).key() != typename Valid::poxel_type(z2).key()) continue;
				}
				if (!r.contains(z)) { fail("misses a member's result"); goto next; }
			}
	next:;
	}
	return f;
}

// every pair of points, then every pair of single tiles (open ones included)
template<typename Valid>
int VerifyAllTiles(bool report) {
	int f = 0, shown = 0;
	const std::int64_t k = static_cast<std::int64_t>(Valid::kmax);
	for (std::int64_t a = -k; a <= k; ++a)
		for (std::int64_t b = -k; b <= k; ++b) f += CheckPair<Valid>(a, a, b, b, report, shown);
	return f;
}

// random intervals of every width, ends open or closed
template<typename Valid>
int VerifyRandomIntervals(unsigned count, bool report) {
	int f = 0, shown = 0;
	const std::int64_t k = static_cast<std::int64_t>(Valid::kmax), span = 2 * k + 1;
	std::uint64_t state = 0xA0761D6478BD642Full;
	auto next = [&]() { state = state * 6364136223846793005ull + 1442695040888963407ull; return static_cast<std::int64_t>((state >> 33) % static_cast<std::uint64_t>(span)) - k; };
	for (unsigned n = 0; n < count; ++n) {
		std::int64_t alo = next(), ahi = next(), blo = next(), bhi = next();
		if (alo > ahi) std::swap(alo, ahi);
		if (blo > bhi) std::swap(blo, bhi);
		if (n % 3 == 0) { ahi = std::min(alo + 4, k); bhi = std::min(blo + 4, k); }   // narrow ones too
		f += CheckPair<Valid>(alo, ahi, blo, bhi, report, shown);
	}
	return f;
}

// cos(v) must enclose cos(t) for every t in v (#2080). cos is a truncated alternating series with
// interval coefficients, whose remainder bound is not guaranteed past |x| ~ 28, so the sweep runs to
// 60, on exact points, on the tiles between them, and on wider intervals; the reference is std::cos
// of points sampled inside the input, which shares nothing with the series.
template<typename Valid>
int VerifyCosEnclosure(bool report) {
	int f = 0;
	auto enclose = [&](const Valid& v) {
		if (v.isnar()) return;
		const Valid c = cos(v);
		const double lo = v.template lower<double>(), hi = v.template upper<double>();
		if (!std::isfinite(lo) || !std::isfinite(hi)) return;
		for (int k = 0; k <= 8; ++k) {
			double t = lo + (hi - lo) * (static_cast<double>(k) / 8.0);
			if (k == 0 && v.lower_open()) t = std::nextafter(lo, hi);
			if (k == 8 && v.upper_open()) t = std::nextafter(hi, lo);
			if (!c.contains(std::cos(static_cast<long double>(t)))) {
				if (report && ++f <= 3) std::cerr << "FAIL: " << sw::universal::type_tag(v) << " cos([" << lo << ", " << hi << "]) misses cos(" << t << ")\n";
				else if (!report) ++f;
			}
		}
	};
	for (double x = -60.0; x < 60.0; x += 0.37) {
		enclose(Valid(x));               // a point, or the open tile around it
		enclose(Valid(x, x + 0.75));     // an interval
	}
	return f;
}

int VerifySpecialCases(bool report) {
	using sw::universal::SpecificValue;
	using WidePosit = sw::universal::posit<7, 1>;
	using WidePoxel = sw::universal::poxel<8, 1>;
	using WideValid = sw::universal::valid<7, 1>;
	int f = 0;
	const WideValid left(WidePosit(-2), WidePosit(3)), right(WidePosit(4), WidePosit(5));
	const WideValid product = left * right;
	f += expect(product.contains(-10) && product.contains(15), "interval multiplication", report);
	f += expect(product.lower_closed() && product.upper_open(), "endpoint poxel openness", report);

	const WideValid third = WideValid(1) / WideValid(3);
	f += expect(third.contains(1.0L / 3.0L), "inexact division containment", report);
	f += expect(third.lower_open() && third.upper_open(), "inexact quotient endpoints are open", report);

	const WideValid open(WidePosit(1), WidePosit(2), true, false);
	const WideValid translated = open + WideValid(3);
	f += expect(translated.lower<double>() == 4.0 && translated.upper<double>() == 5.0, "interval addition bounds", report);
	f += expect(translated.lower_open() && translated.upper_closed(), "input openness propagation", report);

	// division by a set that holds zero passes through +-inf: 1/0 is the point at +-inf, and 0/0 the
	// whole circle (#2001: 1/[-1,1] was the whole real line, 1/0 NaR, and 1/[0,1] [1, inf))
	const WideValid crossingZero(WidePosit(-1), WidePosit(1));
	f += expect((WideValid(1) / crossingZero) == WideValid(WidePosit(1), WidePosit(-1)), "1 / [-1, 1] is [1, -1] through inf", report);
	f += expect((WideValid(1) / WideValid(0)).isinf(), "1 / 0 is the point at inf", report);
	f += expect((WideValid(0) / WideValid(0)).isfull() && (WideValid(0) / crossingZero).isfull(), "0 / 0 is the whole circle", report);
	const WideValid zeroToOne(WidePosit(0), WidePosit(1)), minusOneToZero(WidePosit(-1), WidePosit(0));
	const WideValid fromOne = WideValid(1) / zeroToOne;
	f += expect(fromOne.lower<double>() == 1.0 && fromOne.lower_closed() && fromOne.hi_key() == WideValid::kinf && std::isinf(fromOne.upper<double>()), "1 / [0, 1] is [1, inf]", report);
	const WideValid toMinusOne = WideValid(1) / minusOneToZero;
	f += expect(toMinusOne.upper<double>() == -1.0 && toMinusOne.upper_closed() && toMinusOne.lo_key() == WideValid::kinf && std::isinf(toMinusOne.lower<double>()), "1 / [-1, 0] is [inf, -1]", report);
	f += expect((WideValid(WidePosit(2), WidePosit(3)) / zeroToOne).lower<double>() == 2.0, "[2, 3] / [0, 1] is [2, inf]", report);
	f += expect((WideValid(0) / zeroToOne).isfull(), "0 / [0, 1] is the whole circle: it holds 0 / 0", report);

	const WideValid validNar = WideValid::nar();
	f += expect((WideValid(1) + validNar).isnar() && (WideValid(1) * validNar).isnar() && (WideValid(1) / validNar).isnar(), "operations propagate NaR", report);

	const WideValid squared = square(WideValid(WidePosit(-2), WidePosit(3)));
	f += expect(squared.lower<double>() == 0.0 && squared.contains(9), "square clamps a cross-zero lower bound", report);
	f += expect(square(validNar).isnar(), "square propagates NaR", report);
	{
		const WideValid sq = square(WideValid(WidePosit(-3), WidePosit(2)));
		// 9 is not on valid<7,1>'s lattice: the upper end is the tile that holds it, not beyond
		f += expect(sq.lower<double>() == 0.0 && sq.lower_closed() && sq.contains(9) && sq.upper<double>() <= 10.0, "square of [-3, 2] is [0, 9]", report);
		const WideValid sqOpen = square(WideValid(WidePosit(-1), WidePosit(1), true, true));
		f += expect(sqOpen.lower<double>() == 0.0 && sqOpen.lower_closed() && sqOpen.upper_open() && !sqOpen.contains(1), "square of (-1, 1) is [0, 1)", report);
	}

	f += expect(intersect(validNar, WideValid(1)).isnar(), "intersection with NaR left operand", report);
	f += expect(intersect(WideValid(1), validNar).isnar(), "intersection with NaR right operand is NaR (#2360)", report);
	f += expect(intersect(WideValid::empty(), validNar).isnar() && intersect(validNar, WideValid::empty()).isnar(), "intersection of NaR and the empty set is NaR", report);
	f += expect(intersect(WideValid(WidePosit(1), WidePosit(3)), WideValid(WidePosit(2), WidePosit(4))) == WideValid(WidePosit(2), WidePosit(3)), "intersection retains overlap", report);
	f += expect(intersect(WideValid(1), WideValid(3)).isempty(), "disjoint intersection is the empty set", report);

	f += expect(sqrt(validNar).isnar(), "sqrt propagates NaR", report);
	f += expect(sqrt(WideValid(WidePosit(-3), WidePosit(-1))).isempty(), "sqrt of a negative interval is the empty set", report);
	f += expect(sqrt(WideValid(0)).iszero(), "sqrt exact zero", report);
	f += expect(sqrt(WideValid(WidePosit(1), WidePosit(4))).contains(2.0), "sqrt positive interval", report);
	f += expect(sqrt(WideValid(WidePosit(1), WidePosit(4), true, false)).lower_open(), "sqrt open lower bound", report);
	f += expect(sqrt(WideValid(2)).isinterval(), "sqrt inexact lattice point", report);
	f += expect(sqrt(WideValid(WidePosit(-1), WidePosit(4))).lower<double>() == 0.0 && sqrt(WideValid(WidePosit(-1), WidePosit(4))).contains(2.0), "sqrt of [-1, 4] is [0, 2]", report);
	f += expect(sqrt(WideValid(WidePosit(-1), WidePosit(0))).iszero(), "sqrt of [-1, 0] is 0", report);
	f += expect(cos(validNar).isnar(), "cos propagates NaR", report);
	f += expect(cos(WideValid(0)).contains(1.0), "cos exact zero", report);

	const WideValid approachingZero(WidePosit(0), WidePosit(1), true, false);
	const WideValid positiveUnbounded = WideValid(1) / approachingZero;
	f += expect(positiveUnbounded.lower<double>() == 1.0, "positive zero limit lower bound", report);
	f += expect(positiveUnbounded.upper_open() && std::isinf(positiveUnbounded.upper<double>()) && positiveUnbounded.upper<double>() > 0.0, "positive zero limit upper bound", report);
	const WideValid approachingNegativeZero(WidePosit(-1), WidePosit(0), false, true);
	const WideValid negativeUnbounded = WideValid(1) / approachingNegativeZero;
	f += expect(negativeUnbounded.upper<double>() == -1.0, "negative zero limit upper bound", report);
	f += expect(negativeUnbounded.lower_open() && std::isinf(negativeUnbounded.lower<double>()) && negativeUnbounded.lower<double>() < 0.0, "negative zero limit lower bound", report);

	const WideValid unboundedPositive(WidePoxel(WidePosit(1)), WidePoxel(SpecificValue::infpos));
	const WideValid unboundedNegative(WidePoxel(SpecificValue::infneg), WidePoxel(WidePosit(-1)));
	f += expect((unboundedPositive + unboundedNegative) == WideValid::entire(), "opposite infinities widen addition", report);
	f += expect((unboundedPositive * WideValid(0)).iszero(), "zero times infinity is zero", report);
	f += expect((unboundedPositive * WideValid(2)).upper_open(), "nonzero times infinity is unbounded", report);
	// (maxpos, inf) is a tile of finite values: 1 / [1, (maxpos, inf)) is (0, 1], and the
	// quotient of two such runs (0, inf), as tight as the tiles allow
	const WideValid finiteOverInfinity = WideValid(1) / unboundedPositive;
	f += expect(finiteOverInfinity.lo_key() == 1 && !finiteOverInfinity.contains(0.0) && finiteOverInfinity.contains(1.0), "1 / [1, unbounded) is (0, 1]", report);
	f += expect((unboundedPositive / unboundedPositive) == WideValid::from_keys(1, WideValid::kmax), "unbounded over unbounded is (0, inf)", report);
	f += expect((unboundedPositive / approachingZero).upper_open(), "infinity divided by open zero remains unbounded", report);
	f += expect((unboundedNegative / approachingZero).lower_open(), "negative infinity divided by open zero remains unbounded", report);

	const WideValid openZeroQuotient = WideValid(WidePosit(0), WidePosit(1), true, false) / approachingZero;
	f += expect(openZeroQuotient.lower_open() && openZeroQuotient.lower<double>() == 0.0, "open zero over open zero has open zero lower bound", report);
	f += expect(openZeroQuotient.upper_open() && std::isinf(openZeroQuotient.upper<double>()) && openZeroQuotient.upper<double>() > 0.0, "open zero over open zero has positive unbounded upper bound", report);
	f += expect((WideValid(0) / approachingZero).iszero(), "exact zero over open zero is zero", report);

	const WidePosit maxpos(SpecificValue::maxpos), maxneg(SpecificValue::maxneg), minpos(SpecificValue::minpos);
	const WideValid reachesMax(WidePosit(1), maxpos), reachesMin(maxneg, WidePosit(-1));
	f += expect((reachesMax + WideValid(1)).upper_open(), "addition past maxpos", report);
	f += expect((reachesMin - WideValid(1)).lower_open(), "subtraction past maxneg", report);
	f += expect((reachesMax * WideValid(2)).upper_open(), "multiplication past maxpos", report);
	f += expect((reachesMax / WideValid(minpos)).upper_open(), "division past maxpos", report);

	using MultiLimbValid = sw::universal::valid<79, 2, std::uint32_t>;
	const MultiLimbValid multiLimbSum = MultiLimbValid(2) + MultiLimbValid(3);
	f += expect(multiLimbSum.isexact() && multiLimbSum.lower<double>() == 5.0, "multi-limb exact addition", report);
	const MultiLimbValid multiLimbThird = MultiLimbValid(1) / MultiLimbValid(3);
	f += expect(!multiLimbThird.isnar() && multiLimbThird.isinterval() && multiLimbThird.lower_open() && multiLimbThird.upper_open(), "multi-limb inexact division", report);
	f += expect((MultiLimbValid(1) / MultiLimbValid(0.0, 1.0)).lower<double>() == 1.0 && (MultiLimbValid(1) / MultiLimbValid(0.0, 1.0)).hi_key() == MultiLimbValid::kinf, "multi-limb 1 / [0, 1] is [1, inf]", report);

	// valid(Lower, Upper) with bool and character arguments compiles and orders them (#2080)
	using V = sw::universal::valid<7, 0>;
	f += expect(!V(false, true).isnar() && V(false, true).contains(0.0) && V(false, true).contains(1.0), "valid(bool, bool)", report);
	f += expect(V(true, false).contains_infinity() && !V(true, false).contains(0.5), "valid(true, false) wraps through inf", report);
	f += expect(!V('\x01', '\x03').isnar() && V('\x01', '\x03').contains(2.0), "valid(char, char)", report);
	f += expect(V('\x03', 1u).contains_infinity() && !V('\x03', 1u).contains(2.0), "valid(char, unsigned) reversed wraps", report);
	f += expect(!V(u'\x02', 3LL).isnar(), "valid(char16_t, long long)", report);
	return f;
}

}  // anonymous namespace

#define MANUAL_TESTING 0
#ifndef REGRESSION_LEVEL_OVERRIDE
#undef REGRESSION_LEVEL_1
#undef REGRESSION_LEVEL_2
#undef REGRESSION_LEVEL_3
#undef REGRESSION_LEVEL_4
#define REGRESSION_LEVEL_1 1
#define REGRESSION_LEVEL_2 1
#define REGRESSION_LEVEL_3 1
#define REGRESSION_LEVEL_4 1
#endif

int main()
try {
	using namespace sw::universal;
	std::string test_suite  = "valid arithmetic";
	std::string test_tag    = "arithmetic";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyAllTiles<valid<5, 0>>(true), "valid<5,0>", "every pair of tiles");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyAllTiles<valid<5, 0>>(reportTestCases), "valid<5,0>", "every pair of tiles");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomIntervals<valid<5, 0>>(20000, reportTestCases), "valid<5,0>", "random intervals");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomIntervals<valid<9, 1>>(20000, reportTestCases), "valid<9,1>", "random intervals");
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases(reportTestCases), "valid", "special cases");
	nrOfFailedTestCases += ReportTestResult(VerifyCosEnclosure<valid<31, 2>>(reportTestCases), "valid<31,2>", "cos encloses");
	nrOfFailedTestCases += ReportTestResult(VerifyCosEnclosure<valid<15, 1>>(reportTestCases), "valid<15,1>", "cos encloses");
	nrOfFailedTestCases += ReportTestResult(VerifyCosEnclosure<valid<7, 0>>(reportTestCases), "valid<7,0>", "cos encloses");
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyAllTiles<valid<7, 1>>(reportTestCases), "valid<7,1>", "every pair of tiles");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomIntervals<valid<11, 2>>(100000, reportTestCases), "valid<11,2>", "random intervals");
#endif
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught unexpected runtime error: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
