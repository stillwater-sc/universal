// showcase.cpp: what a valid can prove about the accuracy of a computation
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A floating-point answer carries no record of how much of it is true. A valid is a set of reals
// that is guaranteed to hold the exact answer, so its width is the uncertainty of the answer, and
// its sign, when it has one, is proven. This program runs classic numerical traps in double and in
// valid and prints, for each, what double says, what the valid encloses, how many digits it
// knows, and what that proves. Then it shows what the projective circle adds (#2001): division by
// a set that holds zero, and the exceptional cases, are sets too.
//
// Every claim the program prints is also checked, so it is a regression test (#2348). The
// write-up of its output is docs/tutorials/what-a-valid-can-prove.md.
#include <universal/utility/directives.hpp>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <universal/number/interval/interval.hpp>
#include <universal/number/valid/valid.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using sw::universal::valid;
using sw::universal::valid_sign;

int failures = 0;
bool narrate = true;

void say(const std::string& line) {
	if (narrate) std::cout << line << '\n';
}

// IEEE double with every operation rounded on its own. A compiler may contract a * b + c into a
// fused multiply-add (GCC does by default, and clang on ARM), which rounds once and changes the
// answers this program compares against; a volatile store after each operation forbids that.
struct ieee {
	double v;
	ieee(double d = 0) : v(d) {}
	static ieee round(double d) {
		volatile double r = d;
		return ieee(r);
	}
	friend ieee operator+(ieee a, ieee b) { return round(a.v + b.v); }
	friend ieee operator-(ieee a, ieee b) { return round(a.v - b.v); }
	friend ieee operator*(ieee a, ieee b) { return round(a.v * b.v); }
	friend ieee operator/(ieee a, ieee b) { return round(a.v / b.v); }
};

// a claim the program prints, checked: a false one counts as a failure
void claim(bool holds, const std::string& what) {
	if (!holds) {
		++failures;
		std::cerr << "FAIL: " << what << '\n';
	}
	else if (narrate)
		std::cout << "     checked: " << what << '\n';
}

std::string num(long double v, int digits = 12) {
	std::ostringstream s;
	s << std::setprecision(digits) << v;
	return s.str();
}

template<typename V>
std::string name() {
	return "valid<" + std::to_string(V::nbits) + "," + std::to_string(V::es) + ">";
}

const char* sign_word(valid_sign s) {
	switch (s) {
	case valid_sign::negative: return "negative";
	case valid_sign::zero: return "zero";
	case valid_sign::positive: return "positive";
	default: return "sign undecided";
	}
}

// the relative width of a box, (hi - lo) / max(|lo|, |hi|), in long double: 0 for a box narrower
// than long double resolves
template<typename V>
long double relative_width(const V& v) {
	const long double lo = v.template lower<long double>(), hi = v.template upper<long double>();
	const long double mag = std::max(std::fabs(lo), std::fabs(hi));
	return (lo == hi || mag == 0) ? 0.0L : (hi - lo) / mag;
}

// a box too narrow for long double to measure: its bounds, rounded outward, are within a few
// units of each other. long double is double on MSVC and macOS ARM64, 64 bits on x86 Linux.
constexpr long double resolution = 8 * std::numeric_limits<long double>::epsilon();

// the digits a box knows: -log10 of its relative width, (hi - lo) / max(|lo|, |hi|). A box
// narrower than long double can measure knows at least long double's digits10.
template<typename V>
std::string digits(const V& v) {
	if (v.isnar() || v.isempty() || v.contains_infinity()) return "0 digits";
	const long double lo = v.template lower<long double>(), hi = v.template upper<long double>();
	if (relative_width(v) <= resolution) return std::to_string(std::numeric_limits<long double>::digits10) + "+ digits";
	const long double mag = std::max(std::fabs(lo), std::fabs(hi));
	if (mag == 0) return "0 digits";
	const long double d = -std::log10((hi - lo) / mag);
	const int n = d < 0 ? 0 : static_cast<int>(std::floor(d));
	return std::to_string(n) + (n == 1 ? " digit" : " digits");
}

// a box in words: its bounds with their open or closed ends, or the set it is
template<typename V>
std::string box(const V& v) {
	if (v.isnar()) return "NaR";
	if (v.isempty()) return "the empty set";
	if (v.isfull()) return "the whole circle: every real and inf";
	if (v.isinf()) return "the point at inf";
	std::ostringstream s;
	if (v.contains_infinity()) {
		s << v << " through inf";
		return s.str();
	}
	s << (v.lower_open() ? '(' : '[') << num(v.template lower<long double>()) << ", " << num(v.template upper<long double>())
	  << (v.upper_open() ? ')' : ']');
	return s.str();
}

template<typename V>
void report(const std::string& label, const V& v) {
	std::ostringstream s;
	using N = typename V::pos_type;
	const N n = v.tiles();
	s << "     " << std::left << std::setw(24) << label << box(v) << "  ";
	if (!v.isnar() && !v.isempty() && !v.contains_infinity())   // a set through inf has no digits or sign
		s << digits(v) << ", " << sign_word(v.sign()) << ", ";
	if (n >= N(~0ull))
		s << "2^64 tiles or more";
	else
		s << static_cast<unsigned long long>(n) << (n == N(1) ? " tile" : " tiles");
	say(s.str());
}

void report_double(const std::string& label, double d) {
	std::ostringstream s;
	s << "     " << std::left << std::setw(24) << label << num(d);
	say(s.str());
}

// the exact rational p / q lies in v: the one tile that holds p / q, formed exactly by the valid's
// division, lies inside v. Two ends p and q exact in V are required.
template<typename V>
bool holds_ratio(const V& v, long long p, long long q) {
	const V t = V(p) / V(q);
	return t.tiles() == typename V::pos_type(1) && hull(v, t) == v;
}

// 1. Rump's polynomial: f(77617, 33096) = -54767 / 66192, about -0.827
template<typename V>
V rump() {
	const V a(77617), b(33096);
	const V b2 = b * b, b4 = b2 * b2, b6 = b4 * b2, b8 = b4 * b4, a2 = a * a;
	return V(333.75) * b6 + a2 * (V(11) * a2 * b2 - b6 - V(121) * b4 - V(2)) + V(5.5) * b8 + a / (V(2) * b);
}

void Rump() {
	using namespace sw::universal;
	say("\n1. Rump's polynomial: 333.75 b^6 + a^2 (11 a^2 b^2 - b^6 - 121 b^4 - 2) + 5.5 b^8 + a / (2b)");
	say("   at a = 77617, b = 33096. The exact value is -54767 / 66192 = -0.827396059946821...");
	const double d = rump<ieee>().v;
	report_double("double", d);
	using V63 = valid<63, 2>;
	using V127 = valid<127, 2>;
	using V159 = valid<159, 2, std::uint32_t>;
	const V63 r63 = rump<V63>();
	const V127 r127 = rump<V127>();
	const V159 r159 = rump<V159>();
	report(name<V63>(), r63);
	report(name<V127>(), r127);
	report(name<V159>(), r159);
	claim(std::fabs(d) > 1.0e20, "double is wrong by more than 20 orders of magnitude, and gives no sign of it");
	claim(holds_ratio(r63, -54767, 66192) && r63.sign() == valid_sign::undecidable,
	      name<V63>() + " holds the exact value and does not decide its sign");
	claim(holds_ratio(r127, -54767, 66192) && r127.sign() == valid_sign::undecidable,
	      name<V127>() + " holds it too and still does not decide the sign");
	claim(holds_ratio(r159, -54767, 66192) && r159.sign() == valid_sign::negative && r159.tiles() <= typename V159::pos_type(3),
	      name<V159>() + " holds it, proves it negative and is 3 tiles wide: the question needs that many bits");
}

// 2. The Muller-Kahan recurrence x(n+1) = 111 - (1130 - 3000 / x(n-1)) / x(n): exactly, it tends
// to 6; in any finite precision, rounding excites the solution that tends to 100
template<typename T>
T muller(int n) {
	T x0 = T(11) / T(2), x1 = T(61) / T(11);   // x(0), x(1)
	for (int k = 0; k < n; ++k) {                // after k steps, x0 is x(k)
		const T next = T(111) - (T(1130) - T(3000) / x0) / x1;
		x0 = x1;
		x1 = next;
	}
	return x0;
}

long double muller_exact(int n) {   // (6^(n+1) + 5^(n+1)) / (6^n + 5^n)
	return (std::pow(6.0L, n + 1) + std::pow(5.0L, n + 1)) / (std::pow(6.0L, n) + std::pow(5.0L, n));
}

void MullerKahan() {
	using V = valid<63, 2>;
	say("\n2. The Muller-Kahan recurrence x(n+1) = 111 - (1130 - 3000 / x(n-1)) / x(n), x(0) = 11/2, x(1) = 61/11.");
	say("   Exactly, x(n) = (6^(n+1) + 5^(n+1)) / (6^n + 5^n), which tends to 6. Rounding excites the");
	say("   other solution, which tends to 100.");
	for (int n : { 5, 10, 15, 20 }) {
		report_double("double x(" + std::to_string(n) + ")", muller<ieee>(n).v);
		report(name<V>() + " x(" + std::to_string(n) + ")", muller<V>(n));
	}
	claim(std::fabs(muller<ieee>(30).v - 100.0) < 1.0e-6, "double converges, confidently, to 100");
	bool held = true;
	for (int n : { 5, 10, 15 }) held = held && muller<V>(n).contains(muller_exact(n));
	claim(held && !muller<V>(15).contains(static_cast<long double>(muller<ieee>(15).v)),
	      name<V>() + " holds the exact iterate at every step, and at n = 15 it excludes double's answer");
	claim(muller<V>(20).isfull(), "by n = 20 it has lost everything, and says so: the whole circle");
}

// 3. The quadratic formula: the smaller root of 3x^2 + 100x + 2 = 0, as written and rearranged
template<typename V>
V QuadraticAt(bool& stableWins, bool& held) {
	const V a(3), b(100), c(2);
	const V root = sqrt(b * b - V(4) * a * c);
	const V direct = (-b + root) / (V(2) * a);
	const V stable = (V(2) * c) / (-b - root);
	report(name<V>() + " as written", direct);
	report(name<V>() + " rearranged", stable);
	// the root in long double: checked where long double can resolve the box, which it cannot for
	// the 64-bit boxes where long double is double
	const long double exact = -0.0200120144216363534L;
	auto holds = [&](const V& v) { return relative_width(v) <= resolution || v.contains(exact); };
	held = held && holds(direct) && holds(stable);
	stableWins = stableWins && stable.tiles() < direct.tiles() && stable.sign() == valid_sign::negative;
	return direct;
}

void Quadratic() {
	say("\n3. The smaller root of 3x^2 + 100x + 2 = 0, exactly -0.0200120144216...");
	say("   As written, r = (-b + sqrt(b^2 - 4ac)) / (2a) subtracts two numbers near 100.");
	say("   Rearranged, r = 2c / (-b - sqrt(b^2 - 4ac)) adds them instead.");
	const float af = 3, bf = 100, cf = 2, rf = std::sqrt(bf * bf - 4 * af * cf);
	report_double("float as written", (-bf + rf) / (2 * af));
	report_double("float rearranged", (2 * cf) / (-bf - rf));
	bool stableWins = true, held = true;
	const auto r15 = QuadraticAt<valid<15, 2>>(stableWins, held);
	QuadraticAt<valid<31, 2>>(stableWins, held);
	QuadraticAt<valid<63, 2>>(stableWins, held);
	claim(held, "every box that long double can resolve holds the exact root");
	claim(r15.sign() == valid_sign::undecidable, "at 16 bits the formula as written does not even decide the root's sign");
	claim(stableWins, "at every width the rearranged form is negative and fewer tiles wide: the enclosure shows which algorithm to use");
}

// 4. A sum that loses its small term
void Absorption() {
	using V = valid<63, 2>;
	say("\n4. (1e16 + 1) - 1e16, exactly 1.");
	const double sum = ((ieee(1.0e16) + ieee(1.0)) - ieee(1.0e16)).v;
	report_double("double", sum);
	const V s = (V(1.0e16) + V(1)) - V(1.0e16);
	report(name<V>(), s);
	claim(sum == 0.0, "double absorbs the 1 and answers 0");
	claim(s.contains(1) && !s.contains(0) && s.sign() == valid_sign::positive,
	      name<V>() + " holds 1 and excludes 0: the answer is proven positive, though the box runs all the way to 256");
}

// 5. A near-singular determinant: phi * (phi - 1) - 1 with 12-digit approximations of the golden ratio
void Determinant() {
	using V63 = valid<63, 2>;
	using V31 = valid<31, 2>;
	say("\n5. det [[1.61803398875, 1], [1, 0.61803398875]] = 1.61803398875 * 0.61803398875 - 1,");
	say("   exactly 2.351265625e-13: the matrix is nearly singular.");
	const double d = ((ieee(161803398875.0) / ieee(1.0e11)) * (ieee(61803398875.0) / ieee(1.0e11)) - ieee(1.0)).v;
	report_double("double", d);
	const V63 v63 = (V63(161803398875.0) / V63(1.0e11)) * (V63(61803398875.0) / V63(1.0e11)) - V63(1);
	const V31 v31 = (V31(161803398875.0) / V31(1.0e11)) * (V31(61803398875.0) / V31(1.0e11)) - V31(1);
	report(name<V31>(), v31);
	report(name<V63>(), v63);
	claim(v63.contains(2.351265625e-13L) && !v63.contains(static_cast<long double>(d)),
	      name<V63>() + " holds the exact value and excludes double's: double is wrong in its 5th digit");
	claim(v63.sign() == valid_sign::positive && v31.sign() == valid_sign::undecidable,
	      "the determinant is proven positive at 64 bits; 32 bits cannot tell whether the matrix is singular");
}

// 6. Griewank's function near its minimum: 1 - cos(x)^2 - 2 x^2 / 4000 at x = 1e-8, about 1e-16
void Griewank() {
	using V = valid<63, 2>;
	say("\n6. 1 - cos(x)^2 - 2x^2 / 4000 at x = 1e-8, exactly 9.995e-17 (sin(x)^2 less a small term).");
	const ieee x(1.0e-8), c(std::cos(1.0e-8));
	const double d = (ieee(1.0) - c * c - (x * x + x * x) / ieee(4000.0)).v;
	report_double("double", d);
	const V vx(1.0e-8);
	const V g = V(1) - cos(vx) * cos(vx) - (vx * vx + vx * vx) / V(4000);
	report(name<V>(), g);
	claim(d < 0, "double gets the sign wrong: it answers " + num(d, 3));
	claim(g.sign() == valid_sign::positive && g.contains(9.995e-17L), name<V>() + " proves it positive and holds the exact value");
}

// 7. The projective circle: division by a set that holds zero, and the exceptional cases
void Projective() {
	using namespace sw::universal;
	using V = valid<31, 2>;
	using P = V::posit_type;
	say("\n7. Division through zero. Ordinary interval arithmetic has two infinities; the projective circle");
	say("   has one, so 1 / [-1, 1] is one set: |y| >= 1 and inf.");
	const interval<double> ix(-1.0, 1.0);
	const interval<double> iy = interval<double>(1.0) / ix;
	const interval<double> iz = interval<double>(1.0) / iy;
	std::ostringstream s;
	s << "     " << std::left << std::setw(24) << "interval<double>" << "1 / [-1, 1] = " << iy << ", and 1 / that = " << iz;
	say(s.str());
	const V x(P(-1), P(1));
	const V y = V(1) / x;
	const V z = V(1) / y;
	report(name<V>() + " 1/x", y);
	report(name<V>() + " 1/(1/x)", z);
	claim(y == V(P(1), P(-1)) && y.contains(1.0e6) && !y.contains(0.5), "1 / [-1, 1] is [1, -1] through inf, and excludes (-1, 1)");
	claim(z == x && iz.lo() == -std::numeric_limits<double>::infinity(), "1 / (1 / x) gives back x; ordinary intervals lose it to the whole line");
	const interval<double> back = to_interval<double>(y);
	claim(back.lo() == -std::numeric_limits<double>::infinity() && back.hi() == std::numeric_limits<double>::infinity(),
	      "converted to interval<double>, the wrapped set becomes the whole line, which still encloses it");

	say("\n   Exceptional cases are sets, not errors:");
	report("1 / 0", V(1) / V(0));
	report("0 / 0", V(0) / V(0));
	report("inf - inf", V::infinity() - V::infinity());
	report("sqrt(-1)", sqrt(V(-1)));
	report("sqrt(-1) + 1", sqrt(V(-1)) + V(1));
	claim((V(1) / V(0)).isinf() && (V(0) / V(0)).isfull() && (V::infinity() - V::infinity()).isfull(),
	      "1/0 is the point at inf; 0/0 and inf - inf can be anything: the whole circle");
	claim(sqrt(V(-1)).isempty() && (sqrt(V(-1)) + V(1)).isempty(), "sqrt(-1) has no real value: the empty set, which propagates");
}

// 8. The dependency problem: x * x treats the two x as independent
void Dependency() {
	using V = valid<31, 2>;
	using P = V::posit_type;
	say("\n8. The dependency problem, x in [-1, 2]: x * x treats its two operands as independent.");
	const V x(P(-1), P(2));
	report("x * x", x * x);
	report("square(x)", square(x));
	claim(x * x == V(P(-2), P(4)) && square(x) == V(P(0), P(4)),
	      "x * x is [-2, 4], square(x) the true range [0, 4]: how a formula is written changes the enclosure");
}

// 9. The BBP series for pi, sum over k of 16^-k (4/(8k+1) - 2/(8k+4) - 1/(8k+5) - 1/(8k+6)): the
// remainder after 15 terms. The valid sums terms 15 to 40 and adds [0, bound] for every term after
// them, so its box holds the whole infinite tail.
template<typename V>
V bbp_tail() {
	V sum(0), factor(1);
	for (int k = 15; k <= 40; ++k) {
		sum += factor * (V(4) / V(8 * k + 1) - V(2) / V(8 * k + 4) - V(1) / V(8 * k + 5) - V(1) / V(8 * k + 6));
		factor /= V(16);
	}
	V scale(1);
	for (int k = 0; k < 15; ++k) scale /= V(16);
	const V bound = factor * V(4) / V(8 * 41 + 1) * V(16) / V(15);   // the terms past k = 40 sum to less
	const V rest(typename V::poxel_type(0), bound.ub());
	return scale * (sum + rest);
}

void BBP() {
	using V16 = valid<15, 3>;
	using V32 = valid<31, 2>;
	say("\n9. The remainder of the BBP series for pi after 15 terms, exactly 9.109012415e-22.");
	ieee partial(0), factor(1);
	for (int k = 0; k < 15; ++k) {
		partial = partial + factor * (ieee(4) / ieee(8 * k + 1) - ieee(2) / ieee(8 * k + 4) - ieee(1) / ieee(8 * k + 5) - ieee(1) / ieee(8 * k + 6));
		factor = factor / ieee(16);
	}
	const double cancelled = (ieee(3.141592653589793) - partial).v;
	ieee tail(0), f(factor);
	for (int k = 15; k <= 40; ++k) {
		tail = tail + f * (ieee(4) / ieee(8 * k + 1) - ieee(2) / ieee(8 * k + 4) - ieee(1) / ieee(8 * k + 5) - ieee(1) / ieee(8 * k + 6));
		f = f / ieee(16);
	}
	report_double("double pi - sum", cancelled);
	report_double("double, summed", tail.v);
	const V16 t16 = bbp_tail<V16>();
	const V32 t32 = bbp_tail<V32>();
	report(name<V16>(), t16);
	report(name<V32>(), t32);
	const long double exact = 9.109012415203973971e-22L;
	claim(cancelled == 0.0, "double computing pi - partial sum cancels the remainder to 0");
	claim(t16.sign() == valid_sign::positive && t16.contains(exact) && t16.upper<long double>() < 2.0e-21L,
	      "a 16-bit " + name<V16>() + " bounds the infinite remainder, near 1e-21, and proves it positive");
	claim(t32.contains(exact) && relative_width(t32) < 0.01L, name<V32>() + " pins it to within 1%");
}

}  // anonymous namespace

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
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

	std::string test_suite  = "valid showcase: what a valid can prove";
	std::string test_tag    = "valid";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	Rump();
	ReportTestSuiteResults(test_suite, failures);
	return EXIT_SUCCESS;  // ignore failures
#else

#if REGRESSION_LEVEL_1
	say("Each box is guaranteed to hold the exact answer. Its width is the answer's uncertainty, and a sign");
	say("is reported only when the whole box proves it.");
	Rump();
	MullerKahan();
	Quadratic();
	Absorption();
	Determinant();
	Griewank();
	Projective();
	Dependency();
	BBP();
	say("");
	nrOfFailedTestCases += ReportTestResult(failures, test_tag, "showcase claims");
#endif

#if REGRESSION_LEVEL_2
#endif

#if REGRESSION_LEVEL_3
#endif

#if REGRESSION_LEVEL_4
#endif

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#endif  // MANUAL_TESTING
}
catch (char const* msg) {
	std::cerr << "Caught ad-hoc exception: " << msg << std::endl;
	return EXIT_FAILURE;
}
catch (const std::runtime_error& err) {
	std::cerr << "Caught runtime exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
