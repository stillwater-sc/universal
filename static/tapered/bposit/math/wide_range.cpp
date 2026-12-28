// wide_range.cpp: the b-posit math library past the quad-double engine's range (#2336)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The quad-double engine needs |scale| <= 600. bposit<32,6,8> reaches 2^-1536 .. 2^1535, so its
// functions are evaluated in efloat (bposit/math/efloat_engine.hpp). Until #2336 they were
// evaluated in double, whose range ends near 2^1024: sqrt(2^1400) was NaR, sin(2^-1400) was 0,
// hypot(2^1400, 0) and pow(2^1400, 0.5) saturated at maxpos, and remainder compared through qd.
//
// The references are independent of efloat:
// - inside qd's range, the qd kernels of the library's own engine, rounded by from_qd;
// - past it, exact values: powers of two, exact roots, and the identities f(x) = x or f(x) = 1
//   that hold for a tiny x at this precision;
// - fmod and remainder against a long division in 64-bit chunks, the algorithm the library used
//   before #2336, which is linear in the exponent gap and shares nothing with the new one.
#include <universal/utility/directives.hpp>
#include <cmath>
#include <cstdint>
#include <bit>
#include <iostream>
#include <string>
#include <universal/number/bposit/bposit.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using B = sw::universal::bposit<32, 6, 8, std::uint32_t>;
static_assert(!sw::universal::bposit_math::qd_engine<B>, "bposit<32,6,8> lies past the qd engine");
static_assert(B::maxscale == 1535 && B::minscale == -1536, "bposit<32,6,8>: 2^-1536 .. 2^1535");

int expect(bool ok, const std::string& what, bool report) {
	if (ok) return 0;
	if (report) std::cerr << "FAIL: " << what << '\n';
	return 1;
}

std::string hex(const B& v) {
	char buf[24];
	std::snprintf(buf, sizeof(buf), "0x%08llx", static_cast<unsigned long long>(v.raw()));
	return buf;
}

// the sweep's cases, and exact values past double's range
int VerifyPastDouble(bool report) {
	using sw::universal::SpecificValue;
	int f = 0;
	const B big = B::pow2(1400), tiny = B::pow2(-1400), maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
	f += expect(sqrt(big) == B::pow2(700), "sqrt(2^1400) = 2^700", report);
	f += expect(sqrt(tiny) == B::pow2(-700), "sqrt(2^-1400) = 2^-700", report);
	f += expect(cbrt(B::pow2(1500)) == B::pow2(500) && cbrt(-B::pow2(-1500)) == -B::pow2(-500), "cbrt(+-2^+-1500) = +-2^+-500", report);
	f += expect(log2(big) == B(1400) && log2(tiny) == B(-1400), "log2(2^+-1400) = +-1400", report);
	f += expect(log(tiny) == B(-1400.0 * 0.69314718055994530942), "log(2^-1400) = -970.406", report);
	f += expect(log10(B::pow2(1000)) == B(1000.0 * 0.30102999566398119521), "log10(2^1000) = 301.03", report);
	f += expect(exp2(B(1400)) == big && exp2(B(-1400)) == tiny, "exp2(+-1400) = 2^+-1400", report);
	f += expect(!exp(B(1000)).isnar() && exp(B(1000)) < maxpos && exp(B(1000)) > B::pow2(1442) && exp(B(1000)) < B::pow2(1443), "exp(1000) in (2^1442, 2^1443)", report);
	f += expect(exp(B(2000)) == maxpos && exp(B(-2000)) == minpos, "exp(+-2000) saturates", report);
	f += expect(expm1(B(2000)) == maxpos && expm1(B(-2000)) == B(-1), "expm1(+-2000)", report);
	f += expect(hypot(big, B(0)) == big && hypot(B(3) * big, B(4) * big) == B(5) * big, "hypot past double", report);
	f += expect(hypot(big, B(0), B(0)) == big && hypot(B(2) * big, B(3) * big, B(6) * big) == B(7) * big, "3-argument hypot past double", report);
	f += expect(pow(big, 0.5) == B::pow2(700) && pow(big, B(0.5)) == B::pow2(700), "pow(2^1400, 0.5) = 2^700", report);
	f += expect(pow(B(2), B(1400)) == big && pow(B(2), 1400) == big && pow(B(-2), 1401) == -B::pow2(1401), "pow(+-2, 1400) = 2^1400", report);
	f += expect(pow(tiny, B(-1)) == B::pow2(1400) && pow(big, B(2)) == maxpos, "pow past the range saturates", report);
	// a tiny x: these are x, or 1, at 22 bits of significand
	for (const B& t : { tiny, -tiny, B::pow2(-1000), minpos }) {
		f += expect(sin(t) == t && tan(t) == t && asin(t) == t && atan(t) == t, "sin, tan, asin, atan of " + hex(t) + " are x", report);
		f += expect(sinh(t) == t && tanh(t) == t && asinh(t) == t && atanh(t) == t, "sinh, tanh, asinh, atanh of " + hex(t) + " are x", report);
		f += expect(log1p(t) == t && expm1(t) == t, "log1p, expm1 of " + hex(t) + " are x", report);
		f += expect(cos(t) == B(1) && cosh(t) == B(1) && exp(t) == B(1) && erfc(t) == B(1), "cos, cosh, exp, erfc of " + hex(t) + " are 1", report);
		f += expect(atan2(t, B(1)) == t, "atan2(" + hex(t) + ", 1) is x", report);
	}
	f += expect(erf(big) == B(1) && erfc(big) == minpos && erfc(-big) == B(2), "erf, erfc of 2^1400", report);
	f += expect(tanh(big) == B(1) && atan(big) == B(1.5707963267948966) && cosh(big) == maxpos && sinh(-big) == -maxpos, "tanh, atan, cosh, sinh of 2^1400", report);
	f += expect(!lgamma(big).isnar() && lgamma(big) > B::pow2(1409) && lgamma(big) < B::pow2(1410), "lgamma(2^1400) ~ 2^1400 (1400 ln 2 - 1)", report);
	f += expect(tgamma(big) == maxpos && tgamma(tiny) == B::pow2(1400), "tgamma(2^1400) saturates, tgamma(2^-1400) = 2^1400", report);
	f += expect(tgamma(B(-1048575.5)).ispos() && tgamma(B(-1048576.5)).isneg(), "tgamma signs far past the poles", report);
	// domain errors and poles stay NaR
	f += expect(sqrt(B(-1)).isnar() && log(B(0)).isnar() && log(B(-1)).isnar() && asin(B(2)).isnar() && acosh(B(0.5)).isnar(), "domain errors are NaR", report);
	f += expect(tgamma(B(-3)).isnar() && lgamma(B(0)).isnar() && atanh(B(1)).isnar(), "poles are NaR", report);
	f += expect(pow(B(0), B(-1)).isnar() && pow(B(-2), B(0.5)).isnar() && pow(B(0), B(2)).iszero() && pow(B(5), B(0)) == B(1), "pow special cases", report);
	return f;
}

// inside qd's range, against the qd kernels rounded by from_qd
int VerifyAgainstQd(unsigned count, bool report) {
	using namespace sw::universal;
	using bposit_math::to_qd;
	using bposit_math::from_qd;
	int f = 0;
	std::uint64_t state = 0x5851F42D4C957F2Dull;
	auto draw = [&](int lo, int hi) {   // a b-posit of scale in [lo, hi]
		for (;;) {
			state = state * 6364136223846793005ull + 1442695040888963407ull;
			B v; v.setbits(state >> 32);
			if (!v.isnar() && !v.iszero() && v.scale() >= lo && v.scale() <= hi) return v;
		}
	};
	auto check = [&](const char* name, const B& x, const B& got, const qd& ref) {
		const B want = from_qd<B>(ref);
		if (got != want) { ++f; if (report && f < 10) std::cerr << "FAIL " << name << '(' << hex(x) << ") = " << hex(got) << ", want " << hex(want) << '\n'; }
	};
	for (unsigned k = 0; k < count; ++k) {
		// |t| < 1024 and, for exp, |e| < 512: exp(e) and its 212 bits below stay inside qd's range
		const B w = abs(draw(-500, 500)), t = draw(-30, 9), e = draw(-30, 8), s = draw(-60, 0);
		check("sqrt", w, sqrt(w), sqrt(to_qd(w)));
		check("log", w, log(w), log(to_qd(w)));
		check("exp", e, exp(e), exp(to_qd(e)));
		check("sin", t, sin(t), sin(to_qd(t)));
		check("cos", t, cos(t), cos(to_qd(t)));
		check("atan", w, atan(w), atan(to_qd(w)));
		check("tanh", t, tanh(t), tanh(to_qd(t)));
		check("asin", s, asin(s), asin(to_qd(s)));
	}
	return f;
}

// x - n y by long division in chunks that fit 64 bits: the pre-#2336 algorithm, O(exponent gap)
B remainder_reference(const B& x, const B& y, bool nearest) {
	const B ax = abs(x), ay = abs(y);
	const auto dx = ax.decode_fields(), dy = ay.decode_fields();
	std::uint64_t mx = (std::uint64_t(1) << dx.nf) | dx.frac, my = (std::uint64_t(1) << dy.nf) | dy.frac;
	int ex = dx.scale - static_cast<int>(dx.nf), ey = dy.scale - static_cast<int>(dy.nf);
	if (ax < ay) {
		if (!nearest) return x;
		// 2 |x| > |y|: mx 2^(ex + 1) against my 2^ey, the larger exponent's significand shifted
		bool more;
		const int d = ex + 1 - ey;
		if (d >= 0) more = (d >= 62 - static_cast<int>(std::bit_width(mx))) || ((mx << d) > my);
		else more = (-d < 62 - static_cast<int>(std::bit_width(my))) && (mx > (my << -d));
		return more ? (x.isneg() ? x + ay : x - ay) : x;
	}
	std::uint64_t Y, r;
	int unit;
	bool odd = false;
	if (ey > ex) { unit = ex; Y = my << (ey - ex); r = mx % Y; odd = ((mx / Y) & 1u) != 0u; }   // <= |x| / 2^ex: fits
	else {
		unit = ey; Y = my; r = mx % Y;
		std::uint64_t quotient = mx / Y;
		int d = ex - ey;
		const int room = 63 - static_cast<int>(std::bit_width(Y));
		while (d > 0) {
			const int step = d < room ? d : room;
			const std::uint64_t t = r << step;
			quotient = t / Y;
			r = t % Y;
			d -= step;
		}
		odd = (quotient & 1u) != 0u;
	}
	bool negative = x.isneg();
	if (nearest && (2 * r > Y || (2 * r == Y && odd))) { r = Y - r; negative = !negative; }
	if (r == 0u) return B(0);
	const unsigned msb = static_cast<unsigned>(std::bit_width(r)) - 1u;
	const std::uint64_t frac = (msb == 0u) ? 0u : (r & ((std::uint64_t(1) << msb) - 1u));
	B result;
	result.setbits(B::encode(negative, static_cast<int>(msb) + unit, frac, msb, false));
	return result;
}

int VerifyRemainder(unsigned count, bool report) {
	int f = 0;
	// the sweep's case, and powers of two modulo 3: 2^1400 = 1 mod 3, 2^1401 = 2 mod 3
	const B x = B(1.75) * B::pow2(1100), y = B(1.5) * B::pow2(1101);
	f += expect(remainder(x, y) == -(B(1.25) * B::pow2(1100)), "remainder(1.75 2^1100, 1.5 2^1101) = -1.25 2^1100", report);
	f += expect(fmod(x, y) == x, "fmod(1.75 2^1100, 1.5 2^1101) = x", report);
	f += expect(fmod(B::pow2(1400), B(3)) == B(1) && remainder(B::pow2(1400), B(3)) == B(1), "2^1400 mod 3 = 1", report);
	f += expect(fmod(B::pow2(1401), B(3)) == B(2) && remainder(B::pow2(1401), B(3)) == B(-1), "2^1401 mod 3 = 2, remainder -1", report);
	// random pairs over the whole range, every gap, against the long division
	std::uint64_t state = 0x14057B7EF767814Full;
	auto draw = [&]() { for (;;) { state = state * 6364136223846793005ull + 1442695040888963407ull; B v; v.setbits(state >> 32); if (!v.isnar() && !v.iszero()) return v; } };
	for (unsigned k = 0; k < count; ++k) {
		const B a = draw();
		B b = draw();
		// half the pairs within a few binades of each other: only there can 2 |x| > |y| > |x| hold,
		// the case remainder decided through qd, whose infinities compare equal past 2^1024
		if (k % 2 == 1) {
			state = state * 6364136223846793005ull + 1442695040888963407ull;
			b.setbits(a.raw() + (state >> 40) - (std::uint64_t(1) << 23));
			if (b.isnar() || b.iszero() || b.sign() != a.sign()) continue;
		}
		for (bool nearest : { false, true }) {
			const B got = nearest ? remainder(a, b) : fmod(a, b), want = remainder_reference(a, b, nearest);
			if (got != want) { ++f; if (report && f < 10) std::cerr << "FAIL " << (nearest ? "remainder(" : "fmod(") << hex(a) << ", " << hex(b) << ") = " << hex(got) << ", want " << hex(want) << '\n'; }
		}
	}
	return f;
}

// atan2(y, 2^k) for a tiny ratio q = y 2^-k (CodeRabbit on #2336): atan(q) lies just below q, so it
// is q rounded with ties toward zero. Where q is a midpoint at its scale (y carries more fraction
// bits than the binade of q), the Ziv loop returned the even neighbor. The expected b-posit is q less
// one unit of its 62nd bit, with a sticky bit, rounded by the encoder: independent of efloat.
int VerifyAtan2TinyRatio(unsigned count, bool report) {
	int fails = 0;
	std::uint64_t state = 0xBF58476D1CE4E5B9ull;
	auto lcg = [&]() { state = state * 6364136223846793005ull + 1442695040888963407ull; return state; };
	for (unsigned n = 0; n < count; ++n) {
		B y(1.0 + static_cast<double>(lcg() >> 44) / 1048576.0);   // [1, 2) on a 2^-20 grid
		if (lcg() & 1u) y = -y;
		const int k = 40 + static_cast<int>(lcg() % 1490u);
		const auto d = y.decode_fields();
		if (d.frac == 0u) continue;
		const std::uint64_t sig = d.frac << (62u - d.nf);           // q's fraction at 62 bits
		B want;
		want.setbits(B::encode(d.negative, d.scale - k, sig - 1u, 62u, true));
		const B got = atan2(y, B::pow2(k));
		if (got != want) {
			++fails;
			if (report && fails <= 5) std::cerr << "FAIL atan2(" << hex(y) << ", 2^" << k << ") = " << hex(got) << ", want " << hex(want) << '\n';
		}
	}
	return fails;
}

// hypot near its ties (CodeRabbit on #2336): x^2 + y^2 = m^2 with m the midpoint of neighbors lo < hi,
// at x = (2^k - 1) 2^j, y = 2^((k+2)/2 + j) and m = (2^k + 1) 2^j, k = nf + 1 at m's scale, k even.
// hypot(x, y) and hypot(x, y, 0) are the tie, rounded to the even one; hypot(x, y, minpos) lies just
// above it, so it is hi. A Ziv loop, and quad-double's last stage, took that for the tie.
template<typename B>
int VerifyHypotNearTies(bool report) {
	namespace bm = sw::universal::bposit_math;
	using bm::engine;
	using sw::universal::SpecificValue;
	int fails = 0, cases = 0;
	auto expect_eq = [&](const B& got, const B& want, const char* what, int s) {
		if (got == want) return;
		if (report && ++fails <= 6) std::cerr << "FAIL " << sw::universal::type_tag(got) << ' ' << what << " at scale " << s << '\n';
		else if (!report) ++fails;
	};
	for (int s = B::minscale + 2; s <= B::maxscale - 2; ++s) {
		const int nf = static_cast<int>(B::pow2(s).decode_fields().nf), k = nf + 1, j = s - k;
		if (k % 2 != 0 || k > 60 || (k + 2) / 2 + j < B::minscale) continue;
		const B x = B(static_cast<double>((std::uint64_t(1) << k) - 1u)) * B::pow2(j), y = B::pow2((k + 2) / 2 + j);
		const B lo = B::pow2(s), hi = B(static_cast<double>((std::uint64_t(1) << k) + 2u)) * B::pow2(j);
		B next(lo);
		++next;
		const auto dx = x.decode_fields();
		if (next != hi || dx.scale != s - 1 || static_cast<int>(dx.nf) < k - 1) continue;   // x not exact here
		++cases;
		const B tiny(SpecificValue::minpos), even = (lo.raw() & 1u) == 0u ? lo : hi;
		expect_eq(hypot(x, y, tiny), hi, "hypot(x, y, minpos)", s);
		expect_eq(bm::hypot<engine::qd_only>(x, y, tiny), hi, "hypot(x, y, minpos), qd only", s);
		expect_eq(bm::hypot<engine::dd_then_qd>(x, y, tiny), hi, "hypot(x, y, minpos), dd then qd", s);
		expect_eq(hypot(x, y, B(0)), even, "hypot(x, y, 0) on the tie", s);
		expect_eq(hypot(x, y), even, "hypot(x, y) on the tie", s);
		expect_eq(bm::hypot<engine::qd_only>(x, y), even, "hypot(x, y) on the tie, qd only", s);
	}
	if (cases == 0) { ++fails; if (report) std::cerr << "FAIL " << sw::universal::type_tag(B()) << " no tie scales found\n"; }
	return fails;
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
	std::string test_suite  = "bposit math past the quad-double range";
	std::string test_tag    = "wide range";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyPastDouble(true), "bposit<32,6,8>", "past double");
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyPastDouble(reportTestCases), "bposit<32,6,8>", "past double");
	nrOfFailedTestCases += ReportTestResult(VerifyAgainstQd(300, reportTestCases), "bposit<32,6,8>", "against qd");
	nrOfFailedTestCases += ReportTestResult(VerifyRemainder(3000, reportTestCases), "bposit<32,6,8>", "fmod, remainder");
	nrOfFailedTestCases += ReportTestResult(VerifyHypotNearTies<B>(reportTestCases), "bposit<32,6,8>", "hypot near its ties");
	nrOfFailedTestCases += ReportTestResult(VerifyAtan2TinyRatio(2000, reportTestCases), "bposit<32,6,8>", "atan2 of a tiny ratio");
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyAgainstQd(3000, reportTestCases), "bposit<32,6,8>", "against qd");
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyRemainder(30000, reportTestCases), "bposit<32,6,8>", "fmod, remainder");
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
