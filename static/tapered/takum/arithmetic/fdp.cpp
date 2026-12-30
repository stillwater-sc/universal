// fdp.cpp: fused dot products of the linear takum through the generalized quire
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// At the quire's scale, 2^-radix_point, every takum and every product of two is an integer,
// so the exact sum of products is an integer too; 1280 bits hold it for every configuration
// below.  The resolved result must be that sum rounded once: ties to the even encoding, and
// saturated to +/-minpos or +/-maxpos, never to 0 or NaR.
//
// The nearest-value reference needs a fraction field at every scale, so nbits >= 13.  Below
// that a takum rounds its encoding, not its value, at the ends of the range (#2079); those
// widths are checked over all pairs against the type's own correctly rounded product.
#include <universal/utility/directives.hpp>
#include <algorithm>
#include <vector>
#include <universal/number/takum/takum.hpp>
#include <universal/number/integer/integer.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

using BigInt = sw::universal::integer<1280, std::uint32_t>;

template<typename T>
T pattern(std::uint64_t bits) { T v; v.setbits(bits); return v; }

// v * 2^(radix_point / 2) as an integer; exact for every takum value
template<typename T>
BigInt scaled(const T& v) {
	BigInt r(0);
	if (v.iszero()) return r;
	const auto d = T::Codec::decode(v.magnitude_bits());
	const std::uint64_t S = (1ull << d.p) | d.M_bits;
	r = BigInt(static_cast<long long>(S));                       // S < 2^60
	r <<= static_cast<int>(d.c - static_cast<int64_t>(d.p)) + static_cast<int>(sw::universal::quire_traits<T>::radix_point / 2u);
	return v.sign() ? -r : r;
}
// v * 2^radix_point, the scale of the sum
template<typename T>
BigInt scaled_sum(const T& v) {
	BigInt r = scaled(v);
	r <<= static_cast<int>(sw::universal::quire_traits<T>::radix_point / 2u);
	return r;
}

BigInt babs(const BigInt& v) { return (v < BigInt(0)) ? -v : v; }

// is `got` the exact sum X, at scale 2^-radix_point, rounded once into T?
template<typename T>
bool correctly_rounded(const T& got, const BigInt& X) {
	static_assert(T::nbits >= 13, "the nearest-value reference needs a fraction field at every scale");
	using sw::universal::SpecificValue;
	if (X == BigInt(0)) return got.iszero();
	if (got.isnar() || got.iszero()) return false;
	const bool neg = X < BigInt(0);
	if (got.sign() != neg) return false;
	const T maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
	const BigInt ax = babs(X);
	if (ax >= scaled_sum(maxpos)) return got == (neg ? -maxpos : maxpos);
	if (ax <= scaled_sum(minpos)) return got == (neg ? -minpos : minpos);
	const BigInt mine = babs(X - scaled_sum(got));
	for (int k = -1; k <= 1; k += 2) {
		T nb(got);
		if (k < 0) --nb; else ++nb;
		if (nb.isnar() || nb.iszero()) continue;
		const BigInt d = babs(X - scaled_sum(nb));
		if (d < mine) return false;
		if (d == mine && got.at(0)) return false;                // a tie must go to the even encoding
	}
	return true;
}

// Random patterns, so every scale of the format, with exact cancellations and tiny residues.
// The reversed sum must give the same bits.
template<typename T>
int VerifyRandomDotProducts(unsigned count, bool report) {
	int fails = 0;
	std::uint64_t state = 0x853C49E6748FEA9Bull;
	auto word = [&]() { state = state * 6364136223846793005ull + 1442695040888963407ull; return state >> 16; };
	auto next = [&]() {
		T v = pattern<T>((word() << 32) ^ word());
		if (word() % 4 == 0) v = pattern<T>(1 + word() % 15);    // near minpos
		if (v.isnar()) v.setzero();
		return v;
	};
	for (unsigned t = 0; t < count; ++t) {
		std::vector<T> x, y;
		const unsigned terms = 1 + (t % 24);
		for (unsigned i = 0; i < terms; ++i) {
			x.push_back(next()); y.push_back(next());
			if (word() % 2 == 0) {                               // cancel the term, exactly or but for one ULP
				x.push_back(-x.back());
				T b = y.back();
				if (word() % 4 == 0) { ++b; if (b.isnar()) b = y.back(); }
				y.push_back(b);
			}
		}
		BigInt X(0);
		for (std::size_t i = 0; i < x.size(); ++i) X = X + scaled(x[i]) * scaled(y[i]);
		const T got = sw::universal::fdp(x, y);
		std::reverse(x.begin(), x.end());
		std::reverse(y.begin(), y.end());
		if (!correctly_rounded(got, X) || sw::universal::fdp(x, y) != got) {
			++fails;
			if (report && fails < 5) std::cerr << "FAIL " << sw::universal::type_tag(got) << " fdp of " << x.size() << " terms = " << double(got) << '\n';
		}
	}
	return fails;
}

// every pair of encodings: a single product through the quire is the type's own product
template<typename T>
int VerifyAllProducts(bool report) {
	int fails = 0;
	constexpr std::uint64_t N = 1ull << T::nbits;
	sw::universal::quire<T> q;
	for (std::uint64_t i = 0; i < N; ++i) {
		const T a = pattern<T>(i);
		q = a;                                                   // assignment is exact
		bool ok = a.isnar() ? sw::universal::quire_resolve(q).isnar() : sw::universal::quire_resolve(q) == a;
		for (std::uint64_t j = i; j < N; ++j) {
			const T b = pattern<T>(j);
			q.clear();
			q += sw::universal::quire_mul(a, b);
			const T got = sw::universal::quire_resolve(q), ref = a * b;
			if (ref.isnar() ? !got.isnar() : got != ref) ok = false;
		}
		if (!ok) {
			++fails;
			if (report && fails < 5) std::cerr << "FAIL " << sw::universal::type_tag(a) << " products of " << double(a) << '\n';
		}
	}
	return fails;
}

// the two ends of the product range: minpos^2 lands on bit 0 and survives beside maxpos^2
template<typename T>
int VerifyRangeEnds(bool report) {
	using sw::universal::SpecificValue;
	int fails = 0;
	auto expect = [&](bool ok, const char* what) { if (!ok) { ++fails; if (report) std::cerr << "FAIL " << sw::universal::type_tag(T{}) << ' ' << what << '\n'; } };
	const T maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos);
	const auto small = sw::universal::quire_mul(minpos, minpos), large = sw::universal::quire_mul(maxpos, maxpos);
	sw::universal::quire<T> q;
	q += small;
	expect(q[0], "minpos^2 must set the lowest bit of the accumulator");
	q += large;
	expect(q.scale() == 2 * static_cast<int>(maxpos.scale()) + (T::nbits > 12 ? 1 : 0), "the scale of maxpos^2");
	q -= large;
	expect(q[0] && sw::universal::quire_resolve(q) == minpos, "maxpos^2 cancels and leaves minpos^2");
	q -= small;
	expect(q.iszero(), "and minpos^2 cancels to zero");
	return fails;
}

// a*b - c*p near minpos: exactly 2 u^2 p^2, nonzero only far below the square of 2^-255
template<typename T>
int VerifyTinyResidue(bool report) {
	int fails = 0;
	T p(1);
	for (int i = 0; i < 254; ++i) p /= T(2);                     // 2^-254 is exact
	T a(p), b(p), c(p);
	++a;                                                         // (1 + u) p,   u = 2^-(nbits - 12)
	++b; ++b;                                                    // (1 + 2u) p
	++c; ++c; ++c;                                               // (1 + 3u) p
	const std::vector<T> x{ a, -c }, y{ b, p };
	const BigInt X = scaled(x[0]) * scaled(y[0]) + scaled(x[1]) * scaled(y[1]);
	const T got = sw::universal::fdp(x, y);
	if (X == BigInt(0) || got != T(sw::universal::SpecificValue::minpos)) {
		++fails;
		if (report) std::cerr << "FAIL " << sw::universal::type_tag(got) << " tiny residue: got " << double(got) << " (must be minpos)\n";
	}
	return fails;
}

// The sticky bit: a sum on the midpoint between a takum and its even lower neighbour, moved by
// +-minpos^2, far below the 63 bits quire_resolve reads (#2360: without the sticky bit the residue
// was lost and every case rounded to the even neighbour, and the random dot products never sit on
// a midpoint). The exact tie itself goes to the even neighbour.
template<typename T>
int VerifyStickyTie(bool report) {
	using sw::universal::SpecificValue;
	int fails = 0;
	auto check = [&](bool ok, const char* what) { if (!ok) { ++fails; if (report) std::cerr << "FAIL " << sw::universal::type_tag(T()) << ' ' << what << '\n'; } };
	const T one(1), minpos(SpecificValue::minpos);
	T next(one);
	++next;
	const T half_ulp = (next - one) / T(2);                    // a power of two: exact
	check((one.raw_bits() & 1u) == 0u, "1 is an even encoding");
	check(sw::universal::fdp(std::vector<T>{ one, half_ulp }, std::vector<T>{ one, one }) == one, "1 + ulp/2 ties to the even 1");
	check(sw::universal::fdp(std::vector<T>{ one, half_ulp, minpos }, std::vector<T>{ one, one, minpos }) == next, "1 + ulp/2 + minpos^2 rounds up");
	check(sw::universal::fdp(std::vector<T>{ one, half_ulp, -minpos }, std::vector<T>{ one, one, minpos }) == one, "1 + ulp/2 - minpos^2 rounds down");
	check(sw::universal::fdp(std::vector<T>{ -one, -half_ulp, -minpos }, std::vector<T>{ one, one, minpos }) == -next, "-(1 + ulp/2 + minpos^2) rounds away from 0");
	// the midpoint above the odd next: the tie goes up to the even encoding, and -minpos^2 brings it back
	T next2(next);
	++next2;
	check(sw::universal::fdp(std::vector<T>{ next, half_ulp }, std::vector<T>{ one, one }) == next2, "next + ulp/2 ties to the even next2");
	check(sw::universal::fdp(std::vector<T>{ next, half_ulp, -minpos }, std::vector<T>{ one, one, minpos }) == next, "next + ulp/2 - minpos^2 rounds down");
	return fails;
}

// g guard bits hold 2^g worst-case products; past them the sum saturates
template<typename T, unsigned g>
int VerifyCapacity(bool report) {
	using sw::universal::SpecificValue;
	int fails = 0;
	const T maxpos(SpecificValue::maxpos);
	for (int s = 0; s < 2; ++s) {
		sw::universal::quire<T, g> q;
		const auto product = sw::universal::quire_mul(s ? -maxpos : maxpos, maxpos);
		for (unsigned i = 0; i < (1u << g); ++i) q += product;
		if (q.isoverflow()) ++fails;
		for (unsigned i = 0; i < (1u << g); ++i) q += product;
		if (!q.isoverflow() || sw::universal::quire_resolve(q) != (s ? -maxpos : maxpos)) ++fails;
	}
	if (fails && report) std::cerr << "FAIL " << sw::universal::type_tag(maxpos) << " capacity " << g << '\n';
	return fails;
}

template<typename T>
int VerifySpecialCases(bool report) {
	using sw::universal::SpecificValue;
	int fails = 0;
	auto expect = [&](bool ok, const char* what) { if (!ok) { ++fails; if (report) std::cerr << "FAIL " << sw::universal::type_tag(T{}) << ' ' << what << '\n'; } };
	const T maxpos(SpecificValue::maxpos), nar(SpecificValue::nar), one(1), zero(0);
	expect(sw::universal::fdp(std::vector<T>{ one, nar }, std::vector<T>{ one, one }).isnar(), "a NaR term makes the sum NaR");
	expect(sw::universal::fdp(std::vector<T>{ nar, one }, std::vector<T>{ zero, one }).isnar(), "NaR * 0 makes the sum NaR");
	expect(sw::universal::fdp(std::vector<T>{ zero, zero }, std::vector<T>{ one, maxpos }).iszero(), "all-zero products sum to zero");
	expect(sw::universal::fdp(std::vector<T>{ maxpos, maxpos }, std::vector<T>{ maxpos, maxpos }) == maxpos, "maxpos^2 + maxpos^2 saturates to maxpos");
	expect(sw::universal::fdp(std::vector<T>{ maxpos, -maxpos }, std::vector<T>{ maxpos, maxpos }).iszero(), "maxpos^2 - maxpos^2 is exactly zero");
	expect(sw::universal::fdp(std::vector<T>{}, std::vector<T>{}).iszero(), "an empty sum is zero");
	// the quire's own operators take a takum exactly
	sw::universal::quire<T> q;
	q = maxpos; q += one; q -= maxpos;
	expect(sw::universal::quire_resolve(q) == one, "maxpos + 1 - maxpos is 1");
	q += nar;
	expect(sw::universal::quire_resolve(q).isnar(), "adding NaR makes the quire NaR");
	// strided forms: n bounds the index, and a caller error gives NaR (#2080)
	const std::vector<T> x{ one, T(4), T(2), T(4), T(2) };
	expect(sw::universal::fdp_stride(5, x, 2, x, 2) == T(9), "fdp_stride over every other element: 1 + 4 + 4");
	expect(sw::universal::fdp_stride(4, x, 2, x, 2) == T(5), "fdp_stride(4, x, 2): indices 0 and 2, 1 + 4");
	expect(sw::universal::fdp_stride(1, x, 2, x, 2) == T(1), "fdp_stride(1, x, 2): index 0 only");
	expect(sw::universal::fdp_stride(5, x, 0, x, 2).isnar(), "fdp_stride with a zero stride is NaR");
	expect(sw::universal::fdp_stride(7, x, 2, x, 2).isnar(), "fdp_stride past the end of the vectors is NaR");
	expect(sw::universal::fdp_stride(0, x, 0, x, 0).iszero(), "fdp_stride of no terms is zero, whatever the strides");
	expect(sw::universal::fdp(x, std::vector<T>{ one, one }).isnar(), "fdp with y shorter than x is NaR");
	return fails;
}

// rbits = 4: |c| < 2^16, a quire of about 32 KB
int VerifyWideRegime(bool report) {
	using T = sw::universal::takum<32, 4>;
	using sw::universal::SpecificValue;
	static_assert(sw::universal::quire_traits<T>::range > 262144u, "takum<32,4> quire range");
	int fails = VerifyRangeEnds<T>(report);
	const T maxpos(SpecificValue::maxpos), minpos(SpecificValue::minpos), one(1);
	if (sw::universal::fdp(std::vector<T>{ maxpos, -maxpos, minpos }, std::vector<T>{ one, one, one }) != minpos) ++fails;
	if (sw::universal::fdp(std::vector<T>{ T(3), T(-7) }, std::vector<T>{ T(5), T(2) }) != one) ++fails;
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
	std::string test_suite  = "takum fused dot product";
	std::string test_tag    = "fdp";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult(VerifyRandomDotProducts<takum<16>>(100, true), "takum<16>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<takum<8>>(reportTestCases),  "takum<8>",    "special cases");
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<takum<32>>(reportTestCases), "takum<32>",   "special cases");
	nrOfFailedTestCases += ReportTestResult(VerifySpecialCases<takum<64>>(reportTestCases), "takum<64>",   "special cases");
	nrOfFailedTestCases += ReportTestResult(VerifyStickyTie<takum<16>>(reportTestCases),   "takum<16>",   "sticky bit at a tie");
	nrOfFailedTestCases += ReportTestResult(VerifyStickyTie<takum<32>>(reportTestCases),   "takum<32>",   "sticky bit at a tie");
	nrOfFailedTestCases += ReportTestResult(VerifyStickyTie<takum<64>>(reportTestCases),   "takum<64>",   "sticky bit at a tie");
	nrOfFailedTestCases += ReportTestResult(VerifyRangeEnds<takum<8>>(reportTestCases),     "takum<8>",    "range ends");
	nrOfFailedTestCases += ReportTestResult(VerifyRangeEnds<takum<12>>(reportTestCases),    "takum<12>",   "range ends");
	nrOfFailedTestCases += ReportTestResult(VerifyRangeEnds<takum<13>>(reportTestCases),    "takum<13>",   "range ends");
	nrOfFailedTestCases += ReportTestResult(VerifyRangeEnds<takum<16>>(reportTestCases),    "takum<16>",   "range ends");
	nrOfFailedTestCases += ReportTestResult(VerifyRangeEnds<takum<32>>(reportTestCases),    "takum<32>",   "range ends");
	nrOfFailedTestCases += ReportTestResult(VerifyRangeEnds<takum<64>>(reportTestCases),    "takum<64>",   "range ends");
	nrOfFailedTestCases += ReportTestResult(VerifyTinyResidue<takum<16>>(reportTestCases),  "takum<16>",   "tiny residue");
	nrOfFailedTestCases += ReportTestResult(VerifyTinyResidue<takum<64>>(reportTestCases),  "takum<64>",   "tiny residue");
	nrOfFailedTestCases += ReportTestResult(VerifyCapacity<takum<16>, 4>(reportTestCases),  "takum<16>",   "guard bits");
	nrOfFailedTestCases += ReportTestResult(VerifyCapacity<takum<64>, 8>(reportTestCases),  "takum<64>",   "guard bits");
	nrOfFailedTestCases += ReportTestResult(VerifyWideRegime(reportTestCases),              "takum<32,4>", "a 32 KB quire");
	nrOfFailedTestCases += ReportTestResult(VerifyAllProducts<takum<8>>(reportTestCases),   "takum<8>",    "all products");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomDotProducts<takum<16>>(400, reportTestCases), "takum<16>", "random dot products");
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult(VerifyRandomDotProducts<takum<13>>(400, reportTestCases), "takum<13>", "random dot products");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomDotProducts<takum<32>>(400, reportTestCases), "takum<32>", "random dot products");
#endif
#if REGRESSION_LEVEL_3
	nrOfFailedTestCases += ReportTestResult(VerifyAllProducts<takum<10>>(reportTestCases),  "takum<10>",   "all products");
	nrOfFailedTestCases += ReportTestResult(VerifyRandomDotProducts<takum<64>>(400, reportTestCases), "takum<64>", "random dot products");
#endif
#if REGRESSION_LEVEL_4
	nrOfFailedTestCases += ReportTestResult(VerifyAllProducts<takum<12>>(reportTestCases),  "takum<12>",   "all products");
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
