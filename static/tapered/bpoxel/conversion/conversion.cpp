// conversion.cpp: the bpoxel encoding and conversion, against the independent bposit lattice
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A bpoxel<nbits, rs, es> is the lattice of a bposit<nbits - 1, rs, es> plus a ubit (#2376).
// The reference for every lattice value is Universal's own bposit, which shares no code with
// the bpoxel's truncating encoder.  For every tile of each small configuration:
//   - the lower endpoint is the bposit value at the tile's lattice index, and the upper
//     endpoint of an open tile is the next bposit value (inf above maxpos)
//   - tiles are ordered: lower(T) <= upper(T) <= lower(T + 1)
//   - negation is two's-complement negation of the pattern, for exact and open tiles
//   - the bounded tile: every open tile strictly between minpos and maxpos is at most
//     2^-fbitsmin wide, relative to its lower end, and that bound is reached
// and for conversion from double:
//   - every lattice value converts to its exact tile
//   - every midpoint, and a hair either side of every lattice value, converts to the
//     unique open tile that contains it -- never rounded
//   - [2^minscale, minpos) lands in (0, minpos): minpos = 2^minscale (1 + 2^-fbitsmin) is not
//     a power of two, so the encoder's bottom binade holds no lattice point
//   - above maxpos, below minpos and their negatives land on the four end tiles
//   - 2^s at every scale: the exact tile of its bposit, or the end tile past the range
#include <universal/utility/directives.hpp>
#include <cmath>
#include <string>
#include <universal/number/bpoxel/bpoxel.hpp>
#include <universal/number/bposit/bposit.hpp>
#include <universal/verification/test_suite.hpp>

namespace {

template<unsigned nbits, unsigned rs, unsigned es>
int VerifyTiles(bool report) {
	using X = sw::universal::bpoxel<nbits, rs, es, std::uint16_t>;
	using P = sw::universal::bposit<nbits - 1, rs, es, std::uint16_t>;
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (report && fails < 10) std::cerr << "FAIL " << sw::universal::type_tag(X{}) << ": " << what << '\n'; };
	auto lattice_value = [](std::int64_t lattice) {
		P p;
		p.setbits(static_cast<std::uint64_t>(lattice) & ((1ull << (nbits - 1)) - 1ull));
		return p.isnar() ? -INFINITY : double(p);
	};
	const std::int64_t half = std::int64_t(1) << (nbits - 1);
	double previous_upper = -INFINITY;
	for (std::int64_t t = -half; t < half; ++t) {
		X x;
		x.setbits(static_cast<std::uint64_t>(t));
		if (x.isnar()) continue;
		const std::int64_t L = t >> 1;
		const bool u = (t & 1) != 0;
		if (x.lattice() != L || x.ubit() != u) fail("pattern " + std::to_string(t) + " decodes to the wrong lattice index or ubit");
		const double lo = x.template lower<double>(), hi = x.template upper<double>();
		if (lo != lattice_value(L)) fail("lower endpoint of tile " + std::to_string(t));
		const double want_hi = !u ? lo : (L == X::lattice_maxpos ? INFINITY : lattice_value(L + 1));
		if (hi != want_hi) fail("upper endpoint of tile " + std::to_string(t));
		if (u ? !(lo < hi) : (lo != hi)) fail("tile " + std::to_string(t) + " is not a point or an open interval");
		if (!(lo >= previous_upper)) fail("tiles are not ordered at " + std::to_string(t));
		previous_upper = hi;
		const X n = -x;
		const double nlo = n.template lower<double>(), nhi = n.template upper<double>();
		if (nlo != -hi || nhi != -lo || n.ubit() != u) fail("negation of tile " + std::to_string(t));
	}
	return fails;
}

// The bounded tile: (lo, hi) with minpos <= lo and hi <= maxpos has hi - lo <= lo 2^-fbitsmin.
// lo = 2^s (1 + f) with F >= fbitsmin fraction bits gives hi - lo = 2^(s - F), so the relative
// width is 2^-F / (1 + f): largest, 2^-fbitsmin exactly, at the first tile of a binade where
// the regime is longest.  Checked against the bposit's values, both the bound and its reach.
template<unsigned nbits, unsigned rs, unsigned es>
int VerifyTileWidth(bool report) {
	using X = sw::universal::bpoxel<nbits, rs, es, std::uint32_t>;
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (report && fails < 10) std::cerr << "FAIL " << sw::universal::type_tag(X{}) << ": " << what << '\n'; };
	const double bound = std::ldexp(1.0, -static_cast<int>(X::fbitsmin));
	double widest = 0.0;
	unsigned open_tiles = 0;
	for (std::int64_t L = 1; L < X::lattice_maxpos; ++L) {             // (minpos, ...) up to (..., maxpos)
		X x;
		x.setbits((static_cast<std::uint64_t>(L) << 1) | 1u);
		const double lo = x.template lower<double>(), hi = x.template upper<double>();
		// hi - lo is exact; the quotient rounds, but the bound is a power of two, so which
		// side of it the quotient lies on is exact
		const double relative = (hi - lo) / lo;
		if (relative > bound) fail("tile above " + std::to_string(lo) + " is " + std::to_string(relative) + " wide, past 2^-" + std::to_string(X::fbitsmin));
		if (relative > widest) widest = relative;
		++open_tiles;
	}
	if (widest != bound) fail("the widest tile is " + std::to_string(widest) + ", not 2^-fbitsmin: the bound is not tight");
	if (open_tiles == 0) fail("no tiles checked");
	return fails;
}

template<unsigned nbits, unsigned rs, unsigned es>
int VerifyConversion(bool report) {
	using X = sw::universal::bpoxel<nbits, rs, es, std::uint16_t>;
	using P = sw::universal::bposit<nbits - 1, rs, es, std::uint16_t>;
	int fails = 0;
	auto fail = [&](const std::string& what) { ++fails; if (report && fails < 10) std::cerr << "FAIL " << sw::universal::type_tag(X{}) << ": " << what << '\n'; };
	// a real v lands in a tile that contains it: exactly, or strictly inside an open one
	auto contains = [](const X& x, double v) {
		const double lo = x.template lower<double>(), hi = x.template upper<double>();
		return x.isexact() ? (lo == v) : (lo < v && v < hi);
	};
	const unsigned N = 1u << (nbits - 1);
	for (unsigned p = 0; p < N; ++p) {
		P pv; pv.setbits(p);
		if (pv.isnar()) continue;
		const double v = double(pv);
		const X x(v);
		if (!x.isexact() || x.template lower<double>() != v) fail("lattice value " + std::to_string(v) + " is not an exact tile");
		for (double probe : { std::nextafter(v, INFINITY), std::nextafter(v, -INFINITY) }) {
			if (probe == 0.0) continue;
			const X y(probe);
			if (!contains(y, probe) || y.isexact()) fail("a hair from " + std::to_string(v) + " is not in an open tile containing it");
		}
		P next(pv); ++next;
		if (!next.isnar() && double(next) > v) {
			const double mid = 0.5 * (v + double(next));
			const X m(mid);
			if (!contains(m, mid) || m.isexact() || m.template lower<double>() != v) fail("midpoint above " + std::to_string(v) + " is not in the open tile above it");
		}
	}
	// the bottom binade: [2^minscale, minpos) holds no lattice point, so it is all (0, minpos)
	const double minpos = double(X(sw::universal::SpecificValue::minpos)), maxpos = double(X(sw::universal::SpecificValue::maxpos));
	const double bottom = std::ldexp(1.0, X::minscale);
	if (!(bottom < minpos)) fail("minpos is not above 2^minscale");
	for (double v : { bottom, std::nextafter(bottom, INFINITY), 0.5 * (bottom + minpos), std::nextafter(minpos, 0.0) }) {
		const X x(v), y(-v);
		if (x.isexact() || x.template lower<double>() != 0.0 || x.template upper<double>() != minpos) fail(std::to_string(v) + " in [2^minscale, minpos) is not (0, minpos)");
		if (y.isexact() || y.template lower<double>() != -minpos || y.template upper<double>() != 0.0) fail("its negative is not (-minpos, 0)");
	}
	// the end tiles
	if (X(maxpos * 4.0) != X(sw::universal::SpecificValue::infpos)) fail("above maxpos is not (maxpos, inf)");
	if (X(-maxpos * 4.0) != X(sw::universal::SpecificValue::infneg)) fail("below -maxpos is not (-inf, -maxpos)");
	if (!contains(X(minpos / 4.0), minpos / 4.0) || X(minpos / 4.0).template lower<double>() != 0.0) fail("below minpos is not (0, minpos)");
	if (!contains(X(-minpos / 4.0), -minpos / 4.0)) fail("above -minpos is not (-minpos, 0)");
	if (X(INFINITY) != X(sw::universal::SpecificValue::infpos) || X(-INFINITY) != X(sw::universal::SpecificValue::infneg)) fail("infinities map to the end tiles");
	if (!X(std::nan("")).isnar()) fail("NaN converts to NaR");
	if (!X(0.0).iszero() || !X(-0.0).iszero()) fail("zero converts to the exact zero tile");
	for (int k = -300; k <= 300; ++k) if (X(k) != X(double(k))) { fail("integer " + std::to_string(k) + " converts differently from its double"); break; }
	return fails;
}

// 2^s at every scale, and a step past each end of the range.  The scale comes through a
// volatile, so the compiler sees a runtime argument, as at a call site (#2342).
volatile int encode_scale_sink = 0;
template<unsigned nbits, unsigned rs, unsigned es>
int VerifyEncodeScales(bool report) {
	using X = sw::universal::bpoxel<nbits, rs, es>;
	using P = sw::universal::bposit<nbits - 1, rs, es>;
	int fails = 0;
	auto fail = [&](int s, double sign, const char* what) { ++fails; if (report && fails <= 6) std::cerr << "FAIL " << sw::universal::type_tag(X{}) << ": 2^" << s << (sign < 0 ? " negative" : "") << ' ' << what << '\n'; };
	for (int s0 = X::minscale - 3; s0 <= X::maxscale + 3; ++s0) {
		encode_scale_sink = s0;
		const int s = encode_scale_sink;
		for (const double sign : { 1.0, -1.0 }) {
			const double v = sign * std::ldexp(1.0, s);
			const X a{v};
			if (s > X::maxscale) {
				if (a != X(sign > 0 ? sw::universal::SpecificValue::infpos : sw::universal::SpecificValue::infneg)) fail(s, sign, "past maxpos is not the end tile");
				continue;
			}
			const P p(v);
			if (double(p) == v) {
				if (a != X{p} || !a.isexact()) fail(s, sign, "is not the exact tile of its bposit");
			}
			else if (a.isexact() || !(a.template lower<double>() < v && v < a.template upper<double>())) {
				fail(s, sign, "is not a bposit value, and not strictly inside an open tile");
			}
		}
	}
	return fails;
}

// bposit <-> bpoxel: every bposit is the exact tile at its value, and back
template<unsigned nbits, unsigned rs, unsigned es>
int VerifyInterop(bool report) {
	using X = sw::universal::bpoxel<nbits, rs, es, std::uint16_t>;
	using P = sw::universal::bposit<nbits - 1, rs, es, std::uint16_t>;
	int fails = 0;
	const unsigned N = 1u << (nbits - 1);
	for (unsigned i = 0; i < N; ++i) {
		P p; p.setbits(i);
		const X x(p);
		const P back = P(x);
		const bool ok = p.isnar() ? (x.isnar() && back.isnar())
		                          : (x.isexact() && back.raw() == p.raw() && x.template lower<double>() == double(p));
		if (!ok) { ++fails; if (report && fails < 10) std::cerr << "FAIL " << sw::universal::type_tag(X{}) << ": bposit pattern " << i << " does not round-trip\n"; }
	}
	return fails;
}

}  // anonymous namespace

// Regression testing guards: typically set by the cmake configuration, but MANUAL_TESTING is an override
#define MANUAL_TESTING 0
// REGRESSION_LEVEL_OVERRIDE is set by the cmake file to drive a specific regression intensity
// It is the responsibility of the regression test to organize the tests in a quartile progression.
//#undef REGRESSION_LEVEL_OVERRIDE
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
	std::string test_suite  = "bpoxel encoding and conversion";
	std::string test_tag    = "conversion";
	bool reportTestCases    = true;
	int nrOfFailedTestCases = 0;
	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING
	nrOfFailedTestCases += ReportTestResult((VerifyConversion<9, 2, 2>(true)), "bpoxel<9,2,2>", test_tag);
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures
#else
#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<8, 2, 0>(reportTestCases)),   "bpoxel<8,2,0>",  "tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<9, 4, 0>(reportTestCases)),   "bpoxel<9,4,0>",  "tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<9, 2, 2>(reportTestCases)),   "bpoxel<9,2,2>",  "tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<10, 3, 1>(reportTestCases)),  "bpoxel<10,3,1>", "tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<16, 6, 5>(reportTestCases)),  "bpoxel<16,6,5>", "tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<17, 4, 2>(reportTestCases)),  "bpoxel<17,4,2>", "tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTileWidth<9, 2, 2>(reportTestCases)),  "bpoxel<9,2,2>",  "relative tile width <= 2^-fbitsmin");
	nrOfFailedTestCases += ReportTestResult((VerifyTileWidth<10, 3, 1>(reportTestCases)), "bpoxel<10,3,1>", "relative tile width <= 2^-fbitsmin");
	nrOfFailedTestCases += ReportTestResult((VerifyTileWidth<17, 6, 5>(reportTestCases)), "bpoxel17",       "relative tile width <= 2^-fbitsmin");
	nrOfFailedTestCases += ReportTestResult((VerifyTileWidth<17, 4, 2>(reportTestCases)), "bpoxel<17,4,2>", "relative tile width <= 2^-fbitsmin");
	nrOfFailedTestCases += ReportTestResult((VerifyConversion<8, 2, 0>(reportTestCases)),  "bpoxel<8,2,0>",  test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyConversion<9, 4, 0>(reportTestCases)),  "bpoxel<9,4,0>",  test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyConversion<9, 2, 2>(reportTestCases)),  "bpoxel<9,2,2>",  test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyConversion<10, 3, 1>(reportTestCases)), "bpoxel<10,3,1>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyConversion<17, 6, 5>(reportTestCases)), "bpoxel17",       test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyEncodeScales<17, 6, 5>(reportTestCases)), "bpoxel17",       "2^s at every scale");
	nrOfFailedTestCases += ReportTestResult((VerifyEncodeScales<33, 6, 5>(reportTestCases)), "bpoxel33",       "2^s at every scale");
	nrOfFailedTestCases += ReportTestResult((VerifyEncodeScales<33, 4, 2>(reportTestCases)), "bpoxel<33,4,2>", "2^s at every scale");
	nrOfFailedTestCases += ReportTestResult((VerifyInterop<9, 2, 2>(reportTestCases)),   "bpoxel<9,2,2>",  "bposit round trip");
	nrOfFailedTestCases += ReportTestResult((VerifyInterop<17, 6, 5>(reportTestCases)),  "bpoxel17",       "bposit round trip");
#endif
#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult((VerifyConversion<17, 4, 2>(reportTestCases)), "bpoxel<17,4,2>", test_tag);
	nrOfFailedTestCases += ReportTestResult((VerifyInterop<17, 4, 2>(reportTestCases)),  "bpoxel<17,4,2>", "bposit round trip");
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
