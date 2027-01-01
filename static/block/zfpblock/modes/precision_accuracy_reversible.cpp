// precision_accuracy_reversible.cpp: ZFP's fixed-precision, fixed-accuracy and reversible modes keep their promises
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// #2097:
//   - the bit-plane coder skipped planes k >= maxprec, so it coded the BOTTOM maxprec planes: a fixed
//     precision below full dropped every significant bit. It codes the top maxprec planes, as ZFP does.
//   - fixed_accuracy ignored its tolerance; each block now codes emax - floor(log2(tol)) + 2 (Dim + 1)
//     planes, ZFP's rule, which keeps every error within the tolerance.
//   - reversible was the lossy pipeline at full precision: 0.1f came back as 0.099999994. A block the
//     pipeline does not reproduce bit for bit is stored raw.
// #2363: reversible mode has its own pipeline, ZFP's reversible algorithm: block-float or the bit
//   patterns as monotone integers, Lorenzo lifting, the planes down to the lowest set bit. It is exact
//   by construction, and smooth fields compress: before, no 3D float block of one came out below raw.
//   - the non-rate modes were padded to their worst case (137 bits for 4 floats); only a fixed rate pads.
// The references are the input itself: a bound on the error for precision and accuracy, equality of the
// bit patterns for reversible.
#include <universal/utility/directives.hpp>
#define ZFPBLOCK_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/zfpblock/zfpblock.hpp>
#include <universal/verification/test_suite.hpp>

#include <bit>
#include <climits>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <string>

namespace {

// a random block whose values span `spread` binades around 2^centre
template<typename Real, size_t N>
void random_block(std::mt19937_64& rng, Real* x, int centre, int spread) {
	std::uniform_real_distribution<double> m(-1.0, 1.0);
	for (size_t i = 0; i < N; ++i) x[i] = static_cast<Real>(std::ldexp(m(rng), centre - static_cast<int>(rng() % static_cast<unsigned>(spread + 1))));
}

// the exponent ZFP gives the block: frexp's exponent of the largest magnitude
template<typename Real, size_t N>
int block_exponent(const Real* x) {
	int emax = std::numeric_limits<int>::min();
	for (size_t i = 0; i < N; ++i) {
		if (x[i] == Real(0)) continue;
		int e = 0;
		(void)std::frexp(x[i], &e);
		if (e > emax) emax = e;
	}
	return emax;
}

// fixed precision p: every error is within 2^(emax - p + 2 (Dim + 1)), the bound ZFP's accuracy rule
// inverts; and more planes never cost fewer bits
template<typename Real, unsigned Dim>
int VerifyFixedPrecision(unsigned samples, bool reportTestCases) {
	using namespace sw::universal;
	constexpr size_t N = zfp_block_size<Dim>::value;
	constexpr unsigned full = zfp_type_traits<Real>::precision_bits;
	int fails = 0;
	std::mt19937_64 rng(2097);
	for (unsigned k = 0; k < samples; ++k) {
		Real x[N], y[N];
		random_block<Real, N>(rng, x, static_cast<int>(rng() % 40) - 20, 6);
		const int emax = block_exponent<Real, N>(x);
		size_t previous = 0;
		for (unsigned p : { 8u, 16u, full / 2u + 4u, full }) {
			zfpblock<Real, Dim> b;
			const size_t bits = b.compress_fixed_precision(x, p);
			b.decompress(y);
			double err = 0;
			for (size_t i = 0; i < N; ++i) err = std::isfinite(y[i]) ? std::fmax(err, std::fabs(double(y[i]) - double(x[i]))) : std::numeric_limits<double>::infinity();   // a NaN fails
			const double bound = std::ldexp(1.0, emax - static_cast<int>(p) + 2 * static_cast<int>(Dim + 1));
			if (err > bound || bits < previous) {
				if (reportTestCases && fails < 5) std::cerr << "FAIL: fixed precision " << p << " (Dim " << Dim << "): error " << err << " > " << bound << " or " << bits << " bits < " << previous << '\n';
				++fails;
			}
			previous = bits;
		}
	}
	return fails;
}

// fixed-precision parameters outside [0, precision_bits] (#2359): the double was cast to unsigned,
// which is undefined for -1, NaN and 1e10 (UBSan's float-cast-overflow reports it). They clamp: -1,
// NaN and 0 code the header only, like precision 0, and precision_bits + 1, 1e10 and inf code every
// plane, like precision_bits. Each is compared with the in-range precision it clamps to, bit for bit.
template<typename Real, unsigned Dim>
int VerifyPrecisionParameters(bool reportTestCases) {
	using namespace sw::universal;
	using UInt = typename zfp_type_traits<Real>::UInt;
	constexpr size_t N = zfp_block_size<Dim>::value;
	constexpr unsigned full = zfp_type_traits<Real>::precision_bits;
	int fails = 0;
	Real x[N];
	for (size_t i = 0; i < N; ++i) x[i] = Real(std::sin(0.3 * static_cast<double>(i)) + 1.5);
	auto same = [&](double param, unsigned clampedTo, const char* what) {
		zfpblock<Real, Dim> got, want;
		const size_t gbits = got.compress(x, zfp_mode::fixed_precision, param);
		const size_t wbits = want.compress_fixed_precision(x, clampedTo);
		Real g[N], w[N];
		got.decompress(g);
		want.decompress(w);
		bool ok = (gbits == wbits);
		for (size_t i = 0; i < N; ++i) ok = ok && std::bit_cast<UInt>(g[i]) == std::bit_cast<UInt>(w[i]);
		if (clampedTo == 0) for (size_t i = 0; i < N; ++i) ok = ok && g[i] == Real(0);   // header only: zero
		if (!ok) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: fixed precision " << what << " (Dim " << Dim << "): " << gbits << " bits, expected " << wbits << " as precision " << clampedTo << '\n';
		}
	};
	same(-1.0, 0, "-1");
	same(std::numeric_limits<double>::quiet_NaN(), 0, "NaN");
	same(0.0, 0, "0");
	same(0.5, 0, "0.5");
	same(static_cast<double>(full + 1u), full, "precision_bits + 1");
	same(1e10, full, "1e10");
	same(std::numeric_limits<double>::infinity(), full, "inf");
	same(-std::numeric_limits<double>::infinity(), 0, "-inf");
	same(12.75, 12, "12.75");
	return fails;
}

// fixed accuracy: every error within the tolerance, and a looser tolerance costs strictly fewer bits
// (the values sit above every tolerance, so each one codes a different number of planes; ignoring the
// tolerance coded every plane, with the same size for all three)
template<typename Real, unsigned Dim>
int VerifyFixedAccuracy(unsigned samples, bool reportTestCases) {
	using namespace sw::universal;
	constexpr size_t N = zfp_block_size<Dim>::value;
	int fails = 0;
	std::mt19937_64 rng(2098);
	for (unsigned k = 0; k < samples; ++k) {
		Real x[N], y[N];
		random_block<Real, N>(rng, x, 2 + static_cast<int>(rng() % 8), 1);   // |x| in [2^0, 2^10)
		size_t previous = 0;
		// float's 24 bits hold |x| < 2^10 to about 1e-4: its tolerances stop at 1e-3
		const double tols[3] = { 1e-1, std::is_same_v<Real, float> ? 1e-2 : 1e-3, std::is_same_v<Real, float> ? 1e-3 : 1e-5 };
		for (double tol : tols) {
			zfpblock<Real, Dim> b;
			const size_t bits = b.compress_fixed_accuracy(x, tol);
			b.decompress(y);
			double err = 0;
			for (size_t i = 0; i < N; ++i) err = std::isfinite(y[i]) ? std::fmax(err, std::fabs(double(y[i]) - double(x[i]))) : std::numeric_limits<double>::infinity();   // a NaN fails
			// a value below the tolerance may round to zero: still within it
			if (err > tol || bits <= previous) {
				if (reportTestCases && fails < 5) std::cerr << "FAIL: fixed accuracy " << tol << " (Dim " << Dim << "): error " << err << ", " << bits << " bits\n";
				++fails;
			}
			previous = bits;
		}
	}
	return fails;
}

// reversible: every block comes back bit for bit, -0, subnormals, a wide exponent spread and NaN payloads
// included
template<typename Real, unsigned Dim>
int VerifyReversible(unsigned samples, bool reportTestCases) {
	using namespace sw::universal;
	using UInt = typename zfp_type_traits<Real>::UInt;
	constexpr size_t N = zfp_block_size<Dim>::value;
	int fails = 0;
	std::mt19937_64 rng(2099);
	for (unsigned k = 0; k < samples; ++k) {
		Real x[N], y[N];
		switch (k % 4) {
		case 0: random_block<Real, N>(rng, x, 0, 2); break;                                                       // smooth
		case 1: random_block<Real, N>(rng, x, 0, 60); break;                                                      // wide spread
		case 2: for (size_t i = 0; i < N; ++i) x[i] = static_cast<Real>(0.1 * double(i + 1)); break;              // non-dyadic
		default:                                                                                                  // arbitrary bit patterns
			for (size_t i = 0; i < N; ++i) x[i] = std::bit_cast<Real>(static_cast<UInt>(rng()));
			x[0] = -Real(0);
			break;
		}
		zfpblock<Real, Dim> b;
		b.compress_reversible(x);
		b.decompress(y);
		for (size_t i = 0; i < N; ++i) {
			if (std::bit_cast<UInt>(y[i]) != std::bit_cast<UInt>(x[i])) {
				if (reportTestCases && fails < 5) std::cerr << "FAIL: reversible (Dim " << Dim << ", case " << k % 4 << ") value " << i << ": " << x[i] << " -> " << y[i] << '\n';
				++fails;
				break;
			}
		}
	}
	return fails;
}

// the reversible pipeline's integer steps (#2363): Lorenzo lifting inverts exactly, exhaustively on
// [-8, 7]^4 and at random over the full range, with wraparound; rev_monotone is an involution that
// orders the bit patterns of finite values as the values (-0 just below +0)
template<typename Real>
int VerifyReversibleSteps(bool reportTestCases) {
	using namespace sw::universal;
	using UInt = typename zfp_type_traits<Real>::UInt;
	using Int = typename zfp_type_traits<Real>::Int;
	int fails = 0;
	auto lift_ok = [](UInt a, UInt b, UInt c, UInt d) {
		UInt p[4] = { a, b, c, d };
		rev_fwd_lift(p, 1);
		rev_inv_lift(p, 1);
		return p[0] == a && p[1] == b && p[2] == c && p[3] == d;
	};
	for (int a = -8; a < 8; ++a) for (int b = -8; b < 8; ++b) for (int c = -8; c < 8; ++c) for (int d = -8; d < 8; ++d)
		if (!lift_ok(UInt(Int(a)), UInt(Int(b)), UInt(Int(c)), UInt(Int(d)))) ++fails;
	{   // a transform that is not just the identity: the third difference of 0, 1, 8, 27 is 6
		UInt p[4] = { 0, 1, 8, 27 };
		rev_fwd_lift(p, 1);
		if (!(p[0] == 0 && p[1] == 1 && p[2] == 6 && p[3] == 6)) ++fails;
	}
	std::mt19937_64 rng(2363);
	for (int t = 0; t < 100000; ++t) if (!lift_ok(UInt(rng()), UInt(rng()), UInt(rng()), UInt(rng()))) ++fails;
	for (int t = 0; t < 100000; ++t) {
		const UInt u = UInt(rng());
		if (rev_monotone(rev_monotone(u)) != u) ++fails;
		Real x = std::bit_cast<Real>(u), y = std::bit_cast<Real>(UInt(rng()));
		if (!(x == x) || !(y == y) || x == y) continue;   // NaN, or equal values (+-0)
		const bool less = static_cast<Int>(rev_monotone(std::bit_cast<UInt>(x))) < static_cast<Int>(rev_monotone(std::bit_cast<UInt>(y)));
		if (less != (x < y)) {
			if (reportTestCases && fails < 5) std::cerr << "FAIL: rev_monotone orders " << x << " and " << y << " wrongly\n";
			++fails;
		}
	}
	if (!(static_cast<Int>(rev_monotone(std::bit_cast<UInt>(-Real(0)))) < static_cast<Int>(rev_monotone(std::bit_cast<UInt>(Real(0)))))) ++fails;
	if (fails && reportTestCases) std::cerr << "FAIL: reversible integer steps: " << fails << '\n';
	return fails;
}

// reversible mode compresses smooth 3D fields losslessly (#2363): every 4x4x4 block of a 16^3 sample
// comes out below the raw size and bit for bit, and the field's ratio is at least about 85% of the
// one measured when this was written. Before, the lossy pipeline did not reproduce such blocks and
// stored every one of them raw (ratio 0.996 or below).
template<typename Real>
int VerifyReversibleCompresses(bool reportTestCases) {
	using namespace sw::universal;
	using UInt = typename zfp_type_traits<Real>::UInt;
	constexpr bool isFloat = sizeof(Real) == 4;
	struct Field { const char* name; double (*f)(double, double, double); double minRatio; };
	const Field fields[] = {
		{ "sin(0.1x) cos(0.1y) cos(0.1z)", [](double x, double y, double z) { return std::sin(0.1 * x) * std::cos(0.1 * y) * std::cos(0.1 * z); }, isFloat ? 1.5 : 1.25 },
		{ "1 + 0.1 sin cos cos",           [](double x, double y, double z) { return 1.0 + 0.1 * std::sin(0.1 * x) * std::cos(0.1 * y) * std::cos(0.1 * z); }, isFloat ? 2.1 : 1.45 },
		{ "300 + 5 sin(0.05x + 0.03y) + 0.01z", [](double x, double y, double z) { return 300.0 + 5.0 * std::sin(0.05 * x + 0.03 * y) + 0.01 * z; }, isFloat ? 2.4 : 4.3 },
		{ "exp(-0.01 r^2)",                [](double x, double y, double z) { return std::exp(-0.01 * ((x - 8) * (x - 8) + (y - 8) * (y - 8) + (z - 8) * (z - 8))); }, isFloat ? 1.45 : 1.15 },
	};
	constexpr size_t raw = 64u * CHAR_BIT * sizeof(Real);   // the uncompressed bits of a block
	int fails = 0;
	for (const Field& fd : fields) {
		size_t total = 0, n = 0;
		bool allBelow = true, exact = true;
		for (int bz = 0; bz < 4; ++bz) for (int by = 0; by < 4; ++by) for (int bx = 0; bx < 4; ++bx) {
			Real x[64], y[64];
			for (int k = 0; k < 4; ++k) for (int j = 0; j < 4; ++j) for (int i = 0; i < 4; ++i)
				x[i + 4 * j + 16 * k] = Real(fd.f(4 * bx + i, 4 * by + j, 4 * bz + k));
			zfpblock<Real, 3> b;
			const size_t bits = b.compress_reversible(x);
			b.decompress(y);
			total += bits;
			++n;
			allBelow = allBelow && bits < raw;
			for (int i = 0; i < 64; ++i) exact = exact && std::bit_cast<UInt>(y[i]) == std::bit_cast<UInt>(x[i]);
		}
		const double ratio = double(n * raw) / double(total);
		if (!allBelow || !exact || !(ratio >= fd.minRatio)) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: reversible " << (isFloat ? "float" : "double") << " 3D " << fd.name << ": ratio " << ratio << " (want >= " << fd.minRatio << ")" << (allBelow ? "" : ", a block not below raw") << (exact ? "" : ", not bit-exact") << '\n';
		}
	}
	return fails;
}

// the reversible path in 1D and 2D (#2371): a block whose block-float cast reproduces every value
// takes path 1, the block-float one, and a block it does not (values 2^40 apart for float, 2^80 for
// double, lose their low bits in the cast to 30- and 62-bit integers) takes path 2, the bit patterns; both come back bit for bit. The path is the stream's
// first two bits. Only the 3D ratio test above noticed path 1 switched off.
template<typename Real, unsigned Dim>
int VerifyReversiblePaths(bool reportTestCases) {
	using namespace sw::universal;
	using UInt = typename zfp_type_traits<Real>::UInt;
	constexpr size_t N = (Dim == 1) ? 4u : 16u;
	int fails = 0;
	auto run = [&](const Real (&x)[N], unsigned expectedPath, const char* what) {
		zfpblock<Real, Dim> b;
		b.compress_reversible(x);
		Real y[N];
		b.decompress(y);
		const unsigned path = b.data()[0] & 3u;
		bool exact = true;
		for (size_t i = 0; i < N; ++i) exact = exact && std::bit_cast<UInt>(y[i]) == std::bit_cast<UInt>(x[i]);
		if (path != expectedPath || !exact) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: reversible Dim " << Dim << ' ' << what << ": path " << path << " (want " << expectedPath << ")" << (exact ? "" : ", not bit-exact") << '\n';
		}
	};
	Real smooth[N], wide[N];
	for (size_t i = 0; i < N; ++i) {
		smooth[i] = Real(300.0 + 5.0 * std::sin(0.05 * static_cast<double>(i)));
		wide[i] = (i % 2 == 0) ? Real(1.0) + Real(std::ldexp(1.0, -20)) : Real(std::ldexp(1.0, sizeof(Real) == 4 ? 40 : 80));
	}
	run(smooth, 1u, "a smooth block");
	run(wide, 2u, "values far apart");
	return fails;
}

// a block with inf or NaN goes through the reversible pipeline, as the user decided on #2363: its bit
// patterns are integers like any other, so a smooth block with one NaN compresses, and the NaN's
// payload comes back. Before, such a block was stored raw.
template<typename Real, unsigned Dim>
int VerifyReversibleSpecials(bool reportTestCases) {
	using namespace sw::universal;
	using UInt = typename zfp_type_traits<Real>::UInt;
	constexpr size_t N = zfp_block_size<Dim>::value;
	int fails = 0;
	Real x[N], y[N];
	for (size_t i = 0; i < N; ++i) x[i] = Real(1.5) + Real(i) / Real(64);
	x[1] = std::bit_cast<Real>(std::bit_cast<UInt>(std::numeric_limits<Real>::quiet_NaN()) | UInt(5));   // a payload
	x[N - 1] = -std::numeric_limits<Real>::infinity();
	zfpblock<Real, Dim> b;
	const size_t bits = b.compress_reversible(x);
	b.decompress(y);
	bool exact = true;
	for (size_t i = 0; i < N; ++i) exact = exact && std::bit_cast<UInt>(y[i]) == std::bit_cast<UInt>(x[i]);
	if (!exact || !(bits < N * CHAR_BIT * sizeof(Real))) {
		++fails;
		if (reportTestCases) std::cerr << "FAIL: reversible specials (Dim " << Dim << "): " << bits << " bits" << (exact ? "" : ", not bit-exact") << '\n';
	}
	return fails;
}

// fixed accuracy with a wide exponent spread: a value below the block's quantum rounds to zero in the
// transform, so the block is stored raw to keep the tolerance (CodeRabbit on #2099)
template<typename Real>
int VerifyAccuracyWideSpread(bool reportTestCases) {
	using namespace sw::universal;
	const Real x[4] = { Real(1), std::ldexp(Real(1), -40), Real(0), -std::ldexp(Real(3), -42) };
	const double tol = std::ldexp(1.0, -45);
	Real y[4];
	zfpblock<Real, 1> b;
	b.compress_fixed_accuracy(x, tol);
	b.decompress(y);
	for (int i = 0; i < 4; ++i) {
		const double d = double(y[i]) - double(x[i]);
		if (!(std::fabs(d) <= tol)) {
			if (reportTestCases) std::cerr << "FAIL: fixed accuracy 2^-45, value " << i << ": " << y[i] << " for " << x[i] << '\n';
			return 1;
		}
	}
	return 0;
}

// only a fixed rate pads: a non-rate block of 4 floats at 16 planes is smaller than the raw 137 bits
int VerifyNoPadding(bool reportTestCases) {
	using namespace sw::universal;
	const float x[4] = { 1.0f, 2.0f, 3.0f, 4.0f };
	zfpblock<float, 1> p, a;
	const size_t pb = p.compress_fixed_precision(x, 16);
	const size_t ab = a.compress_fixed_accuracy(x, 1e-2);
	const bool ok = pb < 137 && ab < 137;
	if (!ok && reportTestCases) std::cerr << "FAIL: non-rate modes are padded: " << pb << " / " << ab << " bits\n";
	return ok ? 0 : 1;
}

}  // namespace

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

	std::string test_suite  = "zfpblock fixed-precision, fixed-accuracy and reversible modes";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	float x[4] = { 0.1f, 0.2f, 0.3f, 0.4f }, y[4];
	zfpblock<float, 1> b;
	b.compress_reversible(x);
	b.decompress(y);
	std::cout << "reversible 0.1f -> " << y[0] << '\n';
	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore errors

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult((VerifyFixedPrecision<float, 1>(200, reportTestCases)),  "float 1D",  "fixed precision");
	nrOfFailedTestCases += ReportTestResult((VerifyFixedPrecision<float, 2>(100, reportTestCases)),  "float 2D",  "fixed precision");
	nrOfFailedTestCases += ReportTestResult((VerifyFixedPrecision<double, 3>(50, reportTestCases)),  "double 3D", "fixed precision");
	nrOfFailedTestCases += ReportTestResult((VerifyFixedAccuracy<float, 1>(200, reportTestCases)),   "float 1D",  "fixed accuracy");
	nrOfFailedTestCases += ReportTestResult((VerifyFixedAccuracy<float, 3>(50, reportTestCases)),    "float 3D",  "fixed accuracy");
	nrOfFailedTestCases += ReportTestResult((VerifyFixedAccuracy<double, 2>(100, reportTestCases)),  "double 2D", "fixed accuracy");
	nrOfFailedTestCases += ReportTestResult((VerifyReversible<float, 1>(400, reportTestCases)),      "float 1D",  "reversible");
	nrOfFailedTestCases += ReportTestResult((VerifyReversible<float, 3>(100, reportTestCases)),      "float 3D",  "reversible");
	nrOfFailedTestCases += ReportTestResult((VerifyReversible<double, 2>(200, reportTestCases)),     "double 2D", "reversible");
	nrOfFailedTestCases += ReportTestResult(VerifyReversibleSteps<float>(reportTestCases),            "float",     "reversible lifting and bit order");
	nrOfFailedTestCases += ReportTestResult(VerifyReversibleSteps<double>(reportTestCases),           "double",    "reversible lifting and bit order");
	nrOfFailedTestCases += ReportTestResult(VerifyReversibleCompresses<float>(reportTestCases),       "float 3D",  "reversible compresses smooth fields");
	nrOfFailedTestCases += ReportTestResult(VerifyReversibleCompresses<double>(reportTestCases),      "double 3D", "reversible compresses smooth fields");
	nrOfFailedTestCases += ReportTestResult((VerifyReversibleSpecials<float, 2>(reportTestCases)),   "float 2D",  "reversible inf and NaN");
	nrOfFailedTestCases += ReportTestResult((VerifyReversiblePaths<float, 1>(reportTestCases)),      "float 1D",  "reversible block-float and pattern paths");
	nrOfFailedTestCases += ReportTestResult((VerifyReversiblePaths<double, 1>(reportTestCases)),     "double 1D", "reversible block-float and pattern paths");
	nrOfFailedTestCases += ReportTestResult((VerifyReversiblePaths<float, 2>(reportTestCases)),      "float 2D",  "reversible block-float and pattern paths");
	nrOfFailedTestCases += ReportTestResult((VerifyReversiblePaths<double, 2>(reportTestCases)),     "double 2D", "reversible block-float and pattern paths");
	nrOfFailedTestCases += ReportTestResult((VerifyReversibleSpecials<double, 3>(reportTestCases)),  "double 3D", "reversible inf and NaN");
	nrOfFailedTestCases += ReportTestResult(VerifyNoPadding(reportTestCases),                        "float 1D",  "non-rate size");
	nrOfFailedTestCases += ReportTestResult((VerifyPrecisionParameters<float, 1>(reportTestCases)),  "float 1D",  "precision parameter clamp");
	nrOfFailedTestCases += ReportTestResult((VerifyPrecisionParameters<double, 2>(reportTestCases)), "double 2D", "precision parameter clamp");
	nrOfFailedTestCases += ReportTestResult((VerifyPrecisionParameters<float, 3>(reportTestCases)),  "float 3D",  "precision parameter clamp");
	nrOfFailedTestCases += ReportTestResult(VerifyAccuracyWideSpread<float>(reportTestCases),         "float 1D",  "accuracy, wide spread");
	nrOfFailedTestCases += ReportTestResult(VerifyAccuracyWideSpread<double>(reportTestCases),        "double 1D", "accuracy, wide spread");
#endif

#if REGRESSION_LEVEL_2
	nrOfFailedTestCases += ReportTestResult((VerifyFixedPrecision<double, 1>(2000, reportTestCases)), "double 1D", "fixed precision");
	nrOfFailedTestCases += ReportTestResult((VerifyFixedAccuracy<double, 3>(500, reportTestCases)),   "double 3D", "fixed accuracy");
	nrOfFailedTestCases += ReportTestResult((VerifyReversible<double, 3>(500, reportTestCases)),      "double 3D", "reversible");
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
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught unexpected universal arithmetic exception : " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught unexpected universal internal exception: " << err.what() << std::endl;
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
