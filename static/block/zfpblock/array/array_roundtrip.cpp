// roundtrip.cpp: compression quality tests for zfparray (ZFP compressed array container)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>

#define ZFPBLOCK_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/zfpblock/zfpblock.hpp>
#include <universal/verification/test_suite.hpp>

#include <algorithm>
#include <bit>
#include <cstdint>
#include <limits>
#include <cmath>
#include <random>
#include <stdexcept>
#include <vector>

// compute RMSE between two arrays
template<typename Real>
double compute_rmse(const Real* a, const Real* b, size_t n) {
	double sum_sq = 0.0;
	for (size_t i = 0; i < n; ++i) {
		double diff = static_cast<double>(a[i]) - static_cast<double>(b[i]);
		sum_sq += diff * diff;
	}
	return std::sqrt(sum_sq / static_cast<double>(n));
}

// a portable value in [-1, 1): std::normal_distribution and std::uniform_real_distribution differ
// between standard libraries, the engine does not
inline double unit(std::mt19937& g) { return (static_cast<double>(g() % 2000001u) - 1000000.0) / 1000000.0; }

// the larger of m and d, where a NaN or inf d is an infinite error: std::max(m, NaN) kept m
inline void track(double& m, double d) { m = std::isfinite(d) ? std::max(m, d) : std::numeric_limits<double>::infinity(); }

// A block that crosses the array's edge is padded as LLNL ZFP pads it (#2359). Zeros made a step that
// the transform spends its bits on: {100, 101, 102} at rate 8 decoded as 102 106 94, and over 2000
// blocks of base + i * slope the three valid values of a partial block erred 13x (rate 6) and 20x
// (rate 8) as much as the same values in a full block. ZFP's pad gives 1.0x and 2.4x: no pad keeps a
// ramp, which a full block codes exactly, so the bound is 4x.
int VerifyPartialBlockPadding(bool reportTestCases) {
	using namespace sw::universal;
	int fails = 0;
	{
		const float src[3] = { 100.0f, 101.0f, 102.0f };
		float dst[3];
		zfparray1f a(3, 8.0, src);
		a.decompress(dst);
		double e = 0.0;
		for (int i = 0; i < 3; ++i) track(e, std::fabs(double(dst[i]) - double(src[i])));
		if (!(e <= 2.0)) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: {100, 101, 102} at rate 8: " << dst[0] << ' ' << dst[1] << ' ' << dst[2] << '\n';
		}
	}
	for (double rate : { 6.0, 8.0 }) {
		std::mt19937 g(7);
		double partial = 0.0, full = 0.0;
		const int T = 2000;
		for (int t = 0; t < T; ++t) {
			float v[4];
			const double base = 100.0 * unit(g), slope = unit(g);
			for (int i = 0; i < 4; ++i) v[i] = float(base + i * slope);
			zfparray1f p(3, rate, v), f(4, rate, v);
			for (size_t i = 0; i < 3; ++i) {
				partial += std::fabs(double(p(i)) - double(v[i]));
				full    += std::fabs(double(f(i)) - double(v[i]));
			}
		}
		if (!(partial <= 4.0 * full) || !std::isfinite(full)) {   // a NaN sum fails too
			++fails;
			if (reportTestCases) std::cerr << "FAIL: rate " << rate << " partial block error " << partial / (3 * T) << " vs full block " << full / (3 * T) << '\n';
		}
	}
	// 2D and 3D pad along y and z as well: a field that ends mid-block is as accurate as its full blocks
	{
		const size_t nx = 13, ny = 10, nz = 6;
		std::vector<float> src(nx * ny * nz), dst(src.size());
		for (size_t k = 0; k < nz; ++k) for (size_t j = 0; j < ny; ++j) for (size_t i = 0; i < nx; ++i)
			src[i + nx * (j + ny * k)] = float(100.0 + std::sin(0.2 * double(i) + 0.15 * double(j)) * std::cos(0.1 * double(k)));
		zfparray3f a(nx, ny, nz, 8.0, src.data());
		a.decompress(dst.data());
		double edge = 0.0, inner = 0.0;
		for (size_t k = 0; k < nz; ++k) for (size_t j = 0; j < ny; ++j) for (size_t i = 0; i < nx; ++i) {
			const double d = std::fabs(double(dst[i + nx * (j + ny * k)]) - double(src[i + nx * (j + ny * k)]));
			if (i >= 12 || j >= 8 || k >= 4) track(edge, d); else track(inner, d);
		}
		if (!(edge <= 4.0 * inner) || !std::isfinite(inner)) {
			++fails;
			if (reportTestCases) std::cerr << "FAIL: 3D 13x10x6 at rate 8: edge blocks err " << edge << ", full blocks " << inner << '\n';
		}
	}
	return fails;
}

// zfparray<Real, 2> and <Real, 3> tile the field in 4x4 and 4x4x4 blocks, as ZFP does (#2359): the
// array decodes bit for bit as the same tiles compressed one by one through zfpblock at the same rate.
// They were runs of 16 or 64 consecutive values, which for sin(0.3i)cos(0.3j) at rate 4 erred by
// 0.293 against the tiles' 0.028.
template<typename Real, unsigned Dim>
int VerifyTiles(size_t nx, size_t ny, size_t nz, double rate, bool reportTestCases) {
	using namespace sw::universal;
	using UInt = typename zfp_type_traits<Real>::UInt;
	constexpr size_t B = zfp_block_size<Dim>::value;
	std::vector<Real> src(nx * ny * nz), dst(src.size()), ref(src.size());
	for (size_t k = 0; k < nz; ++k) for (size_t j = 0; j < ny; ++j) for (size_t i = 0; i < nx; ++i)
		src[i + nx * (j + ny * k)] = Real(std::sin(0.3 * double(i)) * std::cos(0.3 * double(j)) * (1.0 + 0.25 * double(k)));
	zfparray<Real, Dim>* a = nullptr;
	if constexpr (Dim == 2) a = new zfparray<Real, 2>(nx, ny, rate, src.data());
	else a = new zfparray<Real, 3>(nx, ny, nz, rate, src.data());
	a->decompress(dst.data());
	for (size_t bk = 0; bk < nz; bk += 4) for (size_t bj = 0; bj < ny; bj += 4) for (size_t bi = 0; bi < nx; bi += 4) {
		Real blk[B], out[B];
		for (size_t z = 0; z < (Dim == 3 ? 4u : 1u); ++z) for (size_t y = 0; y < 4; ++y) for (size_t x = 0; x < 4; ++x)
			blk[x + 4 * y + 16 * z] = src[(bi + x) + nx * ((bj + y) + ny * (bk + z))];
		zfpblock<Real, Dim> zb;
		zb.compress_fixed_rate(blk, rate);
		zb.decompress(out);
		for (size_t z = 0; z < (Dim == 3 ? 4u : 1u); ++z) for (size_t y = 0; y < 4; ++y) for (size_t x = 0; x < 4; ++x)
			ref[(bi + x) + nx * ((bj + y) + ny * (bk + z))] = out[x + 4 * y + 16 * z];
	}
	int fails = 0;
	for (size_t q = 0; q < src.size(); ++q) {
		if (std::bit_cast<UInt>(dst[q]) != std::bit_cast<UInt>(ref[q])) {
			if (reportTestCases && fails < 3) std::cerr << "FAIL: zfparray<" << Dim << "> element " << q << ": " << dst[q] << " vs tile " << ref[q] << '\n';
			++fails;
		}
	}
	// the accessors read the same values: (i, j[, k]) and the flat index i + nx (j + ny k)
	for (size_t k = 0; k < nz; ++k) for (size_t j = 0; j < ny; ++j) for (size_t i = 0; i < nx; i += 3) {
		const size_t q = i + nx * (j + ny * k);
		Real v{};
		if constexpr (Dim == 2) v = (*a)(i, j); else v = (*a)(i, j, k);
		if (std::bit_cast<UInt>(v) != std::bit_cast<UInt>(ref[q]) || std::bit_cast<UInt>((*a)(q)) != std::bit_cast<UInt>(ref[q])) {
			if (reportTestCases && fails < 3) std::cerr << "FAIL: zfparray<" << Dim << "> accessor at " << i << ',' << j << ',' << k << '\n';
			++fails;
		}
	}
	delete a;
	return fails;
}

// (i, j[, k]) writes, bounds per axis, and resize to new extents
int VerifyIndexing(bool reportTestCases) {
	using namespace sw::universal;
	int fails = 0;
	auto expect = [&](bool ok, const char* what) { if (!ok) { ++fails; if (reportTestCases) std::cerr << "FAIL: " << what << '\n'; } };
	{
		zfparray2d a(6, 5, 64.0);   // full rate: exact
		expect(a.size() == 30 && a.size_x() == 6 && a.size_y() == 5 && a.size_z() == 1 && a.num_blocks() == 4, "2D extents and blocks");
		for (size_t j = 0; j < 5; ++j) for (size_t i = 0; i < 6; ++i) a.set(i, j, double(10 * j + i));
		bool ok = true;
		for (size_t j = 0; j < 5; ++j) for (size_t i = 0; i < 6; ++i) ok = ok && a(i, j) == double(10 * j + i) && a(i + 6 * j) == double(10 * j + i);
		expect(ok, "2D set(i, j) then (i, j) and the flat index, across blocks");
		bool threw = false;
		try { (void)a(6, 0); } catch (const std::out_of_range&) { threw = true; }
		expect(threw, "2D i past nx throws");
		threw = false;
		try { a.set(0, 5, 1.0); } catch (const std::out_of_range&) { threw = true; }
		expect(threw, "2D j past ny throws");
		a.resize(9, 2);
		expect(a.size() == 18 && a.num_blocks() == 3 && a(8, 1) == 0.0, "2D resize");
	}
	{
		zfparray3f a(5, 4, 6, 32.0);
		expect(a.size() == 120 && a.num_blocks() == 4, "3D extents and blocks");
		for (size_t k = 0; k < 6; ++k) for (size_t j = 0; j < 4; ++j) for (size_t i = 0; i < 5; ++i) a.set(i, j, k, float(100 * k + 10 * j + i));
		std::vector<float> d(120);
		a.decompress(d.data());
		bool ok = true;
		for (size_t k = 0; k < 6; ++k) for (size_t j = 0; j < 4; ++j) for (size_t i = 0; i < 5; ++i) ok = ok && d[i + 5 * (j + 4 * k)] == float(100 * k + 10 * j + i) && a(i, j, k) == float(100 * k + 10 * j + i);
		expect(ok, "3D set(i, j, k), decompress and (i, j, k)");
		bool threw = false;
		try { (void)a(0, 0, 6); } catch (const std::out_of_range&) { threw = true; }
		expect(threw, "3D k past nz throws");
	}
	{
		bool threw = false;   // 2^(w/2) x 2^(w/2) floats, w the bits of a size_t: the element count overflows
		try { const size_t half = size_t(1) << (4 * sizeof(size_t)); zfparray2f huge(half, half, 8.0); (void)huge; } catch (const std::length_error&) { threw = true; }
		expect(threw, "extents whose storage overflows a size_t throw length_error");
		zfparray2f small(4, 4, 8.0);
		threw = false;
		try { small.resize(SIZE_MAX, 2); } catch (const std::length_error&) { threw = true; }
		expect(threw && small.size_x() == 4 && small.size_y() == 4, "an overflowing resize throws and keeps the extents");
	}
	{
		zfparray2f f(1024, 1024, 8.0);   // the documented field
		expect(f.size() == 1024u * 1024u && f.compressed_bytes() == 1024u * 1024u, "1024 x 1024 at rate 8: a quarter of the floats' bytes");
	}
	return fails;
}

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
#define REGRESSION_LEVEL_2 0
#define REGRESSION_LEVEL_3 0
#define REGRESSION_LEVEL_4 0
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite = "zfparray roundtrip tests";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures in manual mode

#else

#if REGRESSION_LEVEL_1
	nrOfFailedTestCases += ReportTestResult(VerifyPartialBlockPadding(reportTestCases), "zfparray", "partial block padding");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<float, 2>(64, 64, 1, 4.0, reportTestCases)), "zfparray<float,2>", "4x4 tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<double, 2>(16, 12, 1, 12.0, reportTestCases)), "zfparray<double,2>", "4x4 tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<float, 3>(16, 8, 12, 2.0, reportTestCases)), "zfparray<float,3>", "4x4x4 tiles");
	nrOfFailedTestCases += ReportTestResult((VerifyTiles<double, 3>(8, 12, 4, 16.0, reportTestCases)), "zfparray<double,3>", "4x4x4 tiles");
	nrOfFailedTestCases += ReportTestResult(VerifyIndexing(reportTestCases), "zfparray", "(i, j[, k]) access and extents");

	// test 1: RMSE decreases as rate increases (sinusoidal data)
	std::cout << "+---------    RMSE vs rate (sinusoidal)   --------+\n";
	{
		constexpr size_t N = 128;
		float src[N];
		for (size_t i = 0; i < N; ++i) {
			src[i] = static_cast<float>(std::sin(2.0 * 3.14159265358979 * static_cast<double>(i) / N));
		}

		double rates[] = { 4.0, 8.0, 16.0, 32.0 };
		double prev_rmse = 1e30;
		bool monotone = true;

		for (double rate : rates) {
			zfparray1f arr(N, rate, src);
			float dst[N];
			arr.decompress(dst);
			double rmse = compute_rmse(src, dst, N);
			std::cout << "  rate=" << std::setw(2) << rate << " bpv: RMSE=" << std::scientific << rmse
			          << ", ratio=" << std::fixed << std::setprecision(1) << arr.compression_ratio() << "x\n";

			if (rmse >= prev_rmse && rate > 4.0) {
				std::cerr << "FAIL: RMSE did not decrease from rate "
				          << (rate == 8.0 ? 4.0 : (rate == 16.0 ? 8.0 : 16.0))
				          << " to " << rate << '\n';
				monotone = false;
				++nrOfFailedTestCases;
			}
			prev_rmse = rmse;
		}
		if (monotone) std::cout << "RMSE monotonically decreases with rate: PASS\n";
	}

	// test 2: large array (multiple blocks)
	std::cout << "+---------    large array round-trip   --------+\n";
	{
		constexpr size_t N = 1000;
		std::vector<float> src(N);
		for (size_t i = 0; i < N; ++i) {
			src[i] = static_cast<float>(std::sin(static_cast<double>(i) * 0.01)
			                           + 0.5 * std::cos(static_cast<double>(i) * 0.03));
		}

		zfparray1f arr(N, 16.0, src.data());
		std::cout << "  size=" << arr.size() << ", blocks=" << arr.num_blocks()
		          << ", compressed=" << arr.compressed_bytes() << " bytes\n";

		std::vector<float> dst(N);
		arr.decompress(dst.data());
		double rmse = compute_rmse(src.data(), dst.data(), N);
		std::cout << "  RMSE=" << std::scientific << rmse << '\n';

		if (rmse > 1.0) {
			std::cerr << "FAIL: large array RMSE too high: " << rmse << '\n';
			++nrOfFailedTestCases;
		} else {
			std::cout << "large array round-trip: PASS\n";
		}
	}

	// test 3: partial block handling (non-multiple-of-4 sizes)
	std::cout << "+---------    partial block handling   --------+\n";
	{
		// test sizes that are NOT multiples of 4
		size_t sizes[] = { 1, 2, 3, 5, 7, 9, 13, 15 };
		bool all_pass = true;

		for (size_t n : sizes) {
			std::vector<float> src(n);
			for (size_t i = 0; i < n; ++i) {
				src[i] = static_cast<float>(i + 1) * 0.5f;
			}

			zfparray1f arr(n, 16.0, src.data());
			std::vector<float> dst(n);
			arr.decompress(dst.data());

			double rmse = compute_rmse(src.data(), dst.data(), n);
			if (rmse > 1.0) {
				std::cerr << "FAIL: partial block n=" << n << ", RMSE=" << rmse << '\n';
				all_pass = false;
				++nrOfFailedTestCases;
			}
		}
		if (all_pass) std::cout << "partial block handling: PASS\n";
	}

	// test 4: double precision
	std::cout << "+---------    double precision round-trip   --------+\n";
	{
		constexpr size_t N = 64;
		double src[N];
		for (size_t i = 0; i < N; ++i) {
			src[i] = std::sin(2.0 * 3.14159265358979 * static_cast<double>(i) / N);
		}

		zfparray1d arr(N, 16.0, src);
		double dst[N];
		arr.decompress(dst);
		double rmse = compute_rmse(src, dst, N);
		std::cout << "  double RMSE at 16 bpv: " << std::scientific << rmse << '\n';

		if (rmse > 1.0) {
			std::cerr << "FAIL: double precision RMSE too high: " << rmse << '\n';
			++nrOfFailedTestCases;
		} else {
			std::cout << "double precision round-trip: PASS\n";
		}
	}

	// test 5: set_rate recompression
	std::cout << "+---------    set_rate recompression   --------+\n";
	{
		constexpr size_t N = 16;
		float src[N];
		for (size_t i = 0; i < N; ++i) src[i] = static_cast<float>(i);

		zfparray1f arr(N, 8.0, src);
		size_t old_bytes = arr.compressed_bytes();

		arr.set_rate(16.0);
		size_t new_bytes = arr.compressed_bytes();

		std::cout << "  8 bpv: " << old_bytes << " bytes, 16 bpv: " << new_bytes << " bytes\n";
		if (new_bytes <= old_bytes) {
			std::cerr << "FAIL: set_rate(16) should use more bytes than rate=8\n";
			++nrOfFailedTestCases;
		}

		// verify data is still approximately correct after rate change
		float dst[N];
		arr.decompress(dst);
		double rmse = compute_rmse(src, dst, N);
		std::cout << "  RMSE after set_rate: " << std::scientific << rmse << '\n';
		if (rmse > 2.0) {
			std::cerr << "FAIL: data corrupted after set_rate, RMSE=" << rmse << '\n';
			++nrOfFailedTestCases;
		} else {
			std::cout << "set_rate recompression: PASS\n";
		}
	}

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
catch (const sw::universal::universal_arithmetic_exception& err) {
	std::cerr << "Caught universal arithmetic exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (const sw::universal::universal_internal_exception& err) {
	std::cerr << "Caught universal internal exception: " << err.what() << std::endl;
	return EXIT_FAILURE;
}
catch (...) {
	std::cerr << "Caught unknown exception" << std::endl;
	return EXIT_FAILURE;
}
