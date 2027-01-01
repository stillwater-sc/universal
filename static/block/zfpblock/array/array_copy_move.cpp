// copy_move.cpp: copy and move semantics tests for zfparray (ZFP compressed array container)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/utility/directives.hpp>

#define ZFPBLOCK_THROW_ARITHMETIC_EXCEPTION 0
#include <universal/number/zfpblock/zfpblock.hpp>
#include <universal/verification/test_suite.hpp>

#include <cmath>
#include <vector>

namespace {

// the extents, the rate and the decompressed contents of two arrays are the same
template<typename Array>
bool same(const Array& a, const Array& b) {
	if (a.size_x() != b.size_x() || a.size_y() != b.size_y() || a.size_z() != b.size_z() || a.rate() != b.rate()) return false;
	std::vector<float> da(a.size()), db(b.size());
	a.decompress(da.data());
	b.decompress(db.data());
	return da == db;
}

// 2D and 3D copy and move, constructors and assignments: the extents ny and nz travel with the data
// (zfparray_impl.hpp copy and move members; the tests above are 1D only, #2371). build() returns the
// array with a dirty element, so the copies also see the flushed cache; other() has other extents.
template<typename Array, typename Build, typename Other>
int VerifyCopyMoveND(const char* tag, Build build, Other other) {
	int fails = 0;
	auto expect = [&](bool ok, const char* what) { if (!ok) { ++fails; std::cerr << "FAIL: " << tag << ' ' << what << '\n'; } };
	const Array reference = build();
	{
		Array original = build();
		const Array copy(original);
		expect(same(copy, reference), "copy construction");
	}
	{
		Array original = build();
		const Array moved(std::move(original));
		expect(same(moved, reference), "move construction");
		expect(original.size() == 0u, "the moved-from array is empty");
	}
	{
		Array original = build();
		Array target = other();
		target = original;
		expect(same(target, reference), "copy assignment");
	}
	{
		Array original = build();
		Array target = other();
		target = std::move(original);
		expect(same(target, reference), "move assignment");
	}
	return fails;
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
#define REGRESSION_LEVEL_2 0
#define REGRESSION_LEVEL_3 0
#define REGRESSION_LEVEL_4 0
#endif

int main()
try {
	using namespace sw::universal;

	std::string test_suite = "zfparray copy/move tests";
	bool reportTestCases    = false;
	int nrOfFailedTestCases = 0;

	ReportTestSuiteHeader(test_suite, reportTestCases);

#if MANUAL_TESTING

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return EXIT_SUCCESS;   // ignore failures in manual mode

#else

#if REGRESSION_LEVEL_1

	constexpr double rate = 24.0;
	constexpr size_t N = 8;

	// build a reference array
	float src[N];
	for (size_t i = 0; i < N; ++i) src[i] = static_cast<float>(i + 1);

	// test 1: copy construction preserves data
	std::cout << "+---------    copy construction   --------+\n";
	{
		zfparray1f original(N, rate, src);
		zfparray1f copy(original);

		if (copy.size() != original.size()) {
			std::cerr << "FAIL: copy size mismatch\n";
			++nrOfFailedTestCases;
		}
		if (copy.rate() != original.rate()) {
			std::cerr << "FAIL: copy rate mismatch\n";
			++nrOfFailedTestCases;
		}

		float dst[N];
		copy.decompress(dst);
		bool pass = true;
		for (size_t i = 0; i < N; ++i) {
			float err = std::abs(dst[i] - src[i]);
			if (err > 0.5f) {
				std::cerr << "FAIL: copy dst[" << i << "]=" << dst[i]
				          << " (expected ~" << src[i] << ", err " << err << ")\n";
				pass = false;
				++nrOfFailedTestCases;
			}
		}
		if (pass) std::cout << "copy construction: PASS\n";
	}

	// test 2: copy construction with dirty cache
	std::cout << "+---------    copy with dirty cache   --------+\n";
	{
		zfparray1f original(N, rate, src);
		// modify element (makes cache dirty)
		original.set(0, 99.0f);

		// copy should flush dirty cache first
		zfparray1f copy(original);

		float val = copy(0);
		float err = std::abs(val - 99.0f);
		if (err > 0.5f) {
			std::cerr << "FAIL: copy with dirty cache, val=" << val
			          << " (expected ~99, err " << err << ")\n";
			++nrOfFailedTestCases;
		} else {
			std::cout << "copy with dirty cache: PASS\n";
		}
	}

	// test 3: move construction
	std::cout << "+---------    move construction   --------+\n";
	{
		zfparray1f original(N, rate, src);
		size_t orig_bytes = original.compressed_bytes();

		zfparray1f moved(std::move(original));

		// moved-to should have the data
		if (moved.size() != N) {
			std::cerr << "FAIL: moved size expected " << N << ", got " << moved.size() << '\n';
			++nrOfFailedTestCases;
		}
		if (moved.compressed_bytes() != orig_bytes) {
			std::cerr << "FAIL: moved compressed_bytes mismatch\n";
			++nrOfFailedTestCases;
		}

		// moved-from should be empty
		if (original.size() != 0) {
			std::cerr << "FAIL: moved-from size expected 0, got " << original.size() << '\n';
			++nrOfFailedTestCases;
		}

		// verify data integrity
		float dst[N];
		moved.decompress(dst);
		bool pass = true;
		for (size_t i = 0; i < N; ++i) {
			float err = std::abs(dst[i] - src[i]);
			if (err > 0.5f) {
				pass = false;
				++nrOfFailedTestCases;
			}
		}
		if (pass) std::cout << "move construction: PASS\n";
	}

	// test 4: copy assignment
	std::cout << "+---------    copy assignment   --------+\n";
	{
		zfparray1f original(N, rate, src);
		zfparray1f target(4, 8.0);  // different size and rate

		target = original;

		if (target.size() != original.size()) {
			std::cerr << "FAIL: copy assignment size mismatch\n";
			++nrOfFailedTestCases;
		}

		float dst[N];
		target.decompress(dst);
		bool pass = true;
		for (size_t i = 0; i < N; ++i) {
			float err = std::abs(dst[i] - src[i]);
			if (err > 0.5f) {
				pass = false;
				++nrOfFailedTestCases;
			}
		}
		if (pass) std::cout << "copy assignment: PASS\n";
	}

	// test 5: move assignment
	std::cout << "+---------    move assignment   --------+\n";
	{
		zfparray1f original(N, rate, src);
		zfparray1f target(4, 8.0);

		target = std::move(original);

		if (target.size() != N) {
			std::cerr << "FAIL: move assignment size expected " << N << ", got " << target.size() << '\n';
			++nrOfFailedTestCases;
		}
		if (original.size() != 0) {
			std::cerr << "FAIL: move assignment source size expected 0, got " << original.size() << '\n';
			++nrOfFailedTestCases;
		}

		float dst[N];
		target.decompress(dst);
		bool pass = true;
		for (size_t i = 0; i < N; ++i) {
			float err = std::abs(dst[i] - src[i]);
			if (err > 0.5f) {
				pass = false;
				++nrOfFailedTestCases;
			}
		}
		if (pass) std::cout << "move assignment: PASS\n";
	}

	// test 6: self-assignment safety
	std::cout << "+---------    self-assignment   --------+\n";
	{
		zfparray1f arr(N, rate, src);

		// suppress self-assignment warnings -- this is intentional
#if defined(__clang__)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wself-assign-overloaded"
#endif
		arr = arr;
#if defined(__clang__)
#pragma clang diagnostic pop
#endif

		if (arr.size() != N) {
			std::cerr << "FAIL: self-assignment size changed\n";
			++nrOfFailedTestCases;
		}

		float dst[N];
		arr.decompress(dst);
		bool pass = true;
		for (size_t i = 0; i < N; ++i) {
			float err = std::abs(dst[i] - src[i]);
			if (err > 0.5f) {
				pass = false;
				++nrOfFailedTestCases;
			}
		}
		if (pass) std::cout << "self-assignment: PASS\n";
	}

	// test 7: copy assignment with dirty target cache
	std::cout << "+---------    copy assign with dirty target   --------+\n";
	{
		zfparray1f original(N, rate, src);
		zfparray1f target(N, rate, src);

		// make target dirty
		target.set(0, 77.0f);

		// copy assign should flush target's dirty cache before overwriting
		target = original;

		float val = target(0);
		float err = std::abs(val - src[0]);
		if (err > 0.5f) {
			std::cerr << "FAIL: copy assign with dirty target, val=" << val << '\n';
			++nrOfFailedTestCases;
		} else {
			std::cout << "copy assign with dirty target: PASS\n";
		}
	}

	// 2D and 3D: extents that are not whole blocks, and a dirty element
	{
		std::vector<float> field(6 * 5 * 7);
		for (size_t i = 0; i < field.size(); ++i) field[i] = std::sin(0.37f * static_cast<float>(i)) * 50.0f;
		auto build2 = [&]() { zfparray2f a(6, 5, rate, field.data()); a.set(3, 2, 77.0f); return a; };
		auto other2 = [&]() { zfparray2f a(9, 2, 8.0); a.set(1, 1, -5.0f); return a; };
		nrOfFailedTestCases += ReportTestResult(VerifyCopyMoveND<zfparray2f>("zfparray2f", build2, other2), "zfparray2f", "copy and move");
		auto build3 = [&]() { zfparray3f a(6, 5, 7, rate, field.data()); a.set(5, 4, 6, 77.0f); return a; };
		auto other3 = [&]() { zfparray3f a(2, 3, 9, 8.0); a.set(1, 2, 8, -5.0f); return a; };
		nrOfFailedTestCases += ReportTestResult(VerifyCopyMoveND<zfparray3f>("zfparray3f", build3, other3), "zfparray3f", "copy and move");

		// resize(nx, ny, nz) of a 3D array: the new extents, zeros, and the rate kept
		zfparray3f r = build3();
		r.resize(5, 9, 2);
		bool ok = r.size_x() == 5u && r.size_y() == 9u && r.size_z() == 2u && r.size() == 90u && r.rate() == rate;
		for (size_t k = 0; k < 2; ++k) for (size_t j = 0; j < 9; ++j) for (size_t i = 0; i < 5; ++i) ok = ok && r(i, j, k) == 0.0f;
		r.set(4, 8, 1, 3.0f);
		ok = ok && std::abs(r(4, 8, 1) - 3.0f) < 0.01f;
		if (!ok) std::cerr << "FAIL: zfparray3f resize(nx, ny, nz)\n";
		nrOfFailedTestCases += ReportTestResult(ok ? 0 : 1, "zfparray3f", "resize(nx, ny, nz)");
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
