// dbns_fdp.cpp: tests for dbns fused dot product via generalized quire
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// ============================================================================
// Quire Architecture for dbns<8, 4, uint8_t>
// ============================================================================
//
// dbns<8, 4>: 8-bit double-base number system
//   1 sign bit, 4 first-base (0.5) exponent bits, 3 second-base (3) exponent bits
//   Value = (-1)^sign * 2^(-a) * 3^b
//
// quire_traits<dbns<8,4>>:
//   exponent_bits = 7 (capped at 10)
//   range         = 2 * 128 = 256
//   radix_point   = 128
//   qbits         = 286
// ============================================================================
//
#include <universal/utility/directives.hpp>
#include <universal/number/dbns/dbns.hpp>
// dbns.hpp brings in dbns/fdp.hpp: quire += x finds the exact operand through the public header (#2204)
#include <universal/verification/test_suite.hpp>
#include <vector>
#include <cmath>

namespace sw { namespace universal {

// ============================================================================
// TestQuireMul: verify dbns products via quire accumulation
// ============================================================================
int TestQuireMul() {
	int nrOfFailedTestCases = 0;

	using Scalar = dbns<8, 4, uint8_t>;

	// Product of 1.0 * 1.0 = 1.0
	{
		Scalar a(1.0), b(1.0);
		auto product = quire_mul(a, b);
		quire<Scalar> q;
		q += product;
		double result = q.convert_to<double>();
		double expected = double(a) * double(b);
		if (std::abs(result - expected) > 0.5) {
			std::cerr << "FAIL: quire_mul(1, 1) expected " << expected
			          << ", got " << result << '\n';
			++nrOfFailedTestCases;
		}
	}

	// Product of 2.0 * 3.0
	{
		Scalar a(2.0), b(3.0);
		auto product = quire_mul(a, b);
		quire<Scalar> q;
		q += product;
		double result = q.convert_to<double>();
		double expected = double(a) * double(b);
		if (std::abs(result - expected) > 1.0) {
			std::cerr << "FAIL: quire_mul(2, 3) expected " << expected
			          << ", got " << result << '\n';
			++nrOfFailedTestCases;
		}
	}

	// Negative product
	{
		Scalar a(-2.0), b(3.0);
		auto product = quire_mul(a, b);
		quire<Scalar> q;
		q += product;
		double result = q.convert_to<double>();
		double expected = double(a) * double(b);
		if (std::abs(result - expected) > 1.0) {
			std::cerr << "FAIL: quire_mul(-2, 3) expected " << expected
			          << ", got " << result << '\n';
			++nrOfFailedTestCases;
		}
	}

	// Zero product
	{
		Scalar a, b(3.0);
		a.setzero();
		auto product = quire_mul(a, b);
		if (!product.iszero()) {
			std::cerr << "FAIL: quire_mul(0, 3) should be zero\n";
			++nrOfFailedTestCases;
		}
	}

	// the product is exact (#2151): dbns<8,3> 2187 = 3^7, and 2187 * 2187 = 4782969 = 3^14 needs 23
	// significand bits; packed into 2 fbbits = 6 fraction bits it came out 1.3% low. NaN * 0 is NaN.
	{
		using D = dbns<8, 3, std::uint8_t>;
		D a;
		a.setExponentPair(0, 7, false);   // 3^7
		auto product = quire_mul(a, a);
		// read the product's significand back: sum of the set bits at their weights
		double v = 0.0;
		for (int k = 0; k <= static_cast<int>(decltype(product)::radix); ++k) {
			if (product.at(static_cast<unsigned>(decltype(product)::radix - k))) v += std::ldexp(1.0, product.scale() - k);
		}
		if (v != 4782969.0) {
			std::cerr << "FAIL: quire_mul(3^7, 3^7) expected 4782969 exactly, got " << v << '\n';
			++nrOfFailedTestCases;
		}
		// a product below the old fixed radix point 2^-128: dbns<16,10>'s 0.5^1000 squared is 2^-2000, which
		// the quire dropped (or threw operand_too_small_for_quire); it now holds every exact product
		{
			using W = dbns<16, 10, std::uint16_t>;
			W t;
			t.setExponentPair(1000, 0, false);
			quire<W> qw;
			qw += quire_mul(t, t);
			// exactly one bit set, at weight 2^-2000
			bool exact = !qw.iszero();
			for (unsigned i = 0; i < quire<W>::qbits && exact; ++i) {
				const bool expected = (static_cast<int>(i) == static_cast<int>(quire<W>::radix_point) - 2000);
				if (qw.accumulator().test(i) != expected) exact = false;
			}
			if (!exact) {
				std::cerr << "FAIL: quire<dbns<16,10>> does not hold the product 2^-2000 exactly\n";
				++nrOfFailedTestCases;
			}
		}
		// the sum resolves from the accumulator, not through double: dbns<16,11>'s 2^-1500 underflowed to 0
		{
			using V = dbns<16, 11, std::uint16_t>;
			V t;
			t.setExponentPair(1500, 0, false);
			quire<V> qv;
			qv += quire_mul(t, V(1));
			const V back = quire_resolve(qv);
			if (!(back == t)) {
				std::cerr << "FAIL: quire_resolve of 2^-1500 on dbns<16,11> is " << back << '\n';
				++nrOfFailedTestCases;
			}
			quire<V> q1;
			q1 += quire_mul(V(3), V(3));
			if (!(quire_resolve(q1) == V(9))) {
				std::cerr << "FAIL: quire_resolve of 3 * 3 on dbns<16,11>\n";
				++nrOfFailedTestCases;
			}
		}
		D nan, zero;
		nan.setnan();
		zero.setzero();
		if (!quire_mul(nan, zero).isnan() || !quire_mul(zero, nan).isnan()) {
			std::cerr << "FAIL: quire_mul(NaN, 0) should be NaN\n";
			++nrOfFailedTestCases;
		}
	}

	// Accumulation of multiple products
	{
		quire<Scalar> q;
		Scalar a(2.0), b(1.0), c(3.0), d(1.0);
		q += quire_mul(a, b);
		q += quire_mul(c, d);
		double result = q.convert_to<double>();
		double expected = double(a) * double(b) + double(c) * double(d);
		if (std::abs(result - expected) > 1.0) {
			std::cerr << "FAIL: dbns accumulation expected " << expected
			          << ", got " << result << '\n';
			++nrOfFailedTestCases;
		}
	}

	return nrOfFailedTestCases;
}

// ============================================================================
// TestBasicFdp: dbns dot products
// ============================================================================
int TestBasicFdp() {
	int nrOfFailedTestCases = 0;

	using Scalar = dbns<8, 4, uint8_t>;

	// Simple dot product
	{
		std::vector<Scalar> x = { Scalar(1.0), Scalar(2.0), Scalar(3.0) };
		std::vector<Scalar> y = { Scalar(1.0), Scalar(1.0), Scalar(1.0) };
		Scalar result = fdp(x, y);
		double expected = 0.0;
		for (size_t i = 0; i < 3; ++i) expected += double(x[i]) * double(y[i]);
		if (std::abs(double(result) - expected) > 2.0) {
			std::cerr << "FAIL: basic fdp expected " << expected
			          << ", got " << double(result) << '\n';
			++nrOfFailedTestCases;
		}
	}

	// Cancellation
	{
		std::vector<Scalar> x = { Scalar(4.0), Scalar(-4.0) };
		std::vector<Scalar> y = { Scalar(1.0), Scalar(1.0) };
		Scalar result = fdp(x, y);
		double expected = double(x[0]) + double(x[1]);
		if (std::abs(double(result) - expected) > 1.0) {
			std::cerr << "FAIL: cancellation fdp expected " << expected
			          << ", got " << double(result) << '\n';
			++nrOfFailedTestCases;
		}
	}

	return nrOfFailedTestCases;
}

// ============================================================================
// TestFdp1024: 1024-element dbns FDP tests
// ============================================================================
int TestFdp1024() {
	int nrOfFailedTestCases = 0;

	using Scalar = dbns<8, 4, uint8_t>;

	// Case 1: 1024 products of 1*1 = 1024
	// dbns has a sparse value grid, so the quire accumulates 1024 exactly
	// but quire_resolve rounds to the nearest representable dbns value
	{
		std::vector<Scalar> x(1024, Scalar(1.0));
		std::vector<Scalar> y(1024, Scalar(1.0));
		Scalar result = fdp(x, y);
		Scalar expected(1024.0);  // nearest dbns value to 1024
		if (double(result) != double(expected)) {
			std::cerr << "FAIL: fdp1024 case 1, expected " << double(expected)
			          << ", got " << double(result) << '\n';
			++nrOfFailedTestCases;
		}
	}

	// Case 2: cancellation -- 512 pairs of (+1, -1) = 0
	{
		std::vector<Scalar> x(1024), y(1024, Scalar(1.0));
		for (int i = 0; i < 1024; i += 2) {
			x[i]     = Scalar(1.0);
			x[i + 1] = Scalar(-1.0);
		}
		Scalar result = fdp(x, y);
		if (std::abs(double(result)) > 1.0) {
			std::cerr << "FAIL: fdp1024 case 2 (cancel), got " << double(result) << '\n';
			++nrOfFailedTestCases;
		}
	}

	// Case 3: reproducibility
	{
		std::vector<Scalar> x(1024), y(1024);
		for (int i = 0; i < 1024; ++i) {
			x[i] = Scalar(double(1 + (i % 4)));
			y[i] = Scalar(double(1 + ((i + 2) % 3)));
		}
		Scalar result1 = fdp(x, y);
		std::vector<Scalar> xr(x.rbegin(), x.rend());
		std::vector<Scalar> yr(y.rbegin(), y.rend());
		Scalar result2 = fdp(xr, yr);
		if (double(result1) != double(result2)) {
			std::cerr << "FAIL: fdp1024 case 3 (reproducibility), "
			          << double(result1) << " != " << double(result2) << '\n';
			++nrOfFailedTestCases;
		}
	}

	return nrOfFailedTestCases;
}

// ============================================================================
// TestLimbBoundary: carry/borrow tests
// ============================================================================
int TestLimbBoundary() {
	int nrOfFailedTestCases = 0;

	using Scalar = dbns<8, 4, uint8_t>;

	// Carry across boundary via repeated accumulation
	{
		quire<Scalar> q;
		Scalar one(1.0);
		for (int i = 0; i < 100; ++i) {
			q += quire_mul(one, one);
		}
		double result = q.convert_to<double>();
		if (std::abs(result - 100.0) > 2.0) {
			std::cerr << "FAIL: dbns limb carry, expected 100, got " << result << '\n';
			++nrOfFailedTestCases;
		}
	}

	// Exact cancellation
	{
		quire<Scalar> q;
		Scalar pos(4.0), neg(-4.0), one(1.0);
		for (int i = 0; i < 50; ++i) q += quire_mul(pos, one);
		for (int i = 0; i < 50; ++i) q += quire_mul(neg, one);
		if (!q.iszero()) {
			double result = q.convert_to<double>();
			std::cerr << "FAIL: dbns limb cancel, expected 0, got " << result << '\n';
			++nrOfFailedTestCases;
		}
	}

	return nrOfFailedTestCases;
}

// ============================================================================
// TestFdpStride: strided dot product
// ============================================================================
int TestFdpStride() {
	int nrOfFailedTestCases = 0;

	using Scalar = dbns<8, 4, uint8_t>;

	{
		std::vector<Scalar> x = { Scalar(2.0), Scalar(100.0), Scalar(3.0), Scalar(100.0) };
		std::vector<Scalar> y = { Scalar(1.0), Scalar(100.0), Scalar(1.0), Scalar(100.0) };
		// n is the index bound (#2080): indices 0 and 2 are below 4, so two products
		Scalar result = fdp_stride(size_t(4), x, size_t(2), y, size_t(2));
		double expected = double(x[0]) * double(y[0]) + double(x[2]) * double(y[2]);
		if (std::abs(double(result) - expected) > 1.0) {
			std::cerr << "FAIL: fdp_stride expected " << expected
			          << ", got " << double(result) << '\n';
			++nrOfFailedTestCases;
		}
	}

	// n bounds the index, as in every fdp header (#2080): with stride 2, n = 2 takes index 0 only and
	// n = 3 takes 0 and 2.  Until #2080 this type took n as the count and read x[2] for n = 2.
	{
		std::vector<Scalar> x = { Scalar(2.0), Scalar(100.0), Scalar(3.0), Scalar(100.0) };
		std::vector<Scalar> y = { Scalar(1.0), Scalar(100.0), Scalar(1.0), Scalar(100.0) };
		const double one = double(fdp_stride(size_t(2), x, size_t(2), y, size_t(2)));
		const double two = double(fdp_stride(size_t(3), x, size_t(2), y, size_t(2)));
		const double e1 = double(x[0]) * double(y[0]);
		const double e2 = e1 + double(x[2]) * double(y[2]);
		if (one != double(Scalar(e1)) || two != double(Scalar(e2))) {
			std::cerr << "FAIL: fdp_stride index bound: n=2 gave " << one << " (expected " << e1
			          << "), n=3 gave " << two << " (expected " << e2 << ")\n";
			++nrOfFailedTestCases;
		}
	}

	return nrOfFailedTestCases;
}

// ============================================================================
// TestFdpQc: quire continuation
// ============================================================================
int TestFdpQc() {
	int nrOfFailedTestCases = 0;

	using Scalar = dbns<8, 4, uint8_t>;

	{
		quire<Scalar> q;
		std::vector<Scalar> x1 = { Scalar(2.0), Scalar(3.0) };
		std::vector<Scalar> y1 = { Scalar(1.0), Scalar(1.0) };
		fdp_qc(q, size_t(2), x1, size_t(1), y1, size_t(1));
		double expected = double(x1[0]) + double(x1[1]);
		double result = q.convert_to<double>();
		if (std::abs(result - expected) > 1.0) {
			std::cerr << "FAIL: fdp_qc expected " << expected
			          << ", got " << result << '\n';
			++nrOfFailedTestCases;
		}
	}

	return nrOfFailedTestCases;
}

// ============================================================================
// TestDifferentConfigs: various dbns configurations
// ============================================================================
int TestDifferentConfigs() {
	int nrOfFailedTestCases = 0;

	// dbns<9, 5> -- wider first-base field
	{
		using Scalar = dbns<9, 5, uint16_t>;
		std::vector<Scalar> x = { Scalar(1.0), Scalar(2.0) };
		std::vector<Scalar> y = { Scalar(1.0), Scalar(1.0) };
		Scalar result = fdp(x, y);
		double expected = double(x[0]) + double(x[1]);
		if (std::abs(double(result) - expected) > 1.0) {
			std::cerr << "FAIL: dbns<9,5> fdp, expected " << expected
			          << ", got " << double(result) << '\n';
			++nrOfFailedTestCases;
		}
	}

	// dbns<10, 5> -- balanced
	{
		using Scalar = dbns<10, 5, uint16_t>;
		std::vector<Scalar> x = { Scalar(4.0), Scalar(2.0), Scalar(1.0) };
		std::vector<Scalar> y = { Scalar(1.0), Scalar(1.0), Scalar(1.0) };
		Scalar result = fdp(x, y);
		double expected = double(x[0]) + double(x[1]) + double(x[2]);
		if (std::abs(double(result) - expected) > 2.0) {
			std::cerr << "FAIL: dbns<10,5> fdp, expected " << expected
			          << ", got " << double(result) << '\n';
			++nrOfFailedTestCases;
		}
	}

	return nrOfFailedTestCases;
}

}} // namespace sw::universal

// quire += x and -= x place a dbns value exactly: 3^b 2^-a has up to 1.585 MAX_B bits, and
// normalize() kept fbbits + 1 of them (dbns<12,5>: 3^5 = 243 = 0b11110011 was added as 240) (#2204)
int TestExactOperand() {
	using namespace sw::universal;
	int fails = 0;
	using Scalar = dbns<12, 5, uint16_t>;
	for (unsigned b : { 5u, 9u, 20u }) {
		for (unsigned a : { 0u, 3u, 31u }) {
			Scalar x;
			x.clear();
			x.setexponent(0, a);
			x.setexponent(1, b);
			const double want = std::ldexp(std::pow(3.0, static_cast<double>(b)), -static_cast<int>(a));   // 3^20 < 2^53: exact
			quire<Scalar> q;
			q += x;
			if (q.convert_to<double>() != want) {
				++fails;
				std::cerr << "FAIL: quire<dbns<12,5>> += 3^" << b << " 2^-" << a << " holds " << q.convert_to<double>() << ", expected " << want << '\n';
			}
			q -= x;
			if (!q.iszero()) {
				++fails;
				std::cerr << "FAIL: quire<dbns<12,5>> += x, -= x is not zero\n";
			}
			q = x;   // assignment takes the same exact operand: 3^5 was assigned as 240 and subtracted as 243
			if (q.convert_to<double>() != want) {
				++fails;
				std::cerr << "FAIL: quire<dbns<12,5>> = 3^" << b << " 2^-" << a << " holds " << q.convert_to<double>() << ", expected " << want << '\n';
			}
			q -= x;
			if (!q.iszero()) {
				++fails;
				std::cerr << "FAIL: quire<dbns<12,5>> = x, -= x is not zero\n";
			}
		}
	}
	return fails;
}

// quire += x is exact for layouts whose product bound 3^(2 MAX_B) passes 2^1023 but whose operand
// 3^MAX_B does not: dbns<16,6> (MAX_B = 511) fell back to normalize(), and q += 243 held 242 (#2260).
// Every encoding: below 3^34 the value is exact in double; above, 3 x, added three times, must equal
// the encoding with b + 1, which a significand truncated to fbbits + 1 bits does not.
int TestExactOperandWideB() {
	using namespace sw::universal;
	int fails = 0;
	using Scalar = dbns<16, 6, uint16_t>;
	constexpr unsigned maxA = (1u << 6) - 1u, maxB = (1u << 9) - 1u;
	for (int s = 0; s < 2; ++s) {
		for (unsigned b = 0; b <= maxB; ++b) {
			for (unsigned a = 0; a <= maxA; ++a) {
				Scalar x;
				x.clear();
				x.setexponent(0, a);
				x.setexponent(1, b);
				x.setsign(s == 1);
				if (x.isnan() || x.iszero()) continue;
				quire<Scalar> q;
				q += x;
				if (b <= 33u) {
					const double want = (s ? -1.0 : 1.0) * std::ldexp(std::pow(3.0, static_cast<double>(b)), -static_cast<int>(a));
					if (q.convert_to<double>() != want) {
						if (++fails < 5) std::cerr << "FAIL: quire<dbns<16,6>> += " << (s ? "-" : "") << "3^" << b << " 2^-" << a << " holds " << q.convert_to<double>() << ", expected " << want << '\n';
					}
				}
				if (b < maxB) {
					q += x;
					q += x;
					Scalar y(x);
					y.setexponent(1, b + 1u);
					q -= y;
					if (!q.iszero()) {
						if (++fails < 5) std::cerr << "FAIL: quire<dbns<16,6>>: 3 * 3^" << b << " 2^-" << a << " != 3^" << (b + 1) << " 2^-" << a << '\n';
					}
				}
			}
		}
	}
	// the sweep's repro: dbns<16,6>(243), (729), (2187) are exact encodings
	for (double v : { 243.0, 729.0, 2187.0 }) {
		quire<Scalar> q;
		q += Scalar(v);
		if (q.convert_to<double>() != v) {
			++fails;
			std::cerr << "FAIL: quire<dbns<16,6>> += " << v << " holds " << q.convert_to<double>() << '\n';
		}
	}
	return fails;
}

int main()
try {
	using namespace sw::universal;

	std::string test_suite = "dbns fused dot product (FDP)";
	int nrOfFailedTestCases = 0;

	std::cout << test_suite << '\n';
	std::cout << std::string(60, '=') << '\n';

	nrOfFailedTestCases += ReportTestResult(TestQuireMul(), "dbns quire_mul", "unrounded product");
	nrOfFailedTestCases += ReportTestResult(TestExactOperand(), "dbns quire", "exact operand");
	nrOfFailedTestCases += ReportTestResult(TestExactOperandWideB(), "dbns quire", "exact operand, dbns<16,6>");
	nrOfFailedTestCases += ReportTestResult(TestBasicFdp(), "dbns fdp", "basic dot product");
	nrOfFailedTestCases += ReportTestResult(TestFdp1024(), "dbns fdp", "1024-element vectors");
	nrOfFailedTestCases += ReportTestResult(TestLimbBoundary(), "dbns quire", "limb-boundary carry/borrow");
	nrOfFailedTestCases += ReportTestResult(TestFdpStride(), "dbns fdp_stride", "strided dot product");
	nrOfFailedTestCases += ReportTestResult(TestFdpQc(), "dbns fdp_qc", "quire continuation");
	nrOfFailedTestCases += ReportTestResult(TestDifferentConfigs(), "dbns fdp", "different configs");

	ReportTestSuiteResults(test_suite, nrOfFailedTestCases);
	return (nrOfFailedTestCases > 0 ? EXIT_FAILURE : EXIT_SUCCESS);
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
