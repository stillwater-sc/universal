#pragma once
#include <iostream>   // std::cout/cerr used below (#1334: include what you use)
//  lns_test_suite.hpp : test suite for the logarithmic number system (lns)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <universal/verification/test_status.hpp>
#include <universal/verification/test_case.hpp>
#include <universal/verification/test_reporters.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/lns/lns_addsub_algorithms.hpp>

namespace sw { namespace universal {

// The reference for a + b (or a - b when subtract). Within double's range it is
// the double sum, converted once: independent of the lns add/sub engine. Past
// it, an operand or the sum is inf or 0 in double, and converting that gives a
// range endpoint or zero where the correctly rounded answer is a value
// (lns<13,0>: 1 + 2^1024 gave maxpos). There the reference is the correctly
// rounded engine, lns_rounding::addsub (#2308).
template<typename LnsType>
LnsType lns_addsub_reference(const LnsType& a, const LnsType& b, bool subtract) {
	const double da = double(a), db = double(b);
	const double ref = subtract ? da - db : da + db;
	auto represented = [](const LnsType& v, double d) {
		return v.isnan() || v.iszero() || (d != 0.0 && d - d == 0.0);   // finite and nonzero
	};
	const bool sumRepresented = (ref - ref == 0.0) && (ref != 0.0 || da == (subtract ? db : -db));
	if (represented(a, da) && represented(b, db) && (sumRepresented || ref != ref)) return LnsType(ref);
	LnsType r = a;
	lns_rounding::addsub(r, b, subtract);
	return r;
}

template<typename LnsType, std::enable_if_t<is_lns<LnsType>, bool> = true>
int VerifyAddition(bool reportTestCases) {
	constexpr size_t nbits = LnsType::nbits;
	// constexpr size_t rbits = LnsType::rbits;
	// constexpr Behavior behavior = LnsType::behavior;
	// using bt = typename LnsType::BlockType;
	constexpr size_t NR_ENCODINGS = (1ull << nbits);

	int nrOfFailedTestCases = 0;

	LnsType a, b, c, cref;
	for (size_t i = 0; i < NR_ENCODINGS; ++i) {
		a.setbits(i);
		double da = double(a);
		for (size_t j = 0; j < NR_ENCODINGS; ++j) {
			b.setbits(j);
			double db = double(b);

			double ref = da + db;
			if (reportTestCases && !isInRange<LnsType>(ref)) {
				std::cerr << da << " + " << db << " = " << ref << " which is not in range " << range(a) << '\n';
			}
			c    = a + b;
			cref = lns_addsub_reference(a, b, false);
			// Use the per-algorithm tolerance contract: bit-exact for
			// DoubleTrip / Direct / Lookup, value-domain relative tolerance for
			// the approximate algorithms (Polynomial, ArnoldBailey, CORDIC).
			// See lns_eq_within_alg_tolerance / lns_addsub_log_error_bound
			// in lns_addsub_algorithms.hpp. Both-NaN is treated as equivalent
			// inside the helper; one-sided NaN is a fail.
			if (!lns_eq_within_alg_tolerance(c, cref)) {
				++nrOfFailedTestCases;
				if (reportTestCases)
					ReportBinaryArithmeticError("FAIL", "+", a, b, c, cref);
			}
			else {
				if (reportTestCases)
					ReportBinaryArithmeticSuccess("PASS", "+", a, b, c, ref);
			}
			if (nrOfFailedTestCases > 24)
				return nrOfFailedTestCases;
		}
	}
	return nrOfFailedTestCases;
}

template<typename LnsType, std::enable_if_t<is_lns<LnsType>, bool> = true>
int VerifySubtraction(bool reportTestCases) {
	constexpr size_t nbits = LnsType::nbits;
	// constexpr size_t rbits = LnsType::rbits;
	// constexpr Behavior behavior = LnsType::behavior;
	// using bt = typename LnsType::BlockType;
	constexpr size_t NR_ENCODINGS = (1ull << nbits);

	int nrOfFailedTestCases = 0;

	LnsType a{}, b{}, c{}, cref{};
	for (size_t i = 0; i < NR_ENCODINGS; ++i) {
		a.setbits(i);
		double da = double(a);
		for (size_t j = 0; j < NR_ENCODINGS; ++j) {
			b.setbits(j);
			double db = double(b);

			double ref = da - db;
			if (reportTestCases && !isInRange<LnsType>(ref)) {
				std::cerr << da << " - " << db << " = " << ref << " which is not in range " << range(a) << '\n';
			}
			c    = a - b;
			cref = lns_addsub_reference(a, b, true);
			// Per-algorithm tolerance: see lns_eq_within_alg_tolerance.
			if (!lns_eq_within_alg_tolerance(c, cref)) {
				++nrOfFailedTestCases;
				if (reportTestCases)
					ReportBinaryArithmeticError("FAIL", "-", a, b, c, cref);
			}
			else {
				if (reportTestCases)
					ReportBinaryArithmeticSuccess("PASS", "-", a, b, c, ref);
			}
			if (nrOfFailedTestCases > 24)
				return nrOfFailedTestCases;
		}
	}
	return nrOfFailedTestCases;
}

template<typename LnsType, std::enable_if_t<is_lns<LnsType>, bool> = true>
int VerifyMultiplication(bool reportTestCases) {
	constexpr size_t nbits = LnsType::nbits;
	// constexpr size_t rbits = LnsType::rbits;
	// constexpr Behavior behavior = LnsType::behavior;
	// using bt = typename LnsType::BlockType;
	constexpr size_t NR_ENCODINGS = (1ull << nbits);

	int nrOfFailedTestCases = 0;

	LnsType a{}, b{}, c{}, cref{};
	for (size_t i = 0; i < NR_ENCODINGS; ++i) {
		a.setbits(i);
		double da = double(a);
		for (size_t j = 0; j < NR_ENCODINGS; ++j) {
			b.setbits(j);
			double db = double(b);

			double ref = da * db;
			if (reportTestCases && !isInRange<LnsType>(ref)) {
				std::cerr << da << " * " << db << " = " << ref << " which is not in range " << range(a) << '\n';
			}
			c    = a * b;
			cref = ref;
			//				std::cout << "ref  : " << to_binary(ref) << " : " << ref << '\n';
			//				std::cout << "cref : " << std::setw(68) << to_binary(cref) << " : " << cref << '\n';
			if (c != cref) {
				if (c.isnan() && cref.isnan())
					continue;  // NaN non-equivalence
				++nrOfFailedTestCases;
				if (reportTestCases)
					ReportBinaryArithmeticError("FAIL", "*", a, b, c, cref);
				//					std::cout << "ref  : " << to_binary(ref) << " : " << ref << '\n';
				//					std::cout << "cref : " << std::setw(68) << to_binary(cref) << " : " << cref << '\n';
			} else {
				// if (reportTestCases) ReportBinaryArithmeticSuccess("PASS", "*", a, b, c, ref);
			}
			if (nrOfFailedTestCases > 24)
				return nrOfFailedTestCases;
		}
	}
	return nrOfFailedTestCases;
}

template<typename LnsType, std::enable_if_t<is_lns<LnsType>, bool> = true>
int VerifyDivision(bool reportTestCases) {
	constexpr size_t nbits = LnsType::nbits;
	// constexpr size_t rbits = LnsType::rbits;
	// constexpr Behavior behavior = LnsType::behavior;
	// using bt = typename LnsType::BlockType;
	constexpr size_t NR_ENCODINGS = (1ull << nbits);

	int     nrOfFailedTestCases = 0;
#if LNS_THROW_ARITHMETIC_EXCEPTION
	bool    firstTime           = true;
#endif
	LnsType a{}, b{}, c{}, cref{};
	double  ref{};
	if (reportTestCases)
		a.debugConstexprParameters();
	for (size_t i = 0; i < NR_ENCODINGS; ++i) {
		a.setbits(i);
		double da = double(a);
		for (size_t j = 0; j < NR_ENCODINGS; ++j) {
			b.setbits(j);
			double db = double(b);
#if LNS_THROW_ARITHMETIC_EXCEPTION
			try {
				c   = a / b;
				ref = da / db;
			} catch (const lns_divide_by_zero& err) {
				if (b.iszero()) {
					// correctly caught divide by zero
					if (firstTime) {
						if (reportTestCases)
							std::cout << "Correctly caught divide by zero exception : " << err.what() << '\n';
						firstTime = false;
					}
					continue;
				} else {
					// Spurious throw with non-zero divisor: count and skip the
					// rest of this iteration -- c/ref/cref are stale and would
					// trigger a follow-up false-positive failure below.
					++nrOfFailedTestCases;
					if (reportTestCases)
						ReportBinaryArithmeticError("FAIL", "/", a, b, c, cref);
					if (nrOfFailedTestCases > 24)
						return nrOfFailedTestCases;
					continue;
				}
			}
#else
			c   = a / b;
			ref = da / db;
#endif
			if (reportTestCases && !isInRange<LnsType>(ref)) {
				std::cerr << da << " / " << db << " = " << ref << " which is not in range " << range(a) << '\n';
			}
			cref = ref;
			//				std::cout << "ref  : " << to_binary(ref) << " : " << ref << '\n';
			//				std::cout << "cref : " << std::setw(68) << to_binary(cref) << " : " << cref << '\n';
			if (c != cref) {
				if (c.isnan() && cref.isnan())
					continue;  // NaN non-equivalence
				++nrOfFailedTestCases;
				if (reportTestCases)
					ReportBinaryArithmeticError("FAIL", "/", a, b, c, cref);
			} else {
				// if (reportTestCases) ReportBinaryArithmeticSuccess("PASS", "/", a, b, c, ref);
			}
			if (nrOfFailedTestCases > 24)
				return nrOfFailedTestCases;
		}
	}
	return nrOfFailedTestCases;
}

} } // namespace sw::universal
