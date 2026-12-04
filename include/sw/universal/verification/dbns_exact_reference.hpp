#pragma once
// dbns_exact_reference.hpp: an exact reference for dbns arithmetic (#2151)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A dbns value (-1)^s 0.5^a 3^b is a rational with an integer numerator 3^b, so a sum, difference,
// product or quotient of two of them is exact in efloat (3^b up to b = 1450 fits efloat<72>). The
// add/sub/mul/div tests used double(a) op double(b) as their reference, which is the implementation's
// own path. Here the exact result's log2 is taken in efloat, and the result under test must be an
// encoding at least as near to it, in the log domain, as the one the conversion's search picks for
// that exact log2: the same nearest-encoding rule, applied to an exact value instead of a double.
#include <cmath>
#include <cstdint>
#include <iostream>
#include <universal/number/efloat/efloat.hpp>
#include <universal/number/efloat/mathlib.hpp>
#include <universal/verification/test_reporters.hpp>

namespace sw { namespace universal {

	namespace dbns_reference {
		using E = efloat<72>;

		// the exact value of a finite dbns
		template<typename Dbns>
		E exactValue(const Dbns& x) {
			E v(0.0);
			if (x.iszero()) return v;
			E three(3.0), r(1.0);
			three.set_precision(2304);
			r.set_precision(2304);
			for (uint32_t b = x.extractExponent(1); b != 0; --b) r *= three;
			r = ldexp(r, -static_cast<int>(x.extractExponent(0)));
			return x.sign() ? -r : r;
		}

		// c is the nearest encoding to the exact value v, or as near as the conversion's choice for it
		template<typename Dbns>
		bool isNearest(const Dbns& c, const E& v) {
			if (v.isnan()) return c.isnan();
			if (v.iszero()) return c.iszero();
			E m = abs(v);
			m.set_precision(400);
			const double L = double(log2(m));
			Dbns r;
			r.setLog2(L, v.sign() < 0);
			if (c == r) return true;
			if (c.isnan() || c.iszero() || r.iszero() || c.sign() != r.sign()) return false;
			const double dc = std::fabs(c.log2abs() - L), dr = std::fabs(r.log2abs() - L);
			return dc <= dr + 1.0e-9;
		}
	}

	// every pair of encodings, op in { '+', '-', '*', '/' }, against the exact result
	template<typename Dbns>
	int VerifyExactBinary(char op, bool reportTestCases) {
		using namespace dbns_reference;
		constexpr uint64_t N = uint64_t(1) << Dbns::nbits;
		int nrOfFailedTestCases = 0;
		for (uint64_t i = 0; i < N; ++i) {
			Dbns a;
			a.setbits(i);
			for (uint64_t j = 0; j < N; ++j) {
				Dbns b;
				b.setbits(j);
				Dbns c;
				E v;
				bool thrown = false;
				const bool nan = a.isnan() || b.isnan() || (op == '/' && b.iszero());
#if DBNS_THROW_ARITHMETIC_EXCEPTION
				try {
#endif
					switch (op) {
					case '+': c = a + b; break;
					case '-': c = a - b; break;
					case '*': c = a * b; break;
					default:  c = a / b; break;
					}
#if DBNS_THROW_ARITHMETIC_EXCEPTION
				}
				catch (const dbns_divide_by_zero&) {
					thrown = true;
					c.setnan();
				}
#endif
				if (nan) {
					// x / 0 throws in the throwing build, unless x is NaN, which returns before the test
					const bool mustThrow = DBNS_THROW_ARITHMETIC_EXCEPTION && op == '/' && b.iszero() && !a.isnan();
					if (!c.isnan() || mustThrow != thrown) ++nrOfFailedTestCases;   // and no throw where none is due
					continue;
				}
				if (thrown) { ++nrOfFailedTestCases; continue; }
				const E x = exactValue(a), y = exactValue(b);
				switch (op) {
				case '+': v = x + y; break;
				case '-': v = x - y; break;
				case '*': v = x * y; break;
				default:  v = x / y; break;
				}
				if (!isNearest(c, v)) {
					++nrOfFailedTestCases;
					if (reportTestCases && nrOfFailedTestCases < 10) std::cerr << "FAIL " << a << ' ' << op << ' ' << b << " = " << c << " exact " << double(v) << '\n';
				}
			}
		}
		return nrOfFailedTestCases;
	}

}}  // namespace sw::universal
