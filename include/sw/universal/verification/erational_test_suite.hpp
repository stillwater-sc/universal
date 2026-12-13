#pragma once
// erational_test_suite.hpp: verification of erational arithmetic past the reach of int64
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// arithmetic/reference.cpp checks + - * / against int64 fractions, so its operands stay small. The
// checks here draw numerators and denominators of up to 40 decimal digits, whose products run past
// 128 bits, and compare each result against an oracle in einteger: a binary elastic integer that
// shares no code with erational's edecimal digits. A result p/q must
//   - equal the exact value: p * Q == P * q, with the oracle's P/Q;
//   - be in lowest terms with a positive denominator: gcd(p, q) == 1;
//   - carry the sign of the exact value, and never be a negative zero.
#include <cstdint>
#include <iostream>
#include <random>
#include <string>
#include <universal/number/einteger/einteger.hpp>
#include <universal/number/erational/erational.hpp>

namespace sw { namespace universal {

	namespace erational_oracle {
		using Int = einteger<std::uint32_t>;

		// a random magnitude of 1 to maxDigits decimal digits, with no leading zero
		inline std::string random_digits(std::mt19937_64& rng, unsigned maxDigits, bool allowZero) {
			const unsigned nrDigits = 1u + static_cast<unsigned>(rng() % maxDigits);
			std::string s;
			for (unsigned i = 0; i < nrDigits; ++i) {
				const unsigned lo = (i == 0) ? 1u : 0u;
				s.push_back(static_cast<char>('0' + lo + static_cast<unsigned>(rng() % (10u - lo))));
			}
			if (allowZero && (rng() % 16u) == 0) s = "0";
			return s;
		}

		inline Int to_int(const std::string& digits) { Int v; v.assign(digits); return v; }
		inline Int to_int(const edecimal& d) { return to_int(to_string(d)); }

		inline Int gcd(Int a, Int b) {
			while (!b.iszero()) {
				Int r = a % b;
				a = b;
				b = r;
			}
			return a;
		}

		// an operand: its exact magnitude parts and sign, and the erational built from its text
		struct Operand {
			Int n, d;
			bool negative;
			erational value;
			std::string text;
		};

		inline Operand random_operand(std::mt19937_64& rng, unsigned maxDigits) {
			Operand o;
			const std::string ns = random_digits(rng, maxDigits, true);
			const std::string ds = random_digits(rng, maxDigits, false);
			o.negative = (rng() & 1u) != 0 && ns != "0";
			o.n = to_int(ns);
			o.d = to_int(ds);
			o.text = (o.negative ? "-" : "") + ns + "/" + ds;
			o.value.parse(o.text);
			return o;
		}
	}

	// a op b for random operands of up to maxDigits decimal digits in each part, op one of + - * /
	inline int VerifyErationalOperator(char op, int nrOfRandoms, unsigned maxDigits, std::uint64_t seed, bool reportTestCases) {
		using namespace erational_oracle;
		std::mt19937_64 rng(seed);
		int nrOfFailedTestCases = 0;
		for (int i = 0; i < nrOfRandoms; ++i) {
			const Operand a = random_operand(rng, maxDigits);
			Operand b = random_operand(rng, maxDigits);
			if (op == '/' && b.n.iszero()) continue;
			// the exact result as a signed numerator over a positive denominator
			const Int an = a.negative ? Int(-a.n) : a.n;
			const Int bn = b.negative ? Int(-b.n) : b.n;
			Int P, Q;
			erational r;
			switch (op) {
			case '+': P = an * b.d + bn * a.d; Q = a.d * b.d; r = a.value + b.value; break;
			case '-': P = an * b.d - bn * a.d; Q = a.d * b.d; r = a.value - b.value; break;
			case '*': P = an * bn;             Q = a.d * b.d; r = a.value * b.value; break;
			default:  P = an * b.d;            Q = a.d * bn;  r = a.value / b.value; break;
			}
			if (Q.sign()) { P = -P; Q = -Q; }
			const bool expectNegative = P.sign();
			// the result's parts, read back through their decimal text
			const Int p = to_int(r.top());
			const Int q = to_int(r.bottom());
			const Int signedP = r.isneg() ? Int(-p) : p;
			bool ok = !q.iszero() && !q.sign() && !p.sign();
			ok = ok && (signedP * Q == P * q);
			ok = ok && (r.isneg() == expectNegative);
			ok = ok && !(r.iszero() && r.isneg());
			ok = ok && (p.iszero() ? (q == Int(1)) : (gcd(p, q) == Int(1)));
			if (!ok) {
				++nrOfFailedTestCases;
				if (reportTestCases && nrOfFailedTestCases < 10) {
					std::cerr << "FAIL: (" << a.text << ") " << op << " (" << b.text << ") = " << (r.isneg() ? "-" : "")
					          << r.top() << '/' << r.bottom() << '\n';
				}
			}
		}
		return nrOfFailedTestCases;
	}

}}  // namespace sw::universal
