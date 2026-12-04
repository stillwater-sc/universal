#pragma once
// truncate.hpp: truncation functions (trunc, round, floor, and ceil) for logarithmic floating-point
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The truncations decide from the exponent field, without a double (#2150): through double, ceil(minpos)
// on lns<32,8> was 0 (minpos flushed) and every value past double's range was lost.
//   - |x| < 1, a negative exponent: trunc 0, floor 0 or -1, ceil 1 or 0, round +-1 from 1/2 up;
//   - |x| >= 2^(rbits + 2): x itself. Neighbouring values are a factor 2^(2^-rbits) apart, so moving
//     x by less than 1 shifts its exponent by under 0.37 units, which rounds back to x;
//   - in between, the integer part of |x| exactly (lns_rounding::integerPart), converted once.
#include <cstdint>
#include <universal/number/lns/lns_correct_rounding.hpp>

namespace sw { namespace universal {

namespace lns_math {
	enum class Truncation { Trunc, Floor, Ceil, Round };

	template<typename Lns>
	Lns truncation(const Lns& x, Truncation mode) {
		constexpr unsigned rbits = Lns::rbits;
		if (x.isnan() || x.iszero()) return x;
		const bool negative = x.sign();
		Lns r;
		const bool belowOne = x.at(Lns::nbits - 2u);   // the exponent's sign bit: |x| < 1
		if (belowOne) {
			bool one = false;
			switch (mode) {
			case Truncation::Trunc: one = false; break;
			case Truncation::Floor: one = negative; break;
			case Truncation::Ceil:  one = !negative; break;
			case Truncation::Round: {
				// |x| >= 1/2: the exponent k >= -2^rbits
				int64_t k = 0;
				one = lns_rounding::exponentInt64(x, k);
				if constexpr (rbits < 63u) one = one && k >= -(int64_t(1) << rbits);   // rbits = 63: every int64 k
				break;
			}
			}
			if (!one) { r.setzero(); return r; }
			r = 1;
			return negative ? -r : r;
		}
		int64_t k = 0;
		if (!lns_rounding::exponentInt64(x, k) || (k >> rbits) >= static_cast<int64_t>(rbits) + 2) return x;
		const lns_rounding::IntegerPart part = lns_rounding::integerPart(x, mode == Truncation::Round);
		lns_rounding::E n = part.n;
		// away from zero for floor of a negative and ceil of a positive, unless |x| is an integer
		const bool up = (mode == Truncation::Floor && negative) || (mode == Truncation::Ceil && !negative);
		if (up && !part.exact) n += lns_rounding::E(1.0);
		if (n.iszero()) { r.setzero(); return r; }
		lns_rounding::encodeValue(negative ? -n : n, r);
		return r;
	}
}

// Truncate value by rounding toward zero, returning the nearest integral value that is not larger in magnitude than x
template<unsigned nbits, unsigned rbits, typename bt,  auto... xtra>
lns<nbits, rbits, bt, xtra...> trunc(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::truncation(x, lns_math::Truncation::Trunc);
}

// Round to nearest: returns the integral value that is nearest to x, with halfway cases rounded away from zero
template<unsigned nbits, unsigned rbits, typename bt,  auto... xtra>
lns<nbits, rbits, bt, xtra...> round(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::truncation(x, lns_math::Truncation::Round);
}

// Round x downward, returning the largest integral value that is not greater than x
template<unsigned nbits, unsigned rbits, typename bt,  auto... xtra>
lns<nbits, rbits, bt, xtra...> floor(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::truncation(x, lns_math::Truncation::Floor);
}

// Round x upward, returning the smallest integral value that is not less than x
template<unsigned nbits, unsigned rbits, typename bt,  auto... xtra>
lns<nbits, rbits, bt, xtra...> ceil(lns<nbits, rbits, bt, xtra...> x) {
	return lns_math::truncation(x, lns_math::Truncation::Ceil);
}

}} // namespace sw::universal
