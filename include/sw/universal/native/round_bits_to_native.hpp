#pragma once
// round_bits_to_native.hpp: round a binary significand to a native floating-point type once (#2273)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A conversion to float that goes through double, or that sums the fraction bit by bit in
// float, rounds more than once: a value just above a float midpoint first rounds onto the
// midpoint, and the tie then rounds to even, the wrong way. round_bits_to_native rounds the
// exact significand to the target precision in one step, to nearest with ties to even, with the
// target's subnormal precision and overflow to infinity.
//
// The value is
//
//     (-1)^negative * sum_{i < nbits} bit(i) * 2^(msb_scale - i)
//
// bit(0) is the most significant bit, of weight 2^msb_scale. Leading zero bits are allowed
// (a subnormal significand). bit is any callable taking an unsigned index and returning a
// value that converts to bool.
#include <algorithm>
#include <cmath>
#include <limits>

namespace sw { namespace universal {

template<typename Real, typename BitAccessor>
Real round_bits_to_native(bool negative, int msb_scale, unsigned nbits, BitAccessor&& bit) noexcept {
	static_assert(std::numeric_limits<Real>::is_iec559 && std::numeric_limits<Real>::radix == 2,
		"round_bits_to_native: Real must be a binary IEEE-754 type");
	constexpr long long P        = std::numeric_limits<Real>::digits;
	constexpr long long minnorm  = std::numeric_limits<Real>::min_exponent - 1;   // exponent of the smallest normal
	constexpr long long minlsb   = minnorm - P + 1;                                // exponent of the smallest subnormal

	unsigned lead = 0;
	while (lead < nbits && !bit(lead)) ++lead;
	if (lead == nbits) return negative ? -Real(0) : Real(0);

	const long long E     = static_cast<long long>(msb_scale) - lead;              // exponent of the leading 1
	const long long lsb   = std::max(E - P + 1, minlsb);                           // exponent of the last kept bit
	const long long last  = static_cast<long long>(msb_scale) - lsb;               // index of the last kept bit
	const long long n     = static_cast<long long>(nbits);

	// the kept bits, as an integer of at most P bits: exact in Real
	const long long keptEnd = std::min(last, n - 1);                               // last kept index present
	Real t = Real(0);
	for (long long i = lead; i <= keptEnd; ++i) t = t * Real(2) + (bit(static_cast<unsigned>(i)) ? Real(1) : Real(0));

	// round to nearest, ties to even, from the guard bit and a sticky OR of everything below it
	const long long r = last + 1;                                                  // guard bit index
	if (r >= 0 && r < n && bit(static_cast<unsigned>(r))) {
		bool sticky = false;
		for (long long i = r + 1; i < n && !sticky; ++i) sticky = static_cast<bool>(bit(static_cast<unsigned>(i)));
		const bool odd = (std::fmod(t, Real(2)) != Real(0));
		if (sticky || odd) t += Real(1);                                            // a carry to 2^P is still exact
	}

	// t is in units of 2^(msb_scale - keptEnd); the scale is exact, or overflows to infinity
	const Real v = std::ldexp(t, static_cast<int>(static_cast<long long>(msb_scale) - keptEnd));
	return negative ? -v : v;
}

}} // namespace sw::universal
