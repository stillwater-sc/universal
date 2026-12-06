#pragma once
// truncate.hpp: truncation functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// trunc, round, floor and ceil work on the hex significand and are exact (#2167). They used to
// convert through double, which kept 53 of hfp64's 56 and hfp128's 112 fraction bits.

namespace sw { namespace universal {

namespace hfloat_kernel {

enum class integral_mode { trunc, floor, ceil, round };

// x = f 2^q: the bits of f below 2^-q are the fraction. The integral value, rounded up in
// magnitude by one when the mode asks for it, is at most 16^(ndigits-1) when x has a fraction, so
// it is representable and the result is exact.
template<typename Hfloat>
inline Hfloat integral(const Hfloat& x, integral_mode mode) {
	constexpr unsigned fbits = Hfloat::fbits;
	if (x.iszero()) return Hfloat(0);
	bool s{ false };
	int e{ 0 };
	typename Hfloat::frac_t f;
	x.decode_normalized(s, e, f);
	const int q = 4 * e - static_cast<int>(fbits);
	if (q >= 0) return x;                                           // already an integer
	const unsigned dropped = static_cast<unsigned>(-q);
	hfloat_detail::wide<fbits + 4u> g = f.template resize<fbits + 4u>();
	const bool half = g.test(dropped - 1u);                         // the bit of weight 1/2
	const bool fraction = g.shr(dropped);
	bool up = false;
	switch (mode) {
	case integral_mode::trunc: up = false; break;
	case integral_mode::floor: up = s && fraction; break;
	case integral_mode::ceil:  up = !s && fraction; break;
	case integral_mode::round: up = half; break;                    // halfway cases away from zero
	}
	if (up) g.add(hfloat_detail::wide<fbits + 4u>::from_u64(1));
	if (g.iszero()) return Hfloat(0);
	Hfloat r;
	r.assign_truncated(s, g, 0);
	return r;
}

} // namespace hfloat_kernel

// Truncate value by rounding toward zero, returning the nearest integral value that is not larger in magnitude than x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> trunc(hfloat<ndigits, es, bt> x) {
	return hfloat_kernel::integral(x, hfloat_kernel::integral_mode::trunc);
}

// Round to nearest: returns the integral value that is nearest to x, with halfway cases rounded away from zero
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> round(hfloat<ndigits, es, bt> x) {
	return hfloat_kernel::integral(x, hfloat_kernel::integral_mode::round);
}

// Round x downward, returning the largest integral value that is not greater than x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> floor(hfloat<ndigits, es, bt> x) {
	return hfloat_kernel::integral(x, hfloat_kernel::integral_mode::floor);
}

// Round x upward, returning the smallest integral value that is greater than x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> ceil(hfloat<ndigits, es, bt> x) {
	return hfloat_kernel::integral(x, hfloat_kernel::integral_mode::ceil);
}

}} // namespace sw::universal
