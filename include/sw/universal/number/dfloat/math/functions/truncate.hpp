#pragma once
// truncate.hpp: rounding to an integral value for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Exact, in decimal (#2166): these used to round-trip through double, which lost the digits of
// decimal64 and decimal128 past the 16th, so trunc(decimal128 1234567890123456789.5) was not
// 1234567890123456789.  The integer part is now cut from the significand directly, and the
// result takes the preferred exponent 0 of IEEE 754-2008 roundToIntegral.

#include <universal/number/dfloat/math/decimal_kernel.hpp>

namespace sw { namespace universal {

namespace dfloat_kernel {

enum class integral_mode { trunc, floor, ceil, round };

template<typename Dfloat>
inline Dfloat integral(const Dfloat& x, integral_mode mode) {
	if (x.isnan()) return quiet_nan<Dfloat>();                // a signaling NaN too, as through double
	if (x.isinf() || x.iszero()) return x;
	using Sig = typename Dfloat::significand_t;
	bool s{ false };
	int q{ 0 };
	Sig sig;
	x.unpack(s, q, sig);
	if (q >= 0) return x;                                    // already an integer
	Sig ip(0);
	bool up{ false };
	if (static_cast<unsigned>(-q) > Dfloat::ndigits) {
		// |x| < 0.1: the integer part is 0 and the fraction is nonzero
		up = (mode == integral_mode::floor && s) || (mode == integral_mode::ceil && !s);
	}
	else {
		const Sig p = Dfloat::pow10_s(static_cast<unsigned>(-q));
		ip = sig / p;
		const Sig rem = sig % p;
		switch (mode) {
		case integral_mode::trunc: break;
		case integral_mode::floor: up = s && !rem.iszero(); break;
		case integral_mode::ceil:  up = !s && !rem.iszero(); break;
		case integral_mode::round: up = !(Sig(2) * rem < p); break;    // half away from zero
		}
	}
	if (up) ip += Sig(1);
	typename Dfloat::wide_significand_t w;
	w.assign(ip);
	Dfloat r;
	r.round_to_nearest(s, 0, w, false);                      // a zero keeps the sign: trunc(-0.5) is -0
	return r;
}

} // namespace dfloat_kernel

// truncate towards zero: trunc(x)
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> trunc(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat_kernel::integral(x, dfloat_kernel::integral_mode::trunc);
}

// round to nearest, halfway cases away from zero: round(x)
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> round(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat_kernel::integral(x, dfloat_kernel::integral_mode::round);
}

// round towards negative infinity: floor(x)
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> floor(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat_kernel::integral(x, dfloat_kernel::integral_mode::floor);
}

// round towards positive infinity: ceil(x)
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> ceil(dfloat<ndigits, es, Encoding, bt> x) {
	return dfloat_kernel::integral(x, dfloat_kernel::integral_mode::ceil);
}

}} // namespace sw::universal
