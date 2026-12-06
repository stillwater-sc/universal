#pragma once
// fractional.hpp: fractional functions for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// fmod and remainder are exact and decimal-native (#2172).  They used to be
// dfloat(std::fmod(double(x), double(y))): 16 digits and double's range, so decimal128
// fmod(1e30 + 1, 7) took the remainder of 1e30.
//
// The result x - n y always fits ndigits digits: it is a multiple of 10^min(qx, qy), the smaller
// of the two quanta, and smaller than |y| (and than |x| when qx < qy).  So it is computed exactly
// on the significands, and the exponent gap is reduced with 10^g mod |y|, by squaring, so even a
// gap of decimal128's whole range takes a few dozen products.  The result keeps the quantum
// min(qx, qy), the preferred exponent of IEEE 754-2008.
#include <cerrno>
#include <universal/number/dfloat/math/decimal_kernel.hpp>

namespace sw { namespace universal {

namespace dfloat_kernel {

// The special values of fmod and remainder: NaN for a NaN, for an infinite x and for y = 0 (the
// last two EDOM), and x itself for an infinite y or a zero x.  Returns true when one applies.
template<typename Dfloat>
inline bool fmod_special(const Dfloat& x, const Dfloat& y, Dfloat& r) {
	if (x.isnan() || y.isnan()) { r = quiet_nan<Dfloat>(); return true; }
	if (x.isinf() || y.iszero()) { errno = EDOM; r = quiet_nan<Dfloat>(); return true; }
	if (y.isinf() || x.iszero()) { r = x; return true; }
	return false;
}

// |x| mod (mult |y|) for finite nonzero x and y, as an integer R in units of 10^rq, with
// Y = |y| in the same units.  mult is 1 for fmod and 2 for remainder, which also needs the
// parity of the quotient.
template<typename Dfloat, typename Int>
inline void reduce_mod(const Dfloat& x, const Dfloat& y, unsigned mult, Int& R, Int& Y, int& rq) {
	bool sx{ false }, sy{ false };
	int qx{ 0 }, qy{ 0 };
	typename Dfloat::significand_t xs, ys;
	x.unpack(sx, qx, xs);
	y.unpack(sy, qy, ys);
	Int Nx(0), Ny(0);
	for (unsigned i = 0; i < Dfloat::significand_t::nbits; ++i) {
		if (xs.at(i)) Nx.setbit(i, true);
		if (ys.at(i)) Ny.setbit(i, true);
	}
	const Int k(static_cast<long long>(mult));
	if (qx >= qy) {
		// x = Nx 10^(qx - qy) in units of 10^qy: (Nx mod m) (10^g mod m) mod m, m = mult Ny
		const Int m = k * Ny;
		const unsigned long long g = static_cast<unsigned long long>(static_cast<long long>(qx) - qy);
		R = ((Nx % m) * pow10_mod(g, m)) % m;
		Y = Ny;
		rq = qy;
	}
	else {
		const long long g = static_cast<long long>(qy) - qx;
		rq = qx;
		if (g > static_cast<long long>(Dfloat::ndigits) + 2) {
			// |x| < 10^(qx + ndigits) <= 10^(qy - 3) < |y| / 100: the quotient is 0, R = |x|.
			// Y is not formed: it would not fit, and the callers only compare R with Y / 2.
			R = Nx;
			Y = Int(0);
			return;
		}
		Y = Ny * pow10_of<Int>(static_cast<unsigned>(g));
		R = Nx % (k * Y);
	}
}

} // namespace dfloat_kernel

// floating-point remainder of the division operation x/y: x - n y, n = trunc(x / y), exactly;
// the sign of x, also for a zero result
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> fmod(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> y) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat r;
	if (dfloat_kernel::fmod_special(x, y, r)) return r;
	using Int = dfloat_kernel::decimal_int<2 * ndigits + 12>;
	Int R, Y;
	int rq{ 0 };
	dfloat_kernel::reduce_mod(x, y, 1, R, Y, rq);
	return dfloat_kernel::round_to<Dfloat>(x.isneg(), rq, R);
}

// IEEE remainder of the division operation x/y: x - n y, n the integer nearest x / y, ties to
// even, exactly; |result| <= |y| / 2, and a zero result has the sign of x
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> remainder(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> y) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	Dfloat r;
	if (dfloat_kernel::fmod_special(x, y, r)) return r;
	using Int = dfloat_kernel::decimal_int<2 * ndigits + 12>;
	Int R, Y;
	int rq{ 0 };
	dfloat_kernel::reduce_mod(x, y, 2, R, Y, rq);
	const bool sx = x.isneg();
	if (Y.iszero()) return dfloat_kernel::round_to<Dfloat>(sx, rq, R);   // |x| < |y| / 100
	bool odd = false;                                                     // trunc(|x| / |y|) odd
	if (!(R < Y)) { R -= Y; odd = true; }
	const Int twoR = R + R;
	if (Y < twoR || (twoR == Y && odd)) return dfloat_kernel::round_to<Dfloat>(!sx, rq, Y - R);
	return dfloat_kernel::round_to<Dfloat>(sx, rq, R);
}

}} // namespace sw::universal
