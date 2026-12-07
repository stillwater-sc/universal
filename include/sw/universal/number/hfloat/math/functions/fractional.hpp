#pragma once
// fractional.hpp: fractional functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// fmod and remainder are exact and hex-native (#2175).  They used to be
// hfloat(std::fmod(double(x), double(y))): 53 bits, so hfp64's 56 and hfp128's 112 fraction bits
// were cut first, and fmod(16^30 + 1, 7) took the remainder of 16^30.
//
// The result x - n y is a multiple of 2^min(qx, qy), the smaller of the two units, and smaller
// than |y| (and than |x| when qx < qy), so it is representable: it is computed exactly on the
// significands, with the exponent gap reduced by 2^g mod |y|, by squaring.  Only a result below
// the smallest normal is not representable: HFP has no subnormals, so it is zero, with ERANGE.
//
// HFP has no NaN: y = 0 returns zero with errno = EDOM, the value the conversion of the double
// NaN gave before.
#include <cerrno>
#include <cstdint>
#include <universal/number/hfloat/math/hex_kernel.hpp>

namespace sw { namespace universal {

namespace hfloat_kernel {

// |x| mod (mult |y|) for nonzero x and y, as an integer R in units of 2^rq, with Y = |y| in the
// same units.  mult is 1 for fmod and 2 for remainder, which also needs the parity of the
// quotient.  Y is zero when |x| < |y| / 16 by its exponent: then R = |x| and the quotient is 0.
template<typename Hfloat, typename Int>
inline void reduce_mod(const Hfloat& x, const Hfloat& y, unsigned mult, Int& R, Int& Y, int& rq) {
	using Eng = engine<0, Hfloat::fbits>;
	bool sx{ false }, sy{ false };
	int qx{ 0 }, qy{ 0 };
	const Int Nx = recast<Int>(significand_of<Eng>(x, sx, qx));
	const Int Ny = recast<Int>(significand_of<Eng>(y, sy, qy));
	const Int k(static_cast<long long>(mult));
	if (qx >= qy) {
		// x = Nx 2^(qx - qy) in units of 2^qy: (Nx mod m) (2^g mod m) mod m, m = mult Ny
		const Int m = k * Ny;
		const unsigned long long g = static_cast<unsigned long long>(static_cast<long long>(qx) - qy);
		R = ((Nx % m) * pow2_mod(g, m)) % m;
		Y = Ny;
		rq = qy;
	}
	else {
		const long long g = static_cast<long long>(qy) - qx;
		rq = qx;
		if (g > static_cast<long long>(Hfloat::fbits) + 4) {
			// |x| < 2^(qx + fbits) <= 2^(qy - 5) < |y| / 16: the quotient is 0, R = |x|.  Y is not
			// formed: it would not fit, and the callers only compare R with Y / 2.
			R = Nx;
			Y = Int(0);
			return;
		}
		Y = Ny;
		Y <<= static_cast<int>(g);
		R = Nx % (k * Y);
	}
}

} // namespace hfloat_kernel

// floating-point remainder of the division operation x/y: x - n y, n = trunc(x / y), exactly,
// with the sign of x
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> fmod(hfloat<ndigits, es, bt> x, hfloat<ndigits, es, bt> y) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (y.iszero()) { errno = EDOM; return Hfloat(0); }
	if (x.iszero()) return x;
	using Int = blockbinary<(2u * Hfloat::fbits + 96u + 31u) / 32u * 32u, std::uint32_t, BinaryNumberType::Signed>;
	Int R, Y;
	int rq{ 0 };
	hfloat_kernel::reduce_mod(x, y, 1, R, Y, rq);
	return hfloat_kernel::chop<Hfloat>(x.isneg(), rq, R);
}

// IEEE remainder of the division operation x/y: x - n y, n the integer nearest x / y, ties to
// even, exactly; |result| <= |y| / 2
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> remainder(hfloat<ndigits, es, bt> x, hfloat<ndigits, es, bt> y) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (y.iszero()) { errno = EDOM; return Hfloat(0); }
	if (x.iszero()) return x;
	using Int = blockbinary<(2u * Hfloat::fbits + 96u + 31u) / 32u * 32u, std::uint32_t, BinaryNumberType::Signed>;
	Int R, Y;
	int rq{ 0 };
	hfloat_kernel::reduce_mod(x, y, 2, R, Y, rq);
	const bool sx = x.isneg();
	if (Y.iszero()) return hfloat_kernel::chop<Hfloat>(sx, rq, R);     // |x| < |y| / 16
	bool odd = false;                                                    // trunc(|x| / |y|) odd
	if (!(R < Y)) { R -= Y; odd = true; }
	const Int twoR = R + R;
	if (Y < twoR || (twoR == Y && odd)) return hfloat_kernel::chop<Hfloat>(!sx, rq, Y - R);
	return hfloat_kernel::chop<Hfloat>(sx, rq, R);
}

}} // namespace sw::universal
