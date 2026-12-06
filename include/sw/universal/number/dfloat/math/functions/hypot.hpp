#pragma once
// hypot.hpp: hypotenuse function for decimal floating-point dfloat
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// hypot is correctly rounded and decimal-native (#2172).  It used to be
// dfloat(std::hypot(double(x), double(y))): 16 digits and double's range.
//
// x = Nx 10^qx and y = Ny 10^qy are aligned to q = min(qx, qy), and the sum of their squares
// S 10^(2q) is formed exactly in integers.  Its integer root F, scaled to ndigits + 2 digits or
// more, and the remainder S - F^2 as a sticky digit, round the true root once, to nearest, ties to
// even, as dfloat::square_root does.  The exponent stays out of the integers, so nothing overflows
// or underflows on the way: only the result can, to inf (ERANGE) or toward 0.
#include <cerrno>
#include <universal/number/dfloat/math/decimal_kernel.hpp>

namespace sw { namespace universal {

// hypotenuse function: sqrt(x*x + y*y) without undue overflow or underflow
template<unsigned ndigits, unsigned es, DecimalEncoding Encoding, typename bt>
dfloat<ndigits, es, Encoding, bt> hypot(dfloat<ndigits, es, Encoding, bt> x, dfloat<ndigits, es, Encoding, bt> y) {
	using Dfloat = dfloat<ndigits, es, Encoding, bt>;
	if (x.isinf() || y.isinf()) return Dfloat(SpecificValue::infpos);   // also when the other is NaN
	if (x.isnan() || y.isnan()) return dfloat_kernel::quiet_nan<Dfloat>();
	if (x.iszero()) return abs(y);
	if (y.iszero()) return abs(x);

	// the aligned significands have at most 3 ndigits + 2 digits (the gap is bounded below), their
	// squares 6 ndigits + 4, and the radicand is scaled to 2 ndigits + 5 digits or more
	using Int = dfloat_kernel::decimal_int<6 * ndigits + 16>;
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
	const long long tx = static_cast<long long>(qx) + dfloat_kernel::digits_of(Nx) - 1;   // 10^tx <= |x|
	const long long ty = static_cast<long long>(qy) + dfloat_kernel::digits_of(Ny) - 1;
	// one argument below 10^-(ndigits + 2) of the other: the root exceeds the larger by less than
	// 10^-(2 ndigits + 4) of it, far below half a unit, so it rounds to the larger, exactly
	if (tx - ty > static_cast<long long>(ndigits) + 2) return abs(x);
	if (ty - tx > static_cast<long long>(ndigits) + 2) return abs(y);

	const int q = (qx < qy) ? qx : qy;
	const Int Ax = Nx * dfloat_kernel::pow10_of<Int>(static_cast<unsigned>(qx - q));
	const Int Ay = Ny * dfloat_kernel::pow10_of<Int>(static_cast<unsigned>(qy - q));
	Int S = Ax * Ax + Ay * Ay;                                           // x^2 + y^2 = S 10^(2q)
	int t = 0;                                                           // S 10^(2t): F >= ndigits + 2 digits
	const unsigned sd = dfloat_kernel::digits_of(S);
	while (sd + 2 * static_cast<unsigned>(t) < 2 * ndigits + 5) ++t;
	if (t > 0) S *= dfloat_kernel::pow10_of<Int>(2 * static_cast<unsigned>(t));
	Int F = dfloat_kernel::isqrt(S);
	const bool exact = (F * F == S);
	Dfloat r;
	if (exact) {
		// an exact root, hypot(3, 4) = 5, keeps the quantum q of the finer argument where it can
		int e = q - t;
		const Int ten(10);
		while (e < q && (F % ten).iszero()) { F /= ten; ++e; }
		r = dfloat_kernel::round_to<Dfloat>(false, e, F);
	}
	else {
		// a sticky digit below F's last: F has ndigits + 2 digits, so the rounding digit is F's
		r = dfloat_kernel::round_to<Dfloat>(false, q - t - 1, F * Int(10) + Int(1));
	}
	if (r.isinf()) errno = ERANGE;
	return r;
}

}} // namespace sw::universal
