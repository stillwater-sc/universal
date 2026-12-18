#pragma once
// fractional.hpp: fractional functions for fixed-points
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#include <universal/number/fixpnt/math/truncate.hpp>   // trunc, for frac
namespace sw { namespace universal {

// fmod and remainder are exact on the encoding: both operands share one scale, so the remainder of
// their encodings is the remainder of their values. They went through double, which rounds operands
// past 53 bits: fmod(2^60 + 1, 3) in fixpnt<96,32> was 1, not 2 (#2258). A zero y follows operator%:
// fixpnt_divide_by_zero, or 0 when the throw is off.
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
constexpr fixpnt<nbits, rbits, arithmetic, bt> fmod(fixpnt<nbits, rbits, arithmetic, bt> x, fixpnt<nbits, rbits, arithmetic, bt> y) {
	return x % y;   // truncated quotient: the result has the sign of x, |result| < |y|
}

// x - n y with n the integer nearest x / y, ties to even: the fmod remainder r, moved by one y when
// |r| is more than half of |y|, or exactly half with an odd quotient
template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
constexpr fixpnt<nbits, rbits, arithmetic, bt> remainder(fixpnt<nbits, rbits, arithmetic, bt> x, fixpnt<nbits, rbits, arithmetic, bt> y) {
	using Fixpnt = fixpnt<nbits, rbits, arithmetic, bt>;
	Fixpnt r = x % y;
	if (y.iszero() || r.iszero()) return r;
	// one bit wider, so |y| of maxneg, 2 |r| and x - r all fit
	using Wide = blockbinary<nbits + 1, bt, BinaryNumberType::Signed>;
	Wide wr(r.bits()), wy(y.bits()), wx(x.bits());   // sign-extending
	Wide ar = wr, ay = wy;
	if (ar.isneg()) ar.twosComplement();
	if (ay.isneg()) ay.twosComplement();
	Wide twice = ar;
	twice += ar;
	bool step = ay < twice;
	if (!step && twice == ay) {
		Wide q = wx;
		q -= wr;   // an exact multiple of y
		q /= wy;
		step = q.test(0);   // odd quotient
	}
	if (step) {
		// r and y of one sign: r - y; of opposite signs: r + y. Neither overflows, as |r| < |y|.
		if (r.isneg() == y.isneg()) r -= y; else r += y;
	}
	return r;
}

template<unsigned nbits, unsigned rbits, bool arithmetic, typename bt>
fixpnt<nbits, rbits, arithmetic, bt> frac(fixpnt<nbits, rbits, arithmetic, bt> x) {
	// x - trunc(x), on the encoding: the fraction carries the sign of x, so frac(-2.5) is -0.5 (#2111)
	return x - trunc(x);
}


}} // namespace sw::universal
