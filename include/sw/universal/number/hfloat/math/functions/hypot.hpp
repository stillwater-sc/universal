#pragma once
// hypot.hpp: hypotenuse functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// hypot is the exact root truncated to ndigits hex digits, as every HFP result is (#2175).  It used
// to be hfloat(std::hypot(double(x), double(y))): hfp64's 56 and hfp128's 112 fraction bits were
// cut to 53, and the double result was rounded to nearest before it was truncated.
//
// Both squares are aligned to the smaller unit 2^qm and summed exactly, and one integer square
// root is truncated, as sqrt does: the root R of the scaled sum has at least fbits + 4 bits, so a
// hex-digit boundary of the result is a multiple of R's unit and the exact root truncates like R.
// There is no intermediate overflow.  As for every HFP result, the range error is the exponent's: a
// root at or past 16^emax saturates to maxpos with errno = ERANGE, while one between maxpos and
// 16^emax truncates to maxpos, its truncated value, without an error.
#include <cerrno>
#include <cstdint>
#include <universal/number/hfloat/math/hex_kernel.hpp>

namespace sw { namespace universal {

// hypotenuse function: sqrt(x^2 + y^2) without undue overflow or underflow
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> hypot(hfloat<ndigits, es, bt> x, hfloat<ndigits, es, bt> y) {
	using Hfloat = hfloat<ndigits, es, bt>;
	constexpr unsigned fbits = Hfloat::fbits;
	const Hfloat ax = x.isneg() ? -x : x;
	const Hfloat ay = y.isneg() ? -y : y;
	if (ay.iszero()) return ax.iszero() ? Hfloat(0) : hfloat_kernel::tiny_result(ax);   // no negative zero
	if (ax.iszero()) return hfloat_kernel::tiny_result(ay);
	// the smaller square is below a unit of the larger value's last digit when the leading bits are
	// more than fbits + 8 apart: the root lies in (big, big + unit) and truncates to big
	// the difference in long long: at es = 29 the top bits span 2^31, and int overflowed (#2204)
	const long long tx = hfloat_kernel::top_bit(ax);
	const long long ty = hfloat_kernel::top_bit(ay);
	if (tx - ty > static_cast<long long>(fbits) + 8) return ax;
	if (ty - tx > static_cast<long long>(fbits) + 8) return ay;
	using Eng = hfloat_kernel::engine<0, fbits>;
	using Int = blockbinary<(4u * fbits + 128u + 31u) / 32u * 32u, std::uint32_t, BinaryNumberType::Signed>;
	bool s{ false };
	int qx{ 0 }, qy{ 0 };
	Int Nx = hfloat_kernel::recast<Int>(hfloat_kernel::significand_of<Eng>(ax, s, qx));
	Int Ny = hfloat_kernel::recast<Int>(hfloat_kernel::significand_of<Eng>(ay, s, qy));
	const int qm = (qx < qy) ? qx : qy;
	Nx <<= qx - qm;                                                   // at most fbits + 12 bits
	Ny <<= qy - qm;
	Int S = Nx * Nx + Ny * Ny;                                         // (x^2 + y^2) 2^(-2 qm)
	// sqrt(S 2^(2h)) = sqrt(S) 2^h with at least fbits + 4 bits
	const int half = (hfloat_kernel::msb_of(S) + 1) / 2;
	const int h = (half < static_cast<int>(fbits) + 5) ? static_cast<int>(fbits) + 5 - half : 0;
	S <<= 2 * h;
	const Int R = hfloat_kernel::isqrt(S);
	return hfloat_kernel::chop<Hfloat>(false, qm - h, R);
}

}} // namespace sw::universal
