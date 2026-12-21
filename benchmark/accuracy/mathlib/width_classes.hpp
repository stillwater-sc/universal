#pragma once
// width_classes.hpp: the types of the width-class mathlib benchmark (#2277)
//
// The width-class benchmark compares number systems that spend the same number of bits. A class
// is a width; every type in it encodes a value in exactly that many bits. Fifteen classes:
//   standard widths: 4, 8, 16, 32, 64, 128, 256
//   embedded widths: 10, 12, 14, 20, 24, 28, 40, 48
//
// The parameter rules, decided on #2277 (2026-12-19), with #2164's decisions carried over:
//   cfloat<n, es>     IEEE-754 layout with subnormals. es is IEEE's at the standard widths
//                     (16 -> 5, 32 -> 8, 64 -> 11, 128 -> 15, 256 -> 19; 8 -> 4, the e4m3
//                     split; 4 -> 2, the library's fp4). At an embedded width es is that of
//                     the nearest IEEE width at or above it: 10, 12, 14 -> 5; 20, 24, 28 -> 8;
//                     40, 48 -> 11. The type keeps that format's range and gives up precision.
//   posit<n, 2>       the 2022 posit standard, es = 2 at every width (#2164 A1)
//   takum<n, 3>       linear and logarithmic takums at the default rbits = 3 (#2164 A2);
//   takum_log<n, 3>   takum needs more than 5 bits and stops at 64, takum_log at 32 (below)
//   lns<n, 3n/4>      3/4 of the bits are fraction bits (#2164 A3), to 32 bits (below)
//   fixpnt<n, n/2>    half the bits are fraction bits, saturating (#2164 A4)
//   bposit<n, 6, 5>   the bounded posit's standard rs = 6, es = 5; it needs n > 12 and stops at 64
// and the fixed formats at their own width: bfloat16 at 16, float at 32, double at 64, dd and
// dd_cascade at 128, qd and qd_cascade at 256.
//
// The domain of a class (#2277, 2026-12-19): the magnitudes every floating-point type of the
// class holds, the intersection of their ranges. lns and fixpnt hold a fixed band (lns<8,6>
// spans 0.6 decades), so they do not narrow it: each is sampled on the part it holds.
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cstdint>
#include <type_traits>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/takum_log.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/fixpnt/fixpnt.hpp>
#include <universal/number/bposit/bposit.hpp>

namespace sw { namespace universal { namespace mathlib_benchmark { namespace width {

	// the fifteen classes, in the order the report lists them
	inline constexpr unsigned kClasses[] = { 4, 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48, 64, 128, 256 };

	// the smallest unsigned block that holds n bits, up to 64; wider types use 64-bit blocks
	template<unsigned n>
	using block_t = std::conditional_t<(n <= 8), std::uint8_t,
	                std::conditional_t<(n <= 16), std::uint16_t,
	                std::conditional_t<(n <= 32), std::uint32_t, std::uint64_t>>>;

	// the cfloat exponent rule above
	constexpr unsigned cfloat_es(unsigned n) {
		if (n <= 4) return 2;
		if (n <= 8) return 4;
		if (n < 20) return 5;
		if (n < 40) return 8;
		if (n < 128) return 11;
		if (n < 256) return 15;
		return 19;
	}

	template<unsigned n> using cfloat_w    = cfloat<n, cfloat_es(n), block_t<n>, true, false, false>;
	template<unsigned n> using posit_w     = posit<n, 2, block_t<n>>;
	template<unsigned n> using takum_w     = takum<n, 3, block_t<n>>;
	template<unsigned n> using takum_log_w = takum_log<n, 3, block_t<n>>;
	template<unsigned n> using lns_w       = lns<n, 3 * n / 4, block_t<n>>;
	template<unsigned n> using fixpnt_w    = fixpnt<n, n / 2, Saturate, block_t<n>>;
	template<unsigned n> using bposit_w    = bposit<n, 6, 5, block_t<n>>;

	// 4 bits: the library's fp4 keeps the all-ones exponent for values, as OCP's e2m1 does
	// (the microfloat e2m1 has no sqrt, exp or log); it stands in for cfloat_w<4>
	using cfloat4 = fp4;

	// where a family stops, and why: the driver lists these as skipped
	constexpr bool has_takum(unsigned n)     { return n > 5 && n <= 64; }
	// takum_log and lns reach the reference exactly since #2282 (their l, then efloat's exp or
	// exp2): through double they stopped at 32 bits, where the 2^-53 rounding of an input near 1
	// reached the last bits of its log. takum_log stops where the takum family does, and lns
	// where its scaling factor 2^rbits outgrows 64 bits: lns<n, 3n/4> to n = 85, so 64 here.
	constexpr bool has_takum_log(unsigned n) { return n > 5 && n <= 64; }
	constexpr bool has_lns(unsigned n)       { return 3 * n / 4 < 64; }
	constexpr bool has_bposit(unsigned n)    { return n > 12 && n <= 64; }

}}}}  // namespace sw::universal::mathlib_benchmark::width
