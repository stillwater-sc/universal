#pragma once
// aliases.hpp: the type configurations the mathlib benchmark compares (#2164)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The parameters are the decisions recorded on #2164 (2026-12-05):
//   A1 positN follows the 2022 posit standard, es = 2 at every width
//   A2 both the linear takum and the logarithmic takum_log, at the types' default rbits = 3
//   A3 lns carries 3/4 of its bits as fraction bits
//   A4 fixpnt saturates
//   A5 efloat and ereal are measured at full precision
#include <cstdint>
#include <universal/number/posit/posit.hpp>
#include <universal/number/takum/takum_log.hpp>
#include <universal/number/lns/lns.hpp>

namespace sw { namespace universal { namespace mathlib_benchmark {

	using posit8   = posit<  8, 2, std::uint8_t>;
	using posit16  = posit< 16, 2, std::uint16_t>;
	using posit32  = posit< 32, 2, std::uint32_t>;
	using posit64  = posit< 64, 2, std::uint64_t>;
	using posit128 = posit<128, 2, std::uint64_t>;
	using posit256 = posit<256, 2, std::uint64_t>;

	using takum8  = takum< 8, 3, std::uint8_t>;
	using takum16 = takum<16, 3, std::uint16_t>;
	using takum32 = takum<32, 3, std::uint32_t>;

	using takum_log8  = takum_log< 8, 3, std::uint8_t>;
	using takum_log16 = takum_log<16, 3, std::uint16_t>;
	using takum_log32 = takum_log<32, 3, std::uint32_t>;

	using lns8  = lns< 8,  6, std::uint8_t>;
	using lns12 = lns<12,  9, std::uint16_t>;
	using lns16 = lns<16, 12, std::uint16_t>;
	using lns24 = lns<24, 18, std::uint32_t>;
	using lns32 = lns<32, 24, std::uint32_t>;

}}}  // namespace sw::universal::mathlib_benchmark
