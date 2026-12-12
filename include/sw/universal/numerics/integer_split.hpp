#pragma once
// integer_split.hpp: a 64-bit integer as an exact sum of two doubles
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
#include <cstdint>

namespace sw { namespace universal {

	// The multi-double types (dd, qd, dd_cascade, td_cascade, qd_cascade) hold every 64-bit integer
	// exactly in two limbs. Their integer constructors stored double(v) alone, or formed the
	// remainder in integer arithmetic that overflows when double(v) rounds up to 2^63 or 2^64:
	// dd(2^53 + 1) was 2^53, and dd(2^64 - 1) was 2^64 (#2205).
	//
	// The two 32-bit halves are each a double, and hi * 2^32 keeps its low 32 bits zero, so
	// |hi * 2^32| >= |lo| whenever hi is nonzero and a fast two-sum joins them exactly.
	struct integer_split_limbs {
		double high;
		double low;
	};

	constexpr integer_split_limbs split_unsigned_integer(std::uint64_t v) noexcept {
		const double h = static_cast<double>(v >> 32) * 4294967296.0;   // exact: 32 bits times 2^32
		const double l = static_cast<double>(v & 0xFFFF'FFFFull);        // exact: 32 bits
		const double s = h + l;
		return { s, l - (s - h) };
	}

	constexpr integer_split_limbs split_signed_integer(std::int64_t v) noexcept {
		// the magnitude in unsigned arithmetic, which is defined for INT64_MIN as well
		const std::uint64_t m = (v < 0) ? (0ull - static_cast<std::uint64_t>(v)) : static_cast<std::uint64_t>(v);
		integer_split_limbs r = split_unsigned_integer(m);
		if (v < 0) { r.high = -r.high; r.low = -r.low; }
		return r;
	}

}} // namespace sw::universal
