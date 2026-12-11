#pragma once
// ieee754_clang.hpp: clang-specific manipulation functions for IEEE-754 native types
//
// Copyright (C) 2017-2023 Stillwater Supercomputing, Inc.
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.

#if defined(__clang__)
/* Clang/LLVM. ---------------------------------------------- */

#include <cfloat>   // LDBL_MANT_DIG
#include <limits>

namespace sw { namespace universal {

// IEEE-754 specializations for Clang
//
template<>
class ieee754_parameter<float> {
public:
	static constexpr int      nbits    = 32;
	static constexpr uint64_t smask    = 0x8000'0000ull;
	static constexpr int      ebits    = 8;
	static constexpr int      bias     = 127;
	static constexpr uint64_t emask    = 0x7F80'0000ull;
	static constexpr uint64_t eallset  = 0xFFull;
	static constexpr int      fbits    = 23;
	static constexpr uint64_t hmask    = 0x0080'0000ull;
	static constexpr uint64_t fmask    = 0x007F'FFFFull;
	static constexpr uint64_t hfmask   = 0x00FF'FFFFull;
	static constexpr uint64_t fmsb     = 0x0040'0000ull;
	static constexpr uint64_t qnanmask = 0x7FC0'0000ull;
	static constexpr uint64_t snanmask = 0x7FA0'0000ull;
	static constexpr float    minNormal       = 1.1754943508222875079687365372222e-38f; // == 2^-126
	static constexpr float    minSubnormal    = 1.4012984643248170709237295832899e-45f; // == 2^-149
	static constexpr int      minNormalExp    = -126;
	static constexpr int      minSubnormalExp = -149;
};

template<>
class ieee754_parameter<double> {
public:
	static constexpr int      nbits    = 64;
	static constexpr uint64_t smask    = 0x8000'0000'0000'0000ull;
	static constexpr int      ebits    = 11;
	static constexpr int      bias     = 1023;
	static constexpr uint64_t emask    = 0x7FF0'0000'0000'0000ull;
	static constexpr uint64_t eallset  = 0x7FF;
	static constexpr int      fbits    = 52;
	static constexpr uint64_t hmask    = 0x0010'0000'0000'0000ull;
	static constexpr uint64_t fmask    = 0x000F'FFFF'FFFF'FFFFull;
	static constexpr uint64_t hfmask   = 0x001F'FFFF'FFFF'FFFFull;
	static constexpr uint64_t fmsb     = 0x0008'0000'0000'0000ull;
	static constexpr uint64_t qnanmask = 0x7FF8'0000'0000'0000ull;
	static constexpr uint64_t snanmask = 0x7FF4'0000'0000'0000ull;
	static constexpr double   minNormal       = 2.2250738585072013830902327173324e-308; // == 2^-1022
	static constexpr double   minSubnormal    = 4.9406564584124654417656879286220e-324; // == 2^-1074
	static constexpr int      minNormalExp    = -1022;
	static constexpr int      minSubnormalExp = -1074;
};

// long double: chosen by the format (LDBL_MANT_DIG), not the architecture. These used to be
// specialized for x86-64 and ARM only, so clang on POWER and RISC-V got the all-zero primary
// template (bias 0: cfloat<32,8>(1.5L) was inf), and the fallback static_assert passed, because a
// string literal is true (#2203).
#if LDBL_MANT_DIG == 53
// long double == double (Apple Clang on macOS aarch64, clang-cl)
template<>
class ieee754_parameter<long double> {
public:
	static constexpr int      nbits    = 64;
	static constexpr uint64_t smask    = 0x8000'0000'0000'0000ull;
	static constexpr int      ebits    = 11;
	static constexpr int      bias     = 1023;
	static constexpr uint64_t emask    = 0x7FF0'0000'0000'0000ull;
	static constexpr uint64_t eallset  = 0x7FF;
	static constexpr int      fbits    = 52;
	static constexpr uint64_t hmask    = 0x0010'0000'0000'0000ull;
	static constexpr uint64_t fmask    = 0x000F'FFFF'FFFF'FFFFull;
	static constexpr uint64_t hfmask   = 0x001F'FFFF'FFFF'FFFFull;
	static constexpr uint64_t fmsb     = 0x0008'0000'0000'0000ull;
	static constexpr uint64_t qnanmask = 0x7FF8'0000'0000'0000ull;
	static constexpr uint64_t snanmask = 0x7FF4'0000'0000'0000ull;
	static constexpr double   minNormal       = 2.2250738585072013830902327173324e-308; // == 2^-1022
	static constexpr double   minSubnormal    = 4.9406564584124654417656879286220e-324; // == 2^-1074
	static constexpr int      minNormalExp    = -1022;
	static constexpr int      minSubnormalExp = -1074;
};

#elif (LDBL_MANT_DIG == 64) || (LDBL_MANT_DIG == 113) || (LDBL_MANT_DIG == 106)
// x87 80-bit extended (x86), and the formats whose fields extractFields() hands out in x87's
// shape, computed from the value (#1515): IEEE binary128 (aarch64 Linux, RISC-V) and IBM
// double-double (POWER). Every caller carries the fraction in a uint64_t, and a 112-bit fraction
// field made them shift a uint64_t by 64 or more bits. The same parameters as gcc's.
template<>
class ieee754_parameter<long double> {
public:
	static constexpr int      nbits    = 80;
	static constexpr uint64_t smask    = 0x0000'0000'0000'8000ull; // mask for the top half
	static constexpr int      ebits    = 15;
	static constexpr int      bias     = 16383;
	static constexpr uint64_t emask    = 0x0000'0000'0000'7FFFull; // mask for the top half
	static constexpr uint64_t eallset  = 0x7FFF;
	static constexpr int      fbits    = 63;
	static constexpr uint64_t hmask    = 0x8000'0000'0000'0000ull; // mask for the bottom half
	static constexpr uint64_t fmask    = 0x7FFF'FFFF'FFFF'FFFFull; // mask for the bottom half
	static constexpr uint64_t hfmask   = 0xFFFF'FFFF'FFFF'FFFFull; // mask for the bottom half
	static constexpr uint64_t fmsb     = 0x8000'0000'0000'0000ull;
	static constexpr uint64_t qnanmask = 0x4000'0000'0000'0000ull; // the quiet bit, in the fraction field
	static constexpr uint64_t snanmask = 0x2000'0000'0000'0000ull; // canonical signalling payload, quiet bit clear
	// the format's own range, which differs from x87's: binary128 reaches 2^-16494, and IBM
	// double-double's normal range ends at 2^-969, where x87's 2^-16382 is 0 (#1515)
	static constexpr long double minNormal       = std::numeric_limits<long double>::min();
	static constexpr long double minSubnormal    = std::numeric_limits<long double>::denorm_min();
	static constexpr int         minNormalExp    = std::numeric_limits<long double>::min_exponent - 1;
	static constexpr int         minSubnormalExp = std::numeric_limits<long double>::min_exponent - std::numeric_limits<long double>::digits;
};

#else
#error "ieee754_clang.hpp: unsupported long double format (LDBL_MANT_DIG)"
#endif

}} // namespace sw::universal

#endif // CLANG/LLVM

