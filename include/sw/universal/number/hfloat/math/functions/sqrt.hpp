#pragma once
// sqrt.hpp: sqrt functions for IBM System/360 hexadecimal floating-point hfloats
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// sqrt is the exact root truncated to ndigits hex digits, as every HFP result is (#2167). It used
// to be hfloat(std::sqrt(double(a))): 53 bits, so hfp128 kept 16 of its 34 digits.
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <universal/internal/limbs/limb_kernels.hpp>

namespace sw { namespace universal {

// square root of x
//
// x = f 2^q with q = 4e - fbits. The significand is shifted left by sh bits, sh chosen so that
// q - sh is even and the radicand fills 2n 64-bit limbs with one of its top two bits set; then
// R = floor(sqrt(f 2^sh)) has 64 n >= fbits + 4 bits, and sqrt(x) = sqrt(f 2^sh) 2^((q - sh)/2).
// A hex-digit boundary of the result is a multiple of R's unit, so the root and its floor R
// truncate to the same hfloat: no guard digits, no iteration.
//
// HFP has no NaN: a negative argument throws hfloat_negative_sqrt_arg when
// HFLOAT_THROW_ARITHMETIC_EXCEPTION is set, and otherwise sets errno = EDOM and returns zero.
template<unsigned ndigits, unsigned es, typename bt>
hfloat<ndigits, es, bt> sqrt(const hfloat<ndigits, es, bt>& a) {
	using Hfloat = hfloat<ndigits, es, bt>;
	if (a.iszero()) return Hfloat(0);
	if (a.isneg()) {
#if HFLOAT_THROW_ARITHMETIC_EXCEPTION
		throw hfloat_negative_sqrt_arg();
#else
		errno = EDOM;
		return Hfloat(0);
#endif
	}
	using limb_t = limb_kernels::limb_t;
	constexpr unsigned fbits = Hfloat::fbits;
	constexpr std::size_t n = (fbits + 4u + 63u) / 64u;          // limbs of the root
	constexpr unsigned rbits = 128u * static_cast<unsigned>(n);  // bits of the radicand
	bool s{ false };
	int e{ 0 };
	typename Hfloat::frac_t f;
	a.decode_normalized(s, e, f);
	const int q = 4 * e - static_cast<int>(fbits);
	int sh = static_cast<int>(rbits) - 1 - f.msb();
	if (((q - sh) & 1) != 0) --sh;
	hfloat_detail::wide<rbits> radicand = f.template resize<rbits>();
	radicand.shl(static_cast<unsigned>(sh));
	limb_t np[2 * n]{};
	for (std::size_t i = 0; i < 2 * n; ++i) {
		np[i] = static_cast<limb_t>(radicand.w[2 * i]) | (static_cast<limb_t>(radicand.w[2 * i + 1]) << 32);
	}
	limb_t sp[n]{};
	limb_t scratch[limb_kernels::sqrt_scratch_limbs(n)]{};
	limb_kernels::sqrtrem(sp, np, n, scratch);
	hfloat_detail::wide<64u * static_cast<unsigned>(n)> root;
	for (std::size_t i = 0; i < n; ++i) {
		root.w[2 * i] = static_cast<std::uint32_t>(sp[i]);
		root.w[2 * i + 1] = static_cast<std::uint32_t>(sp[i] >> 32);
	}
	Hfloat r;
	r.assign_truncated(false, root, (q - sh) / 2);
	return r;
}

}} // namespace sw::universal
