#pragma once
// hypot.hpp: hypotenuse for the bounded posit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Correctly rounded for every input (correctly_rounded.hpp), in every configuration whose
// range fits the quad-double engine, |scale| <= 600, and in efloat past it
// (efloat_engine.hpp, #2336).  Libm, then double-double (#2321), then quad-double, and where
// quad-double cannot decide, an exact comparison with the midpoints (wide::hypot_exact).
#include <cmath>
#include <universal/number/bposit/math/qd_kernels.hpp>

namespace sw { namespace universal {

namespace bposit_math {

// the quad-double result where it decides the rounding; otherwise the exact decision. from_qd's
// last stage takes an undecided result for a midpoint, but a hypot can lie off one by less than
// 2^-170: sqrt(4194303^2 + 4096^2 + z^2) for a tiny z (#2336)
template<typename BP>
BP hypot_from_qd(const qd& h, const BP& x, const BP& y, const BP& z) {
	if (h[0] == 0.0) return BP(0);
	if (auto r = decide<BP>(h, qd(std::ldexp(std::fabs(h[0]), qd_error_exponent)))) return *r;
	return wide::hypot_exact(x, y, z);
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> hypot(const bposit<nbits, rs, es, bt>& x, const bposit<nbits, rs, es, bt>& y) {
	using BP = bposit<nbits, rs, es, bt>;
	if (x.isnar() || y.isnar()) return BP(SpecificValue::nar);
	if constexpr (!qd_engine<BP>) { return wide::hypot_exact(x, y, BP(0)); }
	else {
		if constexpr (E == engine::libm_then_qd && BPOSIT_MATH_FAST_PATH && exact_in_double<BP>) {
			if (auto r = from_libm<BP>(std::hypot(double(x), double(y)))) return *r;
		}
		if constexpr (E != engine::qd_only && BPOSIT_MATH_DD_PASS) {
			if (auto r = from_dd<BP>(hypot_dd(to_dd(x), to_dd(y)))) return *r;
		}
		return hypot_from_qd<BP>(hypot_qd(to_qd(x), to_qd(y)), x, y, BP(0));
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> hypot(const bposit<nbits, rs, es, bt>& x, const bposit<nbits, rs, es, bt>& y, const bposit<nbits, rs, es, bt>& z) {
	using BP = bposit<nbits, rs, es, bt>;
	if (x.isnar() || y.isnar() || z.isnar()) return BP(SpecificValue::nar);
	if constexpr (!qd_engine<BP>) { return wide::hypot_exact(x, y, z); }
	else {
		if constexpr (E == engine::libm_then_qd && BPOSIT_MATH_FAST_PATH && exact_in_double<BP>) {
			if (auto r = from_libm<BP>(std::hypot(double(x), double(y), double(z)))) return *r;
		}
		if constexpr (E != engine::qd_only && BPOSIT_MATH_DD_PASS) {
			if (auto r = from_dd<BP>(hypot_dd(to_dd(x), to_dd(y), to_dd(z)))) return *r;
		}
		return hypot_from_qd<BP>(hypot_qd(to_qd(x), to_qd(y), to_qd(z)), x, y, z);
	}
}

} // namespace bposit_math

// sqrt(x^2 + y^2) without intermediate overflow; NaR if either argument is NaR
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> hypot(const bposit<nbits, rs, es, bt>& x, const bposit<nbits, rs, es, bt>& y) { return bposit_math::hypot<bposit_math::engine::libm_then_qd>(x, y); }

// sqrt(x^2 + y^2 + z^2)
template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> hypot(const bposit<nbits, rs, es, bt>& x, const bposit<nbits, rs, es, bt>& y, const bposit<nbits, rs, es, bt>& z) { return bposit_math::hypot<bposit_math::engine::libm_then_qd>(x, y, z); }

}} // namespace sw::universal
