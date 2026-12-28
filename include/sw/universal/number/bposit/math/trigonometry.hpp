#pragma once
// trigonometry.hpp: trigonometric functions for the bounded posit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Correctly rounded for every input (correctly_rounded.hpp), in every configuration whose
// range fits the quad-double engine, |scale| <= 600, and in efloat past it
// (efloat_engine.hpp, #2336).
//
// Angles are in radians.  sin, cos and tan reduce their argument exactly modulo pi/2
// (reduce_pio2.hpp), so they are correct up to maxpos.  asin and acos are NaR outside
// [-1, 1].  tan is finite at every b-posit: none is an odd multiple of pi/2.
//
// Each has a dd stage before qd (#2315).  sin, cos and tan reduce once, and the dd and qd stages
// evaluate on the same reduced argument.
#include <cmath>
#include <universal/number/bposit/math/qd_kernels.hpp>

namespace sw { namespace universal {

namespace bposit_math {

// Ziv for sin, cos and tan: libm, then one exact reduction x = (q + 4k) pi/2 + r, which the dd
// and the qd stage both evaluate from
template<engine E, typename B, typename Libm, typename DdKernel, typename Kernel>
B evaluate_pio2(const B& x, Libm libm, DdKernel dd_kernel, Kernel kernel) {
	if constexpr (E == engine::libm_then_qd && BPOSIT_MATH_FAST_PATH && exact_in_double<B>) {
		if (auto v = from_libm<B>(libm(double(x)))) return *v;
	}
	const auto [q, r] = reduce_pio2(x);
	if constexpr (E != engine::qd_only && BPOSIT_MATH_DD_PASS) {
		if (auto v = from_dd<B>(dd_kernel(q, r))) return *v;
	}
	return from_qd<B>(kernel(q, r));
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> sin(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::sin(wide::argument(x, W)); }); }
	else {
		if (x.isnar() || x.iszero()) return x;
		return evaluate_pio2<E>(x, [](double v) { return std::sin(v); },
		                        [](int q, const qd& r) { dd s, c; sincos_dd(q, r, s, c); return s; },
		                        [](int q, const qd& r) { qd s, c; sincos_qd(q, r, s, c); return s; });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> cos(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::cos(wide::argument(x, W)); }); }
	else {
		if (x.isnar()) return x;
		return evaluate_pio2<E>(x, [](double v) { return std::cos(v); },
		                        [](int q, const qd& r) { dd s, c; sincos_dd(q, r, s, c); return c; },
		                        [](int q, const qd& r) { qd s, c; sincos_qd(q, r, s, c); return c; });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> tan(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::tan(wide::argument(x, W)); }); }
	else {
		if (x.isnar() || x.iszero()) return x;
		return evaluate_pio2<E>(x, [](double v) { return std::tan(v); },
		                        [](int q, const qd& r) { dd s, c; sincos_dd(q, r, s, c); return s / c; },
		                        [](int q, const qd& r) { qd s, c; sincos_qd(q, r, s, c); return s / c; });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> asin(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::asin(wide::argument(x, W)); }); }
	else {
		if (x.isnar() || x.iszero()) return x;
		if (abs(x) > BP(1)) return BP(SpecificValue::nar);
		if (abs(x) == BP(1)) return from_qd<BP>(x.isneg() ? -qd_pi_2 : qd_pi_2);
		return evaluate_dd<E>(x, [](double v) { return std::asin(v); }, [&](const dd&) { return asin_dd(x); },
		                      [&](const qd&) { return asin_kernel(x); });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> acos(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::acos(wide::argument(x, W)); }); }
	else {
		if (x.isnar()) return x;
		if (abs(x) > BP(1)) return BP(SpecificValue::nar);
		if (x == BP(1)) return BP(0);
		if (x == BP(-1)) return from_qd<BP>(qd_pi);
		return evaluate_dd<E>(x, [](double v) { return std::acos(v); }, [&](const dd&) { return acos_dd(x); },
		                      [&](const qd&) { return acos_kernel(x); });
	}
}

template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> atan(const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) { return wide::evaluate<BP>([&](unsigned W) { return sw::universal::atan(wide::argument(x, W)); }); }
	else {
		if (x.isnar() || x.iszero()) return x;
		return evaluate_dd<E>(x, [](double v) { return std::atan(v); }, [](const dd& xd) { return sw::universal::atan(xd); },
		                      [](const qd& xq) { return sw::universal::atan(xq); });
	}
}

// the angle of the point (x, y), in [-pi, pi]; atan2(0, 0) is 0, as in libm
template<engine E, unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> atan2(const bposit<nbits, rs, es, bt>& y, const bposit<nbits, rs, es, bt>& x) {
	using BP = bposit<nbits, rs, es, bt>;
	if (x.isnar() || y.isnar()) return BP(SpecificValue::nar);
	if constexpr (!qd_engine<BP>) {
		const BP r = wide::evaluate<BP>([&](unsigned W) { return sw::universal::atan2(wide::argument(y, W), wide::argument(x, W)); });
		return wide::atan2_midpoint(y, x, r);
	}
	else {
		if (y.iszero()) return x.isneg() ? from_qd<BP>(qd_pi) : BP(0);
		if (x.iszero()) return from_qd<BP>(y.isneg() ? -qd_pi_2 : qd_pi_2);
		// |y / x| < 2^-84. At scale gaps of -85 and -86 the qd result cannot be told from a midpoint
		// either, and the engine rounded an exact-midpoint ratio to even, not toward zero (#2324)
		if (x.ispos() && y.scale() - x.scale() < -84) return atan2_tiny(y, x);
		return evaluate_dd<E>(y, x, [](double a, double b) { return std::atan2(a, b); },
		                      [](const dd& a, const dd& b) { return sw::universal::atan2(a, b); },
		                      [](const qd& a, const qd& b) { return sw::universal::atan2(a, b); });
	}
}

} // namespace bposit_math

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> sin(const bposit<nbits, rs, es, bt>& x) { return bposit_math::sin<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> cos(const bposit<nbits, rs, es, bt>& x) { return bposit_math::cos<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> tan(const bposit<nbits, rs, es, bt>& x) { return bposit_math::tan<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> asin(const bposit<nbits, rs, es, bt>& x) { return bposit_math::asin<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> acos(const bposit<nbits, rs, es, bt>& x) { return bposit_math::acos<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> atan(const bposit<nbits, rs, es, bt>& x) { return bposit_math::atan<bposit_math::engine::libm_then_qd>(x); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> atan2(const bposit<nbits, rs, es, bt>& y, const bposit<nbits, rs, es, bt>& x) { return bposit_math::atan2<bposit_math::engine::libm_then_qd>(y, x); }

}} // namespace sw::universal
