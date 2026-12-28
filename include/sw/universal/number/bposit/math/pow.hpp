#pragma once
// pow.hpp: power functions for the bounded posit
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// Correctly rounded for every input (correctly_rounded.hpp), in every configuration whose
// range fits the quad-double engine, and in efloat past it (efloat_engine.hpp, #2336).
//
// pow(x, y) with x != 0 is finite and nonzero, so it saturates.  pow(0, y) is 0 for y > 0,
// 1 for y = 0, and a pole (NaR) for y < 0.  A negative base needs an integer exponent, and
// the sign is negative for an odd one; any other negative base is a domain error, NaR.
// Unlike the other functions, pow has exact results and exact midpoints at ordinary
// arguments, pow(9, 0.5) = 3 and the squares of (p + 1) / 2-bit values; the engine's last
// step resolves both.
#include <cmath>
#include <limits>
#include <universal/number/bposit/math/qd_kernels.hpp>

namespace sw { namespace universal {

namespace bposit_math {

// y log x in double-double, for x > 0 and y exact: the range screen past double and the dd stage
// (#2315).  log_dd is within 2^-96 of log x, relative, so the product is within |y log x| 2^-96.
template<typename BP>
dd ylogx_dd(const dd& y, const BP& x) { return y * log_dd(to_dd(x)); }

// x^y past the quad-double engine's range (#2336), in efloat. yarg(W) is the exponent as an efloat,
// exact; parity is y's (-1: not an integer, 0: even, 1: odd) and ysign its sign (0 for y = 0).
// x^y with x != 0 is finite and nonzero, so an efloat overflow or underflow saturates.
template<typename BP, typename Y>
BP pow_wide(const BP& x, Y&& yarg, int parity, int ysign) {
	if (x.isnar()) return x;
	if (ysign == 0) return BP(1);
	if (x.iszero()) return (ysign > 0) ? BP(0) : BP(SpecificValue::nar);
	if (x.isneg() && parity < 0) return BP(SpecificValue::nar);
	if (x.isone()) return x;
	const bool negative = x.isneg() && parity == 1;
	const BP ax = abs(x);
	return wide::evaluate<BP>([&](unsigned W) {
		const wide::efloat_t v = sw::universal::pow(wide::argument(ax, W), yarg(W));
		return negative ? -v : v;
	}, wide::Saturation::both);
}

// x^y for an exact exponent: y as a quad-double, its parity (-1: not an integer, 0: even,
// 1: odd), and as a double, exact when y_exact is set
template<engine E, typename BP>
BP pow_exact(const BP& x, const qd& yq, int parity, double yd, bool y_exact) {
	if (x.isnar() || yq[0] != yq[0]) return BP(SpecificValue::nar);
	if (yq[0] == 0.0) return BP(1);
	if (x.iszero()) return (yq[0] > 0.0) ? BP(0) : BP(SpecificValue::nar);
	if (x.isneg() && parity < 0) return BP(SpecificValue::nar);
	if (x.isone()) return x;
	if (std::isinf(yd)) {                                             // pow(double) only: the limits
		const BP ax = abs(x);
		if (ax.isone()) return BP(1);
		return ((ax > BP(1)) == (yd > 0.0)) ? BP(SpecificValue::maxpos) : BP(SpecificValue::minpos);
	}
	if constexpr (!qd_engine<BP>) {
		// yd is exact here: pow(x, BP) takes pow_wide directly, since its y can lie past double
		auto yarg = [&](unsigned W) { wide::efloat_t e(yd); e.set_precision(W < 64u ? 64u : W); return e; };
		return pow_wide(x, yarg, parity, (yd > 0.0) ? 1 : -1);
	}
	else {
		const bool negative = x.isneg() && parity == 1;
		const BP ax = abs(x);
		const dd ydd(yq[0], yq[1]);                                   // y is exact in two limbs
		// log2 of the result, to screen the range.  In double it is good enough only when x is
		// exact in double: rounding x - 1 to double's grid is an absolute error in log2(x) that
		// |y| multiplies (#2299).  Wider types screen with the dd product y log x from the exact
		// x, which the dd stage then uses: its error, |z| 2^-96, is far inside the screen's
		// margin of 2.  Past double's range that product is inf or NaN, and its sign is the
		// sign of y * log(x), known exactly.
		dd z;
		double l2;
		if constexpr (exact_in_double<BP>) {
			l2 = yd * std::log2(double(ax));
		}
		else {
			z = ylogx_dd(ydd, ax);
			l2 = z.high() * 1.4426950408889634;
			if (!(std::fabs(l2) <= std::numeric_limits<double>::max())) {
				l2 = ((ax > BP(1)) == (yq[0] > 0.0)) ? std::numeric_limits<double>::infinity() : -std::numeric_limits<double>::infinity();
			}
		}
		if (above_range<BP>(l2)) return BP(negative ? SpecificValue::maxneg : SpecificValue::maxpos);
		if (below_range<BP>(l2)) return BP(negative ? SpecificValue::minneg : SpecificValue::minpos);
		if constexpr (exact_in_double<BP> && E == engine::libm_then_qd && BPOSIT_MATH_FAST_PATH) {
			if (y_exact) {
				if (auto r = from_libm<BP>(std::pow(double(x), yd))) return *r;
			}
		}
		// The dd stage (#2315).  log_dd is within 2^-96 of log x, relative, and y multiplies
		// that error: z = y log x is within |z| 2^-96 absolute, which exp turns into a relative
		// error.  The budget is scaled by 1 + |z|; |z| is below 140 inside the range.
		if constexpr (E != engine::qd_only && BPOSIT_MATH_DD_PASS) {
			if constexpr (exact_in_double<BP>) z = ylogx_dd(ydd, ax);
			const dd v = sw::universal::exp(z);
			if (auto r = from_dd<BP>(negative ? -v : v, 1.0 + std::fabs(z.high()))) return *r;
		}
		const qd v = sw::universal::exp(yq * log_kernel(ax));
		return from_qd<BP>(negative ? -v : v);
	}
}

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> pow(const bposit<nbits, rs, es, bt>& x, const bposit<nbits, rs, es, bt>& y) {
	using BP = bposit<nbits, rs, es, bt>;
	if constexpr (!qd_engine<BP>) {
		// past double's range y has no qd or double value
		if (y.isnar()) return y;
		auto yarg = [&](unsigned W) { return wide::argument(y, W < 64u ? 64u : W); };
		return pow_wide(x, yarg, integer_parity(y), y.iszero() ? 0 : (y.isneg() ? -1 : 1));
	}
	else return pow_exact<engine::libm_then_qd>(x, to_qd(y), integer_parity(y), double(y), exact_in_double<BP>);
}

} // namespace bposit_math

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> pow(const bposit<nbits, rs, es, bt>& x, const bposit<nbits, rs, es, bt>& y) { return bposit_math::pow(x, y); }

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> pow(const bposit<nbits, rs, es, bt>& x, int y) {
	return bposit_math::pow_exact<bposit_math::engine::libm_then_qd>(x, qd(static_cast<double>(y)), (y % 2 != 0) ? 1 : 0, static_cast<double>(y), true);
}

template<unsigned nbits, unsigned rs, unsigned es, typename bt>
bposit<nbits, rs, es, bt> pow(const bposit<nbits, rs, es, bt>& x, double y) {
	if (y != y) return bposit<nbits, rs, es, bt>(SpecificValue::nar);
	return bposit_math::pow_exact<bposit_math::engine::libm_then_qd>(x, qd(y), bposit_math::integer_parity(y), y, true);
}

}} // namespace sw::universal
