#pragma once
// efloat_engine.hpp: the correctly rounded b-posit functions past the quad-double engine's range (#2336)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The quad-double engine (correctly_rounded.hpp) needs the b-posit's range, and the 212 bits
// below it, inside double's normal range: |scale| <= 600. A configuration past it, such as
// bposit<32,6,8> whose range is 2^-1536 .. 2^1535, evaluated its functions in double until
// #2336, and double(x) is inf or 0 past |scale| ~1023: sqrt(2^1400) was NaR and sin(2^-1400) 0.
// These configurations now evaluate in efloat, whose range ends at 2^(2^62), so the argument
// and the result are exact or correctly rounded over the whole b-posit range.
//
// hypot is not left to the loop: hypot_exact below decides its near-ties exactly.
//
// evaluate() is posit's Ziv loop (posit/math/evaluate.hpp, #1855) on the b-posit side: f(W) is
// correctly rounded at W bits, so when y - 1 ulp and y + 1 ulp round to the same b-posit, so does
// the exact result. Otherwise W doubles, up to 8 times the first W, which carries 30 bits past the
// b-posit's fraction. An exact result (efloat raises no Inexact for it) is rounded as it is, ties to
// even, at once: a result on a tie point would never pass the test (#2323).
//
// from_efloat rounds once, through the b-posit's own encoder, from the efloat's top 64 bits and a
// sticky bit for the rest: a b-posit significand has at most 62 bits, so the guard and the rounding
// bit lie inside that word.
#include <cstddef>
#include <cstdint>
#include <utility>
#include <universal/number/efloat/efloat.hpp>
#include <universal/number/efloat/mathlib.hpp>

namespace sw { namespace universal { namespace bposit_math { namespace wide {

using efloat_t = efloat<4>;

// rounds efloat to nearest while it lives, and puts back efloat's rounding mode and status flags on
// every exit
class efloat_environment_guard {
public:
	efloat_environment_guard() noexcept : mode(efloat_rounding_mode), flags(get_efloat_exceptions()) {
		efloat_rounding_mode = RoundingMode::RoundToNearest;
	}
	~efloat_environment_guard() {
		efloat_rounding_mode = mode;
		set_efloat_exceptions(flags);
	}
	efloat_environment_guard(const efloat_environment_guard&) = delete;
	efloat_environment_guard& operator=(const efloat_environment_guard&) = delete;
private:
	RoundingMode  mode;
	std::uint32_t flags;
};

// What an efloat inf or 0 from a valid argument means: past efloat's range (2^(2^62)) an inf is an
// overflow and a 0 an underflow, which a b-posit saturates. Poles and domain errors are decided by
// the caller, or are an efloat NaN, which is NaR.
enum class Saturation {
	none,       // an efloat inf is a pole: NaR
	overflow,   // an efloat inf saturates at +-maxpos
	both        // and an efloat 0 at +-minpos: the function is never 0 here
};

// x, exactly, rounding at W bits from here on
template<typename BP>
efloat_t argument(const BP& x, unsigned W) {
	efloat_t e(0);
	if (x.isnar()) { e.setnan(); return e; }
	if (!x.iszero()) {
		const auto d = x.decode_fields();
		const efloat_t::limb_t r[1] = { ((std::uint64_t(1) << d.nf) | d.frac) << (63u - d.nf) };
		e.assign_rounded_limbs(d.negative, r, 1, d.scale, false, 2u);
	}
	e.set_precision(W);
	return e;
}

// v rounded once to the b-posit, saturating at minpos and maxpos; NaN and inf become NaR
template<typename BP, unsigned nlimbs>
BP& from_efloat(BP& p, const efloat<nlimbs>& v) {
	if (v.isnan() || v.isinf()) { p.setnar(); return p; }
	if (v.iszero()) { p.setzero(); return p; }
	const auto* L = v.limb_data();             // 64-bit limbs, least significant first
	const std::size_t n = v.limb_count();      // the top bit of L[n-1] weighs 2^scale()
	bool sticky = false;
	for (std::size_t i = 0; i + 1 < n; ++i) sticky = sticky || (L[i] != 0ull);
	// past maxpos and below minpos encode saturates: clamp the 64-bit scale so that it fits an int
	std::int64_t scale = v.scale();
	if (scale > BP::maxscale + 2) scale = BP::maxscale + 2;
	if (scale < BP::minscale - 2) scale = BP::minscale - 2;
	p.setbits(BP::encode(v.sign() < 0, static_cast<int>(scale), L[n - 1] & ~(std::uint64_t(1) << 63), 63u, sticky));
	return p;
}

// the b-posit nearest f(W), where f(W) returns a function value correctly rounded to nearest at
// (at least) W bits
template<typename BP, typename Function>
BP evaluate(Function&& f, Saturation saturation = Saturation::none) {
	const efloat_environment_guard environment;
	unsigned W = BP::fbits + 1u + 30u;
	BP p;
	for (int attempt = 0; ; ++attempt) {
		clear_efloat_exceptions();
		const efloat_t y = f(W);
		const bool exact = !has_efloat_exception(ExceptionFlag::Inexact);
		if (y.isinf() && saturation != Saturation::none) return BP(y.sign() < 0 ? SpecificValue::maxneg : SpecificValue::maxpos);
		if (y.iszero() && saturation == Saturation::both) return BP(y.sign() < 0 ? SpecificValue::minneg : SpecificValue::minpos);
		from_efloat(p, y);
		if (y.iszero() || y.isnan() || y.isinf() || exact || attempt == 3) break;
		// a y this far past the range saturates, and so do y +- 1 ulp
		if (y.scale() > BP::maxscale + 2 || y.scale() < BP::minscale - 2) break;
		// y +- 1 ulp of y's precision: exact at that precision, also where y - ulp leaves y's binade
		efloat_t ulp(0);
		const efloat_t::limb_t one[1] = { std::uint64_t(1) << 63 };
		ulp.assign_rounded_limbs(false, one, 1, y.scale() - static_cast<std::int64_t>(y.get_precision()) + 1, false, 2u);
		BP below, above;
		from_efloat(below, y - ulp);
		from_efloat(above, y + ulp);
		if (below == p && above == p) break;
		W *= 2u;
	}
	return p;
}

// hypot(x, y, z) = sqrt(x^2 + y^2 + z^2) correctly rounded, decided exactly (z = 0 for the two-argument
// hypot). A Ziv loop cannot decide it: 4194303^2 + 4096^2 is 4194305^2, a midpoint of bposit<32,6,8>,
// and a z of 2^-1400 moves the sum 2^-2800 off it, past any precision a loop reaches (CodeRabbit on
// #2336). The qd engine's last stage assumed an undecided result lies on a midpoint, which z breaks
// alike. So the b-posit is chosen by comparing the sum S with the squares of the midpoints next to a
// 256-bit square root.
//
// The comparisons are exact. The squares are exact. S is formed by two exact_sums, a >= b >= c: the
// first carried at 256 bits past a's top, the second at 256 bits past the first sum's last bit, so a
// proxied term moves S only within a gap between consecutive multiples of 2^(scale(a) - 140). A
// midpoint m has at most 64 significant bits and lies within a factor 2 of sqrt(a), so m^2 is a
// multiple of that unit, as a is, and S - m^2 has the sign of the exact sum minus m^2.
template<typename BP>
BP hypot_exact(const BP& x, const BP& y, const BP& z) {
	const efloat_environment_guard environment;
	using efloat_detail::exact_product;
	using efloat_detail::exact_sum;
	constexpr unsigned P = 2u * 64u, pad = 256u;
	efloat_t a = exact_product(argument(x, P), argument(x, P));
	efloat_t b = exact_product(argument(y, P), argument(y, P));
	efloat_t c = exact_product(argument(z, P), argument(z, P));
	auto smaller = [](const efloat_t& u, const efloat_t& v) { return u.iszero() || (!v.iszero() && u.scale() < v.scale()); };
	if (smaller(a, b)) std::swap(a, b);
	if (smaller(b, c)) std::swap(b, c);
	if (smaller(a, b)) std::swap(a, b);
	if (a.iszero()) return BP(0);
	const efloat_t t = exact_sum(a, b, pad);
	const efloat_t S = exact_sum(t, c, efloat_detail::significant_bits(t) + pad);
	BP p;
	from_efloat(p, sqrt(efloat_detail::widened(S, 2u * pad)));
	// the exact value against the midpoint of p and q: -1 below, 0 on it, +1 above
	auto versus = [&](const BP& q) {
		efloat_t m = exact_sum(argument(p, P), argument(q, P), pad);
		m = ldexp(m, -1);
		const efloat_t d = exact_sum(S, -exact_product(m, m), efloat_detail::significant_bits(S) + pad);
		return d.iszero() ? 0 : d.sign();
	};
	auto even = [](const BP& u, const BP& v) { return (u.raw() & 1u) == 0u ? u : v; };
	BP up(p), down(p);
	++up;
	--down;
	if (!up.isnar()) {                         // p below maxpos: does the value pass p's upper midpoint?
		const int s = versus(up);
		if (s > 0) return up;
		if (s == 0) return even(p, up);
	}
	if (!down.iszero()) {                      // p above minpos: does it fall below the lower one?
		const int s = versus(down);
		if (s < 0) return down;
		if (s == 0) return even(down, p);
	}
	return p;
}

// atan2(y, x) for x > 0, |y / x| small: atan(q) = q (1 - q^2/3 + ...) lies below q by less than
// the Ziv loop can see, so when q = y / x is exactly a midpoint of two b-posits every attempt
// returns that midpoint and the loop ends on its even neighbor (CodeRabbit on #2336). The exact
// angle lies just below the midpoint in magnitude: it rounds toward zero, as atan2_tiny does for
// the qd engine (#2324). Below q^2 < 2^-(fbits + 4), atan(q) cannot leave the gap between that
// midpoint and the next one below it, so the neighbor toward zero is the correctly rounded result.
template<typename BP>
BP atan2_midpoint(const BP& y, const BP& x, const BP& r) {
	if (!x.ispos() || y.iszero() || r.iszero() || r.isnar()) return r;
	if (2 * (y.scale() - x.scale() + 1) >= -static_cast<int>(BP::fbits) - 4) return r;
	const efloat_environment_guard environment;
	using efloat_detail::exact_product;
	using efloat_detail::exact_sum;
	constexpr unsigned P = 2u * 64u, pad = 256u;
	const BP ar = abs(r), ay = abs(y);
	const efloat_t ex = argument(x, P), ey = argument(ay, P);
	for (int side = 0; side < 2; ++side) {
		BP nb(ar);
		if (side == 0) ++nb; else --nb;
		if (nb.isnar() || nb.iszero()) continue;
		const efloat_t m = ldexp(exact_sum(argument(ar, P), argument(nb, P), pad), -1);
		if (exact_product(m, ex) == ey) {
			const BP toward_zero = (nb < ar) ? nb : ar;
			return y.isneg() ? -toward_zero : toward_zero;
		}
	}
	return r;
}

}}}} // namespace sw::universal::bposit_math::wide
