#pragma once
// exact_rounding.hpp: trunc, floor, ceil, round, frac, fmod, remainder and hypot for wide takum significands
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// These functions evaluated f(double(x)) wherever the takum's range fits a double. That is exact only
// while the significand fits a double too: takum<64,3> carries 60 bits, and for
// x = 2^40 - 2^-15 the double was 2^40, so trunc(x) came back 2^40 and frac(x) 0 (#2335). The
// takum_log has the same problem with its 59 fraction bits of l.
//
// Here, for the layouts whose values a double cannot hold (1 + p > 53 for the linear takum,
// !l_exact_in_double for takum_log):
//
//   linear takum   Every value is dyadic, S 2^e, so rounding to an integer and the fractional part
//                  are integer operations on S, and fmod and remainder are exact
//                  (takum_wide_range::fmod_exact). hypot is sqrt(x^2 + y^2) in efloat, with the
//                  squares and their sum held exactly, rounded once by Ziv's strategy.
//   takum_log      |v| = e^(l/2) is irrational for every l != 0, so no value is an integer, a
//                  half-integer or an integer multiple of another. v is formed in efloat with
//                  log2|v| more bits than the result needs, and each function reports, as a
//                  condition number, how close v lies to the next discontinuity: the Ziv loop of
//                  takum_log_engine.hpp then widens until that distance is resolved. hypot is
//                  computed in the log domain, L = lmax + log1p(e^(lmin - lmax)).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <universal/number/takum/math/efloat_engine.hpp>
#include <universal/number/takum/math/takum_log_engine.hpp>
#include <universal/number/takum/math/wide_range.hpp>

namespace sw { namespace universal { namespace takum_exact {

	// does a double hold every value of this linear takum exactly?
	template<typename Takum>
	inline constexpr bool exceeds_double = !takum_math::double_fast_path<Takum>;

	// does a double hold every l of this takum_log exactly?
	template<typename TakumLog>
	inline constexpr bool log_exceeds_double = !takum_log_math::double_fast_path<TakumLog>;

	using takum_wide_range::integral_mode;

	// ---------------------------------------------------------------------------------------------
	// linear takum
	// ---------------------------------------------------------------------------------------------

	// |x| = S 2^e: the integer part of |x| and whether a fraction was dropped, and how it compares
	// with one half (-1 below, 0 equal, +1 above). Pre: x is neither zero nor NaR, and e < 0.
	struct split_integer {
		std::uint64_t ipart;   // floor(|x|), below 2^62
		std::uint64_t fbits;   // |x| - ipart, as an integer times 2^e
		unsigned      shift;   // -e, capped at 64: the fraction's width
	};

	inline split_integer split(const takum_wide::operand& op) {
		const unsigned sh = (op.e <= -64) ? 64u : static_cast<unsigned>(-op.e);
		if (sh == 64u) return split_integer{ 0ull, op.S, 64u };      // S < 2^62: the whole value is a fraction
		const std::uint64_t mask = (1ull << sh) - 1ull;
		return split_integer{ op.S >> sh, op.S & mask, sh };
	}

	// fraction compared with one half: the fraction is fbits / 2^shift; with shift == 64 and S < 2^62
	// it is below 1/4
	inline int compare_half(const split_integer& s) {
		if (s.shift == 64u) return -1;
		const std::uint64_t half = 1ull << (s.shift - 1u);
		return (s.fbits < half) ? -1 : ((s.fbits == half) ? 0 : 1);
	}

	template<typename Takum>
	Takum integral(const Takum& x, integral_mode mode) {
		if (x.isnar() || x.iszero()) return x;
		const auto op = x.to_wide_operand();
		if (op.e >= 0) return x;                                           // already an integer
		const split_integer s = split(op);
		std::uint64_t n = s.ipart;
		const bool fraction = s.fbits != 0ull;
		switch (mode) {
		case integral_mode::trunc: break;
		case integral_mode::floor: if (fraction && op.sign) ++n; break;
		case integral_mode::ceil:  if (fraction && !op.sign) ++n; break;
		case integral_mode::round: if (compare_half(s) >= 0) ++n; break;  // halfway away from zero
		}
		Takum r;
		r.setzero();
		return r.assign_wide(takum_wide::wide_value{ takum_wide::make_u128(n), 0, op.sign, false });
	}

	// x - trunc(x): the dropped fraction bits, with x's sign
	template<typename Takum>
	Takum frac(const Takum& x) {
		if (x.isnar() || x.iszero()) return x;
		const auto op = x.to_wide_operand();
		Takum r;
		r.setzero();
		if (op.e >= 0) return r;
		const split_integer s = split(op);
		return r.assign_wide(takum_wide::wide_value{ takum_wide::make_u128(s.fbits), op.e, op.sign, false });
	}

	// sqrt(x^2 + y^2), correctly rounded. The squares need 2 (p + 1) <= 122 bits and are exact at
	// P = 2W + 8 >= 190; their sum rounds once there and the root once more, within an ulp of P,
	// which is what the Ziv test of evaluate_efloat assumes of f(W).
	template<typename Takum>
	Takum hypot(const Takum& x, const Takum& y) {
		if (x.isnar() || y.isnar()) { Takum r; r.setnar(); return r; }
		if (x.iszero()) return abs(y);
		if (y.iszero()) return abs(x);
		auto f = [&](unsigned W) {
			const unsigned P = 2u * W + 8u;
			const takum_math::efloat_t ax = takum_math::argument(x, P), ay = takum_math::argument(y, P);
			return sqrt(ax * ax + ay * ay);
		};
		return takum_math::evaluate_efloat<Takum>(f, takum_math::Saturation::overflow);
	}

	// ---------------------------------------------------------------------------------------------
	// takum_log
	// ---------------------------------------------------------------------------------------------

	using E = takum_log_math::E;

	// v rounded to an integer by mode
	inline E apply(const E& v, integral_mode mode) {
		switch (mode) {
		case integral_mode::trunc: return trunc(v);
		case integral_mode::floor: return floor(v);
		case integral_mode::ceil:  return ceil(v);
		default:                   return round(v);
		}
	}

	// distance from v to the nearest point where apply(v, mode) jumps: an integer, or for round a
	// half-integer. Never 0 for an irrational v.
	inline E distance_to_jump(const E& v, integral_mode mode) {
		const E av = abs(v);
		E shifted = av;
		if (mode == integral_mode::round) {
			E half(1); half.set_precision(v.get_precision()); half = ldexp(half, -1);
			shifted = av + half;
		}
		const E lo = shifted - floor(shifted);
		E one(1); one.set_precision(v.get_precision());
		const E hi = one - lo;
		return (lo < hi) ? lo : hi;
	}

	// L = 2 ln|y|, the sign of y, and kappa: the relative error of y per relative error of v
	inline takum_log_math::real_efloat log_result(const E& y, const E& kappa) {
		if (y.iszero()) { E L(0); L.setinf(true); return { L, false, E(0) }; }
		return { ldexp(log(abs(y)), 1), y.sign() < 0, kappa };
	}

	// The cases that need no evaluation (#2360: the engine took 2 us for trunc(0.3) and 5.5 us for
	// trunc(1e50)). |x| < 1 rounds to 0 or +-1. Past characteristic 2 (nbits - 2), x lies more than 2
	// from either neighbour: |x| >= e^(c/2) and the neighbours are a factor e^(2^-p / 2) away, with
	// p <= nbits - 5 mantissa bits, so a change of less than 1 rounds back to x.
	template<typename TakumLog>
	bool integral_shortcut(const TakumLog& x, integral_mode mode, TakumLog& r) {
		const bool negative = x.isneg();
		const TakumLog ax = abs(x), one(1);
		if (takum_wide_range::characteristic(ax) > 2 * (static_cast<std::int64_t>(TakumLog::nbits) - 2)) { r = x; return true; }
		if (ax == one) { r = x; return true; }
		if (!(ax < one)) return false;
		const TakumLog zero(0), signed_one = negative ? -one : one;
		switch (mode) {
		case integral_mode::trunc: r = zero; return true;
		case integral_mode::floor: r = negative ? signed_one : zero; return true;
		case integral_mode::ceil:  r = negative ? zero : signed_one; return true;
		default: {
			// 1/2 is not a takum_log value, so h, the encoding next to it, is above or below it, and
			// ax on either side of h is on that side of 1/2 too
			const TakumLog h(0.5);
			if (ax < h) { r = zero; return true; }
			if (h < ax) { r = signed_one; return true; }
			return false;                            // ax is h: the engine decides
		}
		}
	}

	template<typename TakumLog>
	TakumLog integral_log(const TakumLog& x, integral_mode mode) {
		if (x.isnar() || x.iszero()) return x;
		TakumLog quick;
		if (integral_shortcut(x, mode, quick)) return quick;
		// past characteristic 510, |x| > e^255 > 2^367: a change of less than 1 cannot reach the next
		// encoding, so x is its own rounding. The engine below would need more than 2048 bits for the
		// phase at rbits 4 and 5 and return NaR (#2338 review)
		if (takum_wide_range::is_huge(x)) return x;
		auto slow = [mode](const E& v) {
			const E n = apply(v, mode);
			// an error of |v| 2^-Wv in v moves n only across a jump; kappa = |v| / distance makes the
			// margin cover that, and it is tiny everywhere else
			const E kappa = abs(v) / distance_to_jump(v, mode);
			return log_result(n, kappa);
		};
		return takum_log_math::detail::evaluate_real_efloat<TakumLog>(x, slow, true);
	}

	// A huge x needs log2|x| bits for its fraction; past 2048 the engine returns NaR, the same limit
	// as the far takum_log fmod (fmod(x, 1) = frac(x) for positive x)
	template<typename TakumLog>
	TakumLog frac_log(const TakumLog& x) {
		if (x.isnar() || x.iszero()) return x;
		if (abs(x) < TakumLog(1)) return x;          // the fraction of |x| < 1 is x (#2360)
		auto slow = [](const E& v) {
			const E n = trunc(v);
			const E r = v - n;                       // exact: n holds v's integer bits
			// r carries v's absolute error, |v| / |r| relative to itself, and n jumps at an integer
			E kappa = r.iszero() ? E(0) : abs(v) / abs(r);
			if (!r.iszero()) kappa = kappa + abs(v) / distance_to_jump(v, integral_mode::trunc);
			return log_result(r, kappa);
		};
		return takum_log_math::detail::evaluate_real_efloat<TakumLog>(x, slow, true);
	}

	// fmod (ieee_remainder false) or IEEE remainder of x by y: r = x - n y with n = trunc(x / y), or
	// x / y rounded half to even. x / y = e^((lx - ly)/2) is never an integer or a half-integer
	// unless lx = ly, where it is 1.
	template<typename TakumLog>
	TakumLog remainder_log(const TakumLog& x, const TakumLog& y, bool ieee_remainder) {
		if (x.isnar() || y.isnar() || y.iszero()) { TakumLog r; r.setnar(); return r; }
		if (x.iszero()) return x;
		const TakumLog ax = abs(x), ay = abs(y);
		if (ax == ay) { TakumLog r; r.setzero(); return r; }
		if (!ieee_remainder && ax < ay) return x;
		const takum_math::efloat_environment_guard environment;
		// log2 |x / y|, decided as a double: at rbits 5 it reaches ~6e9, past an unsigned (#2338 review).
		// A quotient that needs more than 4096 bits has no correct bits within reach: NaR, as for the
		// far takum_log fmod in wide_range.hpp
		const double lq = 0.5 * (takum_log_math::l_double(ax) - takum_log_math::l_double(ay)) / 0.6931471805599453;
		if (!(lq <= 4088.0)) { TakumLog r; r.setnar(); return r; }
		const unsigned extra = (lq > 0.0) ? static_cast<unsigned>(std::ceil(lq)) + 8u : 8u;
		unsigned W = TakumLog::maxCharBits + 1u + 30u;
		TakumLog t;
		for (int attempt = 0; ; ++attempt) {
			const unsigned Wv = W + extra;
			const E vx = takum_log_math::magnitude(ax, Wv), vy = takum_log_math::magnitude(ay, Wv);
			const E q = vx / vy;
			// round() breaks a tie away from zero, not to even; x / y is never a half-integer
			const E n = ieee_remainder ? round(q) : trunc(q);
			E wide_n = n; wide_n.set_precision(2u * Wv + extra);
			E wide_y = vy; wide_y.set_precision(2u * Wv + extra);
			E r = vx - wide_n * wide_y;
			if (r.iszero()) { t.setzero(); return t; }   // cannot happen for irrational x / y
			const bool negative = (r.sign() < 0) != x.sign();
			const E L = ldexp(log(abs(r)), 1);
			t = takum_log_math::encode<TakumLog>(L, negative);
			if (attempt == 3) break;
			// r carries the absolute error of vx and n vy, about |x| 2^-Wv, and n jumps where q
			// meets an integer (trunc) or a half-integer (round)
			const E dist = distance_to_jump(q, ieee_remainder ? integral_mode::round : integral_mode::trunc);
			const E kappa = vx / abs(r) + q / dist;
			E margin = abs(L);
			if (margin < E(1)) margin = E(1);
			margin = ldexp(margin, 8 - static_cast<int>(W)) + ldexp(kappa, 6 - static_cast<int>(Wv));
			if (takum_log_math::encode<TakumLog>(L - margin, negative) == t &&
			    takum_log_math::encode<TakumLog>(L + margin, negative) == t) break;
			W *= 2u;
		}
		return t;
	}

	// hypot in the log domain: x^2 + y^2 = e^lx + e^ly, so L = 2 ln sqrt(.) = lmax + log1p(e^(lmin - lmax))
	template<typename TakumLog>
	TakumLog hypot_log(const TakumLog& x, const TakumLog& y) {
		if (x.isnar() || y.isnar()) { TakumLog r; r.setnar(); return r; }
		if (x.iszero()) return abs(y);
		if (y.iszero()) return abs(x);
		const TakumLog ax = abs(x), ay = abs(y);
		auto slow = [&](unsigned W) {
			const E lx = takum_log_math::exact_l(ax, W), ly = takum_log_math::exact_l(ay, W);
			const E& hi = (lx < ly) ? ly : lx;
			const E& lo = (lx < ly) ? lx : ly;
			return hi + log1p(exp(lo - hi));
		};
		return takum_log_math::detail::evaluate_efloat<TakumLog>(false, slow);
	}

	// fma(a, b, c) = a b + c, rounded once. a b is exact in the log domain, lab = la + lb; the sum is
	// formed in efloat, where a cancellation of |ab| + |c| down to |r| costs (|ab| + |c|) / |r| in
	// relative error, which the margin carries as kappa. Narrow layouts try a double first, under
	// the same test: each operand converts within 2 ulps, so r = std::fma(da, db, dc) is within
	// (|ab| + |c|) 2^-50 of the true value. It used to be std::fma alone, which is not correctly
	// rounded, and NaR wherever an operand or the product left double's range (#2335).
	template<typename TakumLog>
	TakumLog fma_log(const TakumLog& a, const TakumLog& b, const TakumLog& c) {
		TakumLog t;
		if (a.isnar() || b.isnar() || c.isnar()) { t.setnar(); return t; }
		if (a.iszero() || b.iszero()) return c;
		if (c.iszero()) return a * b;                                   // exact in the log domain, one rounding
		const bool pneg = a.sign() != b.sign();
		if constexpr (takum_log_math::double_fast_path<TakumLog>) {
			const double da = double(a), db = double(b), dc = double(c);
			const double r = std::fma(da, db, dc);
			const double p = da * db;
			if (std::isnormal(da) && std::isnormal(db) && std::isnormal(dc) && std::isnormal(r) && std::isfinite(p) &&
			    std::fabs(p) > 0x1p-1000 && std::fabs(p) < 0x1p+1000) {
				const double kappa = (std::fabs(p) + std::fabs(dc)) / std::fabs(r);
				const double eps = kappa * 0x1p-49;                          // relative error bound of r
				if (eps < 0x1p-24) {
					const double L = 2.0 * std::log(std::fabs(r));
					const double margin = 3.0 * eps + std::ldexp(std::max(1.0, std::fabs(L)), -50);
					const bool negative = r < 0.0;
					const TakumLog lo = takum_log_math::encode<TakumLog>(L - margin, negative);
					const TakumLog hi = takum_log_math::encode<TakumLog>(L + margin, negative);
					if (lo == hi && !lo.isnar()) return lo;
				}
			}
		}
		const takum_math::efloat_environment_guard environment;
		const TakumLog aa = abs(a), ab = abs(b), ac = abs(c);
		unsigned W = TakumLog::maxCharBits + 1u + 30u;
		for (int attempt = 0; ; ++attempt) {
			const unsigned Wv = W + 8u;
			const E lab = takum_log_math::exact_l(aa, Wv) + takum_log_math::exact_l(ab, Wv);   // exact
			const E lc  = takum_log_math::exact_l(ac, Wv);
			if (lab == lc && pneg != c.sign()) { t.setzero(); return t; }   // a b = -c exactly
			E vp = exp(ldexp(lab, -1)), vc = exp(ldexp(lc, -1));
			vp.set_precision(Wv); vc.set_precision(Wv);
			if (pneg) vp = -vp;
			if (c.sign()) vc = -vc;
			const E r = vp + vc;
			if (r.iszero()) { t.setzero(); return t; }                      // unreachable: e^q is irrational
			const bool negative = r.sign() < 0;
			const E L = ldexp(log(abs(r)), 1);
			t = takum_log_math::encode<TakumLog>(L, negative);
			if (L.isinf() || attempt == 3) break;
			const E kappa = (abs(vp) + abs(vc)) / abs(r);
			E margin = abs(L);
			if (margin < E(1)) margin = E(1);
			margin = ldexp(margin, 8 - static_cast<int>(W)) + ldexp(kappa, 6 - static_cast<int>(Wv));
			if (takum_log_math::encode<TakumLog>(L - margin, negative) == t &&
			    takum_log_math::encode<TakumLog>(L + margin, negative) == t) break;
			W *= 2u;
		}
		return t;
	}

}}} // namespace sw::universal::takum_exact
