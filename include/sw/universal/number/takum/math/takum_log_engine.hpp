#pragma once
// takum_log_engine.hpp: correctly rounded takum_log function values, rounded in the log domain (#2286)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A takum_log stores |v| = sqrt(e)^l with l = c + N/2^q exact, and a value rounds to the encoding
// whose l is nearest L = 2 ln|v| (the bit-string rounding of Hunhold's takum, #2050). Its exp, log
// and pow families computed a double and converted it, which discards the low bits of l past 53:
// takum_log<64,3> carries 59 of them. Even where l fits a double, the double result was rounded
// into the takum_log without knowing how close it lay to a rounding boundary.
//
// evaluate() computes the result's log value L instead, and rounds L once, with Ziv's strategy:
//
//   1. Where every l is exact in a double (TakumLog::l_exact_in_double: takum_log<48,3> and
//      narrower), L is computed in double through libm. Each formula below takes a few roundings and
//      one or two libm calls, each within a few ulps; an error in a value v becomes an absolute error
//      of the same size in ln v. A margin of 2^-44 max(1, |L|), 2^9 double ulps, bounds that. When
//      L - margin and L + margin encode to the same takum_log, so does the true L.
//
//   2. Otherwise L is computed in efloat at W bits, from l exactly, and the same test is applied with
//      a margin of 2^(8 - W) max(1, |L|): every intermediate is within a few ulps at W bits, and
//      the margin is 2^8 of them. W starts 30 bits past the takum_log's fraction and doubles.
//
// L is encoded by the codec, which rounds to nearest even: a double L through encode_rounded, an
// efloat L through encode_fraction, with 63 fraction bits and every bit below them folded into a
// sticky bit (round to odd). Either way the one rounding is the codec's. The codec saturates: an L past the largest characteristic is maxpos,
// below the smallest minpos, as conversion from a native float does.
//
// Each function also knows its result's sign, which L does not carry.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <universal/number/takum/math/efloat_engine.hpp>
#include <universal/number/takum/math/takum_log_domain.hpp>

namespace sw { namespace universal { namespace takum_log_math {

	using E = takum_math::efloat_t;

	// does a double hold every l of this takum_log exactly, so that libm can try first?
	template<typename TakumLog>
	inline constexpr bool double_fast_path = TakumLog::l_exact_in_double;

	// the precision that holds any l = c + N/2^q exactly: up to 33 characteristic bits and 63 fraction bits
	inline constexpr unsigned kExactBits = 128;

	// l, exactly, at max(W, kExactBits) bits
	inline E exact_l(const takum_log_value& l, unsigned W) {
		const unsigned P = std::max(W, kExactBits);
		E c(static_cast<long long>(l.c)); c.set_precision(P);
		E n(static_cast<unsigned long long>(l.N)); n.set_precision(P);
		return c + ldexp(n, -static_cast<int>(l.q));
	}

	template<typename TakumLog>
	inline E exact_l(const TakumLog& x, unsigned W) { return exact_l(to_log_value(x), W); }

	template<typename TakumLog>
	inline double l_double(const TakumLog& x) { return to_double(to_log_value(x)); }

	// |x| = e^(l/2), at (at least) W bits
	template<typename TakumLog>
	inline E magnitude(const TakumLog& x, unsigned W) { return exp(ldexp(exact_l(x, W), -1)); }

	// ln 2 and ln 10 at the precision of p
	inline E ln_of(int k, const E& p) { E v(k); v.set_precision(p.get_precision()); return log(v); }

	namespace detail {
		// the characteristic of an L, clamped just past the type's range so that the codec saturates
		template<typename TakumLog>
		inline std::int64_t clamp_characteristic(double c) {
			using Codec = typename TakumLog::Codec;
			const double hi = static_cast<double>(Codec::max_characteristic()) + 2.0;
			const double lo = static_cast<double>(Codec::min_characteristic()) - 2.0;
			return static_cast<std::int64_t>(std::clamp(c, lo, hi));
		}

		template<typename TakumLog>
		inline TakumLog saturate(bool overflow, bool negative) {
			TakumLog t;
			if (overflow) { if (negative) t.maxneg(); else t.maxpos(); }
			else          { if (negative) t.minneg(); else t.minpos(); }
			return t;
		}
	}

	// the takum_log of sign `negative` whose l is L rounded once; L is a double
	template<typename TakumLog>
	inline TakumLog encode(double L, bool negative) {
		if (std::isnan(L)) { TakumLog t; t.setnar(); return t; }
		if (std::isinf(L)) return detail::saturate<TakumLog>(L > 0.0, negative);
		const double cf = std::floor(L);
		const std::int64_t c = detail::clamp_characteristic<TakumLog>(cf);
		if (static_cast<double>(c) != cf) return detail::saturate<TakumLog>(cf > 0.0, negative);
		// L - c is exact, in [0, 1), and the codec rounds a double fraction exactly at any p
		using Codec = typename TakumLog::Codec;
		const auto enc = Codec::encode_rounded(c, L - cf);
		if (enc.overflowed() || enc.underflowed()) return detail::saturate<TakumLog>(enc.overflowed(), negative);
		TakumLog t;
		t.setbits(negative ? (((~enc.magnitude) + 1ull) & Codec::nbits_mask()) : enc.magnitude);
		return t;
	}

	// the same, for an efloat L
	template<typename TakumLog>
	inline TakumLog encode(const E& L, bool negative) {
		if (L.isnan()) { TakumLog t; t.setnar(); return t; }
		if (L.isinf()) return detail::saturate<TakumLog>(L.sign() > 0, negative);
		const E cE = floor(L);
		const double cf = double(cE);                                 // exact: |c| <= 2^62 fits
		const std::int64_t c = detail::clamp_characteristic<TakumLog>(cf);
		if (static_cast<double>(c) != cf) return detail::saturate<TakumLog>(cf > 0.0, negative);
		const E frac = L - cE;                                        // exact, in [0, 1)
		const E a = ldexp(frac, 32), ahi = floor(a);
		const E b = ldexp(a - ahi, 31), blo = floor(b);
		std::uint64_t N = (static_cast<std::uint64_t>(double(ahi)) << 31) | static_cast<std::uint64_t>(double(blo));
		if (!(b == blo)) N |= 1ull;
		return from_log_value<TakumLog>(takum_log_value{ c, N, 63u }, negative);
	}

	namespace detail {
		// The efloat half of evaluate(), kept out of line: its efloat temporaries would otherwise
		// give every call of the double fast path their stack frame (twice the fast path's time).
		template<typename TakumLog, typename Slow>
#if defined(__GNUC__) || defined(__clang__)
		__attribute__((noinline))
#elif defined(_MSC_VER)
		__declspec(noinline)
#endif
		TakumLog evaluate_efloat(bool negative, Slow& slow) {
			const takum_math::efloat_environment_guard environment;
			unsigned W = TakumLog::maxCharBits + 1u + 30u;
			TakumLog t;
			for (int attempt = 0; ; ++attempt) {
				const E L = slow(W);
				t = encode<TakumLog>(L, negative);
				if (L.isnan() || L.isinf() || attempt == 3) break;
				E margin = abs(L);
				if (margin < E(1)) margin = E(1);
				margin = ldexp(margin, 8 - static_cast<int>(W));
				if (encode<TakumLog>(L - margin, negative) == t && encode<TakumLog>(L + margin, negative) == t) break;
				W *= 2u;
			}
			return t;
		}
	}

	// the takum_log of sign `negative` whose log value is the result's L: fast() computes L in double,
	// slow(W) in efloat at (at least) W bits
	template<typename TakumLog, typename Fast, typename Slow>
	inline TakumLog evaluate(bool negative, Fast&& fast, Slow&& slow) {
		if constexpr (double_fast_path<TakumLog>) {
			using Codec = typename TakumLog::Codec;
			const double L = fast();
			// Far outside the characteristic range the result saturates whatever L's last bits are,
			// and an overflowed L is past every range: decided here, efloat need not compute e^(10^4)
			// to saturate it. Only where l is exact in a double: a wider l can round to 0 next to 1,
			// and its log to -inf.
			const double far = 2.0 * static_cast<double>(std::max(Codec::max_characteristic(), -Codec::min_characteristic())) + 8.0;
			if (std::isinf(L) || std::fabs(L) > far) return encode<TakumLog>(L, negative);
			if (std::isfinite(L)) {
				const double margin = std::ldexp(std::max(1.0, std::fabs(L)), -44);
				const TakumLog lo = encode<TakumLog>(L - margin, negative), hi = encode<TakumLog>(L + margin, negative);
				if (lo == hi && !lo.isnar()) return lo;
			}
		}
		return detail::evaluate_efloat<TakumLog>(negative, slow);
	}

	// ---------------------------------------------------------------------------------------------
	// Functions of the real line (#2294): sin, cos, tan, their inverses and reciprocals, the
	// hyperbolic functions, erf and erfc. They have no log-domain form: f is applied to the
	// argument's value v = +-e^(l/2), which is irrational, so v itself is rounded. An error of
	// |v| 2^-W in v moves f(v) by |v f'(v)| 2^-W, a relative error of kappa 2^-W, with
	// kappa = |v f'(v) / f(v)| the condition number. For sin, cos and tan that is |v| 2^-W in the phase:
	// takum_log<32> lost digits from |x| near 10^8, and had none left past 2^53, where the rounding of
	// double(x) exceeds pi. Each function returns the result's log value L = 2 ln|f(v)|, its sign and
	// kappa, and the margins below carry kappa:
	//
	//   1. Where l is exact in a double, v = exp(l/2) is within 2^-52 relative, and f(v) within a few
	//      ulps. L is accepted when L +- (3 eps + 2^-50 max(1, |L|)) encode alike, where
	//      eps = libmUlps 2^-52 + kappa 2^-50 bounds f(v)'s relative error: L = 2 ln|f(v)| carries
	//      twice that, and the logarithm and its rounding add a few ulps of max(1, |L|). (exp and log
	//      above keep 2^-44, with room for their formulas; at 2^-44 every takum_log<48> result here,
	//      whose l steps by 2^-43 near 0, fell to efloat.)
	//   2. Otherwise v is formed at Wv = W bits, plus log2|v| for a periodic f, so that the phase
	//      keeps W bits, and f at Wv. The margin is 2^(8 - W) max(1, |L|) + kappa 2^(6 - Wv). A
	//      periodic argument that needs more than 2048 bits has no correct bits within reach: NaR,
	//      as for lns.

	struct real_double { double L; bool negative; double kappa; };
	struct real_efloat { E L; bool negative; E kappa; };

	// L, the sign and kappa of y = f(v), with dy = f'(v); y = 0 gives L = -inf, a NaN y a NaN L
	inline real_double from_value(double v, double y, double dy) {
		if (std::isnan(y)) return { y, false, 0.0 };
		if (y == 0.0) return { -std::numeric_limits<double>::infinity(), std::signbit(y), 0.0 };
		return { 2.0 * std::log(std::fabs(y)), y < 0.0, std::fabs(v * dy / y) };
	}
	inline real_efloat from_value(const E& v, const E& y, const E& dy) {
		if (y.isnan()) return { y, false, E(0) };
		if (y.iszero()) { E L(0); L.setinf(true); return { L, y.sign() < 0, E(0) }; }
		return { ldexp(log(abs(y)), 1), y.sign() < 0, abs(v * dy / y) };
	}

	// 1 / v at v's precision
	inline E reciprocal(const E& v) { return takum_math::reciprocal(v); }

	// 2 / sqrt(pi) at the precision of p
	inline E two_over_sqrt_pi(const E& p) {
		E one(1); one.set_precision(p.get_precision());
		return reciprocal(sqrt(atan(one))); // 2 / sqrt(4 atan 1) = 1 / sqrt(atan 1)
	}

	namespace detail {
		template<typename TakumLog, typename Slow>
#if defined(__GNUC__) || defined(__clang__)
		__attribute__((noinline))
#elif defined(_MSC_VER)
		__declspec(noinline)
#endif
		TakumLog evaluate_real_efloat(const TakumLog& x, Slow& slow, bool periodic) {
			const takum_math::efloat_environment_guard environment;
			unsigned W = TakumLog::maxCharBits + 1u + 30u;
			// a periodic f's argument carries log2|v| more bits: its error is a phase error
			unsigned extra = 0;
			if (periodic && !x.iszero()) {
				const double lg = 0.5 * l_double(x) / 0.6931471805599453;   // log2|v|
				if (lg > 0.0) {
					if (lg + static_cast<double>(W) + 64.0 > 2048.0) { TakumLog t; t.setnar(); return t; }
					extra = static_cast<unsigned>(std::ceil(lg));
				}
			}
			TakumLog t;
			for (int attempt = 0; ; ++attempt) {
				const unsigned Wv = W + extra;
				E v(0);
				if (x.iszero()) v.set_precision(Wv);
				else {
					v = magnitude(x, Wv);
					if (x.sign()) v = -v;
				}
				const real_efloat r = slow(v);
				if (r.L.isnan()) { t.setnar(); return t; }
				if (r.L.isinf()) {
					if (r.L.sign() > 0) { t.setnar(); return t; }   // a pole
					// f(v) is exactly 0: a root, f(0) = 0 or acos(1) = acosh(1) = 0. efloat's range
					// is far wider than any takum_log's, and erfc saturates before it gets here
					t.setzero(); return t;
				}
				t = encode<TakumLog>(r.L, r.negative);
				if (attempt == 3) break;
				E margin = abs(r.L);
				if (margin < E(1)) margin = E(1);
				margin = ldexp(margin, 8 - static_cast<int>(W)) + ldexp(r.kappa, 6 - static_cast<int>(Wv));
				if (encode<TakumLog>(r.L - margin, r.negative) == t && encode<TakumLog>(r.L + margin, r.negative) == t) break;
				W *= 2u;
			}
			return t;
		}
	}

	// the takum_log nearest f(v), v = x's value: fast(v) gives L, the sign and kappa in double from
	// a double v, slow(v) in efloat from an efloat v; periodic marks sin, cos, tan and their
	// reciprocals. libmUlps bounds fast()'s relative error in f(v), in ulps.
	template<typename TakumLog, typename Fast, typename Slow>
	inline TakumLog evaluate_real(const TakumLog& x, Fast&& fast, Slow&& slow, bool periodic, int libmUlps = takum_math::kLibmUlps) {
		if (x.isnar()) return x;
		if constexpr (double_fast_path<TakumLog>) {
			const double l = x.iszero() ? 0.0 : l_double(x);
			if (std::fabs(l) < 1400.0) {                              // v is a normal double
				double v = x.iszero() ? 0.0 : std::exp(0.5 * l);
				if (x.sign()) v = -v;
				const real_double r = fast(v);
				if (x.iszero() && r.L == -std::numeric_limits<double>::infinity()) return x;   // f(0) = 0
				if (std::isfinite(r.L) && std::isfinite(r.kappa)) {
					const double eps = static_cast<double>(libmUlps) * 0x1p-52 + r.kappa * 0x1p-50;
					if (eps < 0x1p-24) {
						const double margin = 3.0 * eps + std::ldexp(std::max(1.0, std::fabs(r.L)), -50);
						const TakumLog lo = encode<TakumLog>(r.L - margin, r.negative), hi = encode<TakumLog>(r.L + margin, r.negative);
						if (lo == hi && !lo.isnar()) return lo;
					}
				}
			}
		}
		return detail::evaluate_real_efloat<TakumLog>(x, slow, periodic);
	}

}}} // namespace sw::universal::takum_log_math
