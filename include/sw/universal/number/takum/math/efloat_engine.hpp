#pragma once
// efloat_engine.hpp: correctly rounded takum function values from efloat's math library (#2280)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// A takum's exp, log and pow families, and its trigonometric, hyperbolic and error functions (#2294),
// evaluated in double and converted the result: correct only while
// the takum's significand is well inside double's 53 bits, and never correctly rounded with certainty.
// A takum significand has 1 + p bits, and p reaches maxCharBits (nbits - 5 for rbits = 3).
// takum<64,3> carries 60 bits near 1, 7 more than a double, so its exp lost the low bits of the
// result and its log lost the low bits of the argument as well: log(1 + 2^-59) came back 0 (#2280).
// Narrower takums were off by one encoding on rare inputs too: takum<48,3> log2 missed 2 in 400
// samples, where the double result lay too close to a takum midpoint for libm's error.
//
// evaluate() makes every one of them correctly rounded, with Ziv's strategy:
//
//   1. Where the argument converts to double exactly (1 + p <= 53), the function is evaluated in
//      double through libm. libm's result is within kLibmUlps double ulps of the true value (glibc
//      documents 1 to 2 ulps for these functions). The interval of that width around the result is
//      rounded into the takum at both ends; if both ends give the same takum, the true value, which
//      lies between them, rounds to it as well, and that is the answer. At narrow widths this decides
//      all but a vanishing fraction of the arguments, and costs one more conversion than before.
//
//   2. Otherwise the function is evaluated in efloat, the engine of the posit math library (#1855),
//      at W bits: 30 past the takum's significand, doubling while y - 1 ulp and y + 1 ulp of efloat's
//      result still round to different takums. That is takum<58,3> and wider at every argument.
//
// The conversions are exact in both directions where they can be: a takum is a dyadic S 2^e with S
// of at most 61 bits, and an efloat result is rounded into the takum once, by the same wide encoder
// the takum arithmetic uses (assign_wide), with every bit below the top 128 as a sticky bit.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <universal/number/efloat/core.hpp>
#include <universal/number/efloat/mathlib.hpp>

namespace sw { namespace universal { namespace takum_math {

	// does a double hold every argument of this takum exactly, so that libm can try first?
	template<typename Takum>
	inline constexpr bool double_fast_path = (Takum::maxCharBits + 1u) <= 53u;

	// the error bound assumed of libm's result, in double ulps: twice glibc's documented bound
	inline constexpr int kLibmUlps = 4;

	// an efloat that holds any takum of at most 64 bits exactly. efloat's parameter counts 32-bit
	// words (128 bits here, the posit engine's choice for 64 bits); it stores 64-bit limbs, and
	// set_precision(W) grows the significand past the parameter, as the Ziv loop needs
	using efloat_t = efloat<4>;

	// rounds efloat to nearest while it lives, and puts back efloat's rounding mode and status
	// flags on every exit, an exception from the evaluation included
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

	// what an efloat inf or 0 from a valid argument means: efloat's range ends far beyond any
	// takum's, so an inf is an overflow that the takum saturates at +-maxpos, and a 0 from a
	// function that is never 0 is an underflow that saturates at +-minpos
	enum class Saturation {
		none,       // an efloat inf is a pole: NaR
		overflow,   // an efloat inf saturates at +-maxpos
		both        // and an efloat 0 at +-minpos: the function is never 0 here
	};

	// x exactly, at W bits; NaR is a quiet NaN
	template<typename Takum>
	inline efloat_t argument(const Takum& x, unsigned W) {
		efloat_t e(0);
		if (x.iszero()) { e.set_precision(W); return e; }
		if (x.isnar()) { e.setnan(); return e; }
		const auto op = x.to_wide_operand();   // |x| = S 2^e, S != 0
		unsigned msb = 63u;
		while (((op.S >> msb) & 1ull) == 0ull) --msb;
		const efloat_t::limb_t r[1] = { op.S << (63u - msb) };
		e.assign_rounded_limbs(op.sign, r, 1, op.e + static_cast<std::int64_t>(msb), false, 2u);
		e.set_precision(W);
		return e;
	}

	// 1 / v at v's precision: efloat's 1 would carry its default precision into the quotient
	template<unsigned nlimbs>
	inline efloat<nlimbs> reciprocal(const efloat<nlimbs>& v) {
		efloat<nlimbs> one(1);
		one.set_precision(v.get_precision());
		return one / v;
	}

	// v rounded once to the takum; NaN and inf become NaR
	template<typename Takum, unsigned nlimbs>
	inline Takum& from_efloat(Takum& t, const efloat<nlimbs>& v) {
		if (v.isnan() || v.isinf()) { t.setnar(); return t; }
		if (v.iszero()) { t.setzero(); return t; }
		const auto* L = v.limb_data();             // 64-bit limbs, least significant first
		const std::size_t n = v.limb_count();      // the top bit of L[n-1] weighs 2^scale()
		takum_wide::u128 V{ L[n - 1], n >= 2 ? L[n - 2] : 0ull };
		bool inexact = false;
		for (std::size_t i = 0; i + 2 < n; ++i) inexact = inexact || (L[i] != 0ull);
		t.assign_wide(takum_wide::wide_value{ V, v.scale() - 127, v.sign() < 0, inexact });
		return t;
	}

	// the takum nearest f(W), where f(W) returns a function value correctly rounded to nearest at
	// (at least) W bits
	template<typename Takum, typename Function>
	inline Takum evaluate_efloat(Function&& f, Saturation saturation) {
		const efloat_environment_guard environment;
		unsigned W = Takum::maxCharBits + 1u + 30u;
		Takum t;
		for (int attempt = 0; ; ++attempt) {
			const efloat_t y = f(W);
			if (y.isinf() && saturation != Saturation::none) {
				t = (y.sign() < 0) ? Takum(SpecificValue::maxneg) : Takum(SpecificValue::maxpos);
				return t;
			}
			if (y.iszero() && saturation == Saturation::both) {
				t = (y.sign() < 0) ? Takum(SpecificValue::minneg) : Takum(SpecificValue::minpos);
				return t;
			}
			from_efloat(t, y);
			if (y.iszero() || y.isnan() || y.isinf() || attempt == 3) break;
			// y +- 1 ulp of y's precision: exact at that precision, also where y - ulp leaves y's binade
			// (built from its exponent directly: a wide rbits reaches scales past an int)
			efloat_t ulp(0);
			const efloat_t::limb_t one[1] = { 1ull << 63 };
			ulp.assign_rounded_limbs(false, one, 1, y.scale() - static_cast<std::int64_t>(y.get_precision()) + 1, false, 2u);
			Takum below, above;
			from_efloat(below, y - ulp);
			from_efloat(above, y + ulp);
			if (below == t && above == t) break;
			W *= 2u;
		}
		return t;
	}

	// the takum nearest the function value: fast() is its libm evaluation in double, slow(W) its
	// efloat evaluation correctly rounded at W bits. libmUlps bounds fast()'s error in double ulps:
	// kLibmUlps for a single libm call, more for one whose documented bound is wider (erfc)
	template<typename Takum, typename Fast, typename Slow>
	inline Takum evaluate(Fast&& fast, Slow&& slow, Saturation saturation = Saturation::none, int libmUlps = kLibmUlps) {
		if constexpr (double_fast_path<Takum>) {
			const double r = fast();
			// a result at a range limit of double (inf, 0, subnormal) or a NaN goes to efloat, which
			// decides the saturation, the genuine zeros and the poles
			if (std::isnormal(r)) {
				// 2 libmUlps + 1 ulps of r, exactly (a power of 2 times an odd integer below 2^53);
				// r - margin and r + margin each round by at most an ulp, so the interval they bound
				// still reaches more than libmUlps ulps of r on either side
				const double margin = std::ldexp(static_cast<double>(2 * libmUlps + 1), std::ilogb(r) - 52);
				const Takum lo(r - margin), hi(r + margin);
				if (lo == hi && !lo.isnar()) return lo;
			}
		}
		return evaluate_efloat<Takum>(slow, saturation);
	}

}}} // namespace sw::universal::takum_math
