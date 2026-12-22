#pragma once
// evaluate.hpp: the engine of the lns math functions: libm when the layout fits a double, efloat
// with Ziv's strategy past it (USER decision on #2150, the cfloat rule of #2088)
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// The transcendental lns functions went through double at every width: on lns<32,8>, whose range
// is 2^(+-2^22), log2(maxpos) was inf and sin of a value past 2^1024 was a NaN. A layout whose range
// and precision fit a double still evaluates in libm and converts the result once. Past that, the
// argument is evaluated in efloat at W bits (|x| = 2^(k 2^-rbits) is irrational, so it is not exact),
// the function is evaluated at W bits, and the result's exponent z = 2^rbits log2|y| is rounded to
// the nearest integer. A sound error bound for every function and argument would need interval
// arithmetic; instead the result is evaluated at W and at W + 64 bits, and taken when both give the
// same integer and that integer is clear of a tie by four times their difference. W doubles from
// 2 rbits + 96 to the 2048-bit cap. There, two evaluations that still disagree give NaN (no correct
// bits: a trig argument far past 2^2048), and an exact tie rounds to even.
#include <cmath>
#include <cstdint>
#include <limits>
#include <universal/number/lns/lns_correct_rounding.hpp>

namespace sw { namespace universal { namespace lns_math {

	using lns_rounding::E;

	// the layout's range and precision fit a double: its values are normal doubles, and a libm
	// result, within an ulp or so, rounds to the layout with 12 bits to spare, which leaves a
	// misrounding only for a result within 2^-12 of a tie. At rbits = 50 there were 2 bits: lns<61,50>
	// sin rounded 48 of 300 random arguments wrong, by up to 5 units (#2204). Within the cap, an
	// exponent k (|k| < 1022 2^40) is exact in a double.
	template<typename Lns>
	constexpr bool fits_double() {
		return Lns::max_exponent < 1022 && Lns::rbits <= 40u;
	}

	// x at about W bits: 2^(k 2^-rbits) with x's sign; zero and NaN exactly
	template<typename Lns>
	E valueOf(const Lns& x, unsigned W) {
		E v(0.0);
		v.set_precision(W);   // zero too: acos(0) rounded pi/2 at set_default_precision()'s bits (#2204)
		if (x.isnan()) { v.setnan(); return v; }
		if (x.iszero()) return v;
		E t = lns_rounding::exponentOf(x);
		t.set_precision(W);
		v = exp2(ldexp(t, -static_cast<int>(Lns::rbits)));
		// efloat's exp2(0) returns an untagged 1, and f(1) then rounded at set_default_precision()'s
		// bits: lns<48,40> asin(1) lost its last 18 bits at a default of 32 (#2204)
		v.set_precision(W);
		return x.sign() ? -v : v;
	}

	// the lns nearest y, where f(W) is y evaluated at about W bits
	template<typename Lns, typename F>
	Lns evaluate(F&& f, unsigned startBits = 2u * Lns::rbits + 96u) {
		constexpr unsigned rbits = Lns::rbits;
		Lns result;
		for (unsigned W = (startBits < lns_rounding::zivCap ? startBits : lns_rounding::zivCap); ; W = (2u * W < lns_rounding::zivCap ? 2u * W : lns_rounding::zivCap)) {
			const E y = f(W);
			if (y.isnan()) { result.setnan(); return result; }
			if (y.iszero()) { result.setzero(); return result; }
			const bool negative = (y.sign() < 0);
			if (y.isinf()) { result.setinf(negative); return result; }   // past efloat's range: past the layout's
			const E y2 = f(W + 64u);
			E a = abs(y), a2 = abs(y2);
			a.set_precision(W);
			a2.set_precision(W + 64u);
			const E z = ldexp(log2(a), static_cast<int>(rbits));
			const E z2 = ldexp(log2(a2), static_cast<int>(rbits));
			const E n = floor(z2 + E(0.5));
			const bool agree = !y2.isnan() && !y2.iszero() && !y2.isinf() && (y2.sign() < 0) == negative && floor(z + E(0.5)) == n;
			// the difference of the two evaluations estimates the error, and a floor keeps two that err alike
			// from accepting an exact tie (pow(2, 2^-(rbits + 1)) at rbits 40): z = 2^rbits log2|y| carries
			// y's relative error 2^-W times 2^rbits, so the floor is (|z| + 2^rbits) 2^-(W - 16)
			const E floorMargin = ldexp(abs(z2) + ldexp(E(1.0), static_cast<int>(rbits)), 16 - static_cast<int>(W));
			if (agree && abs(z2 - n) + ldexp(abs(z2 - z), 2) + floorMargin < E(0.5)) {
				lns_rounding::encode(n, negative, result);
				return result;
			}
			if (W == lns_rounding::zivCap) {
				// At the cap: evaluations that still disagree on the integer have no correct bits (an
				// argument far past 2^2048 for the trig functions): NaN, not a finite guess. When they
				// agree, a z within the evaluation's error of a half-integer is an exact tie (2^rbits
				// times a dyadic, as pow(2, 2^-(rbits + 1))), rounded to even.
				// The tie test comes first: across a tie the two evaluations may round to either side.
				const E bound = floorMargin;
				const E half = floor(z2) + E(0.5);
				const bool sameSign = !y2.isnan() && !y2.iszero() && !y2.isinf() && (y2.sign() < 0) == negative;
				if (sameSign && abs(z2 - half) < bound && abs(z - half) < bound) {
					lns_rounding::encode(lns_rounding::nearestEven(half), negative, result);
					return result;
				}
				if (!agree) { result.setnan(); return result; }
				lns_rounding::encode(n, negative, result);
				return result;
			}
		}
	}

	// floor(log2|x|) of a finite nonzero x, clamped to [-2^40, 2^40]
	template<typename Lns>
	int64_t argumentScale(const Lns& x) {
		constexpr int64_t limit = int64_t(1) << 40;
		int64_t k = 0;
		int64_t s = 0;
		if (lns_rounding::exponentInt64(x, k)) {
			s = k >> Lns::rbits;
		}
		else {
			const double d = double(floor(ldexp(lns_rounding::exponentOf(x), -static_cast<int>(Lns::rbits))));
			s = (d > double(limit)) ? limit : ((d < -double(limit)) ? -limit : static_cast<int64_t>(d));
		}
		return (s > limit) ? limit : ((s < -limit) ? -limit : s);
	}

	// f(x): libm when the layout fits a double, efloat past it. A periodic f (sin, cos, tan and their
	// reciprocals) needs the argument to carry its integer bits and the result's precision on top:
	// x at W bits is off by |x| 2^-W, so W starts past log2|x| + 2 rbits + 96, and an argument whose
	// requirement passes the 2048-bit cap has no correct bits there: NaN. Without it, the evaluations at
	// W and W + 64 applied f to two unrelated roundings of a huge x, and could agree by chance.
	// A periodic f in a layout that fits a double still needs the efloat path for a large |x|: lns
	// values are irrational, so double(x) is off by |x| 2^-53, and f(double(x)) misrounds once that
	// passes the result's 2^-rbits by less than the 12 spare bits. lns<16,5> sin at |x| ~ 6e12 was
	// one unit off for 28442 of the 65536 encodings (#2204). libm stays exact below that scale.
	template<typename Lns, typename Wide>
	Lns unaryWide(const Lns& x, Wide&& wf, bool periodic) {
		if (x.isnan()) return x;
		unsigned start = 2u * Lns::rbits + 96u;
		if (periodic && !x.iszero()) {
			const int64_t s = argumentScale(x);
			if (s > 0) {
				const int64_t need = s + int64_t(start);
				if (need + 64 > int64_t(lns_rounding::zivCap)) { Lns r; r.setnan(); return r; }
				start = static_cast<unsigned>(need);
			}
		}
		return evaluate<Lns>([&](unsigned W) { return wf(valueOf(x, W)); }, start);
	}

	// the error bound assumed of a libm result, in double ulps: twice glibc's documented bound for
	// most functions (erfc passes its own)
	inline constexpr int kLibmUlps = 4;

	// asin, acos, acosh and atanh amplify the error of double(x) near |x| = 1, by up to 1 / (1 - |x|):
	// lns<48,40> acos(2^(-2^-40)) was off in its last 15 bits (#2204). nearOne takes the efloat path
	// where 1 - |x| < 2^(rbits - 40), which keeps the same 13 bits to spare.
	//
	// Every other libm result is checked before it is taken (#2294): Lns(nf(double(x))) assumed 12
	// bits to spare, and lost them wherever f amplifies the rounding of double(x), next to a zero of
	// sin or a pole of tan, which no scale test sees: lns<40,30> sin was off by 3.7e3 ULPs below
	// 2^10. y = nf(d) is within libmUlps ulps of f(d), and d = double(x) within a couple of ulps of
	// x. The spread |nf(d (1 + 2^-50)) - y| measures |f'(d)| |d| 2^-50, four times the argument's
	// error at first order, and libm's own error on top. y is taken when y - margin and y + margin,
	// margin = spread + 2 libmUlps ulp(y), convert to the same lns: the conversion rounds a double
	// exactly, so the true value between them converts to it too. Otherwise efloat decides.
	template<typename Lns, typename Native, typename Wide>
	Lns unary(const Lns& x, Native&& nf, Wide&& wf, bool periodic = false, bool nearOne = false, int libmUlps = kLibmUlps) {
		if constexpr (fits_double<Lns>()) {
			constexpr int64_t libmScale = 53 - static_cast<int64_t>(Lns::rbits) - 13;
			if (periodic && !x.iszero() && !x.isnan() && argumentScale(x) > libmScale) return unaryWide(x, wf, true);
			if (nearOne && !x.iszero() && !x.isnan()) {
				const double d = 1.0 - std::fabs(double(x));
				if (std::fabs(d) < std::ldexp(1.0, static_cast<int>(Lns::rbits) - 40)) return unaryWide(x, wf, false);
			}
			const double d = double(x);
			const double y = nf(d);
			// a result at a range limit of double, a NaN, or of a zero or NaN argument: as before, the
			// conversion's own rule decides (inf, 0, saturation, NaN)
			if (!std::isnormal(y) || x.iszero() || x.isnan()) return Lns(y);
			const double yp = nf(d * (1.0 + 0x1p-50));
			const double ulp = std::ldexp(1.0, std::ilogb(y) - 52);
			const double margin = (std::isfinite(yp) ? std::fabs(yp - y) : std::numeric_limits<double>::infinity()) + 2.0 * libmUlps * ulp;
			if (std::isfinite(margin)) {
				const Lns lo(y - margin), hi(y + margin);
				if (lo == hi && !lo.isnan()) return lo;
			}
			return unaryWide(x, wf, periodic);
		}
		else {
			return unaryWide(x, wf, periodic);
		}
	}

	// f(x, y), the same
	template<typename Lns, typename Native, typename Wide>
	Lns binary(const Lns& x, const Lns& y, Native&& nf, Wide&& wf) {
		if constexpr (fits_double<Lns>()) {
			return Lns(nf(double(x), double(y)));
		}
		else {
			if (x.isnan()) return x;
			if (y.isnan()) return y;
			return evaluate<Lns>([&](unsigned W) { return wf(valueOf(x, W), valueOf(y, W)); });
		}
	}

	// c log2|x|, exactly evaluated from the exponent: log2|x| = k 2^-rbits is a dyadic, and log and
	// log10 are a constant multiple of it (c = 1 for log2). x is finite, positive and not one.
	template<typename Lns, typename Constant>
	Lns scaledLog2(const Lns& x, Constant&& c) {
		constexpr unsigned rbits = Lns::rbits;
		const E k = lns_rounding::exponentOf(x);
		return evaluate<Lns>([&](unsigned W) {
			E t = k;
			t.set_precision(W);
			return ldexp(t, -static_cast<int>(rbits)) * c(W);
		});
	}

}}}  // namespace sw::universal::lns_math
