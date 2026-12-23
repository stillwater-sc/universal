#pragma once
// lns_addsub_algorithms.hpp: configurable algorithms for lns operator+ / operator-
//
// Copyright (C) 2017 Stillwater Supercomputing, Inc.
// SPDX-License-Identifier: MIT
//
// This file is part of the universal numbers project, which is released under an MIT Open Source license.
//
// -----------------------------------------------------------------------------
// Customization point for lns add/sub
// -----------------------------------------------------------------------------
//
// Logarithmic addition is the hard case in any LNS implementation -- in the
// log domain, multiplication and division are simple integer ops, but addition
// requires the Gauss correction
//
//     log2(a + b) = La + sb_add(d),   d = Lb - La,  d <= 0
//     sb_add(d)  = log2(1 + 2^d)
//
// (and an analogous sb_sub for subtraction with care near d=0 cancellation).
// Different hardware targets want different sb_add/sb_sub implementations:
// table lookup for ML accelerators, polynomial for memory-constrained DSP,
// CORDIC for hardware codesign, direct evaluation for high-precision software.
//
// To support all of these without locking lns into a single algorithm,
// lns selects its add/sub algorithm via a traits-class customization point.
// The default is DoubleTripAddSub, correctly rounded at every width since #2128
// (lns_correct_rounding.hpp); it kept its historical name.
//
// To override for a specific lns instantiation, specialize lns_addsub_traits:
//
//     #include <universal/number/lns/lns.hpp>
//     #include <universal/number/lns/lns_addsub_algorithms.hpp>
//
//     namespace sw::universal {
//         template<>
//         struct lns_addsub_traits<lns<16, 8, std::uint16_t>> {
//             using type = DirectEvaluationAddSub<lns<16, 8, std::uint16_t>>;
//         };
//     }
//
// The shipped algorithms (Phases A, B, C, E, F of #777):
//   - DoubleTripAddSub                -- default, preserves current behavior
//   - DirectEvaluationAddSub          -- uses sw::math::constexpr_math::log2/exp2
//   - LookupAddSub                    -- Mitchell-style precomputed table + linear interp, correctly rounded
//   - PolynomialAddSub                -- (1+x)/(1-x) substitution + degree-7 odd polynomial
//   - ArnoldBaileyAddSub              -- piecewise-linear, no transcendentals
//   - CORDICAddSub                    -- hyperbolic CORDIC; hardware-codesign tier (#783)
//   - ArnoldCotransformationAddSub    -- Novel Cotransformation Combination; faithful rounding (#829)
//   - CORDICDatapathAddSub            -- CORDICAddSub on a fixpnt datapath; opt-in, in
//                                        lns_addsub_cordic_datapath.hpp since it brings in fixpnt (#2046)
//
// All policies are drop-in via the same traits specialization.
//
// -----------------------------------------------------------------------------
// Algorithm contract
// -----------------------------------------------------------------------------
// Each algorithm class must provide two static member functions:
//
//     static constexpr Lns& add_assign(Lns& lhs, const Lns& rhs);
//     static constexpr Lns& sub_assign(Lns& lhs, const Lns& rhs);
//
// They return lhs (mutated in place) and are responsible for honoring the
// lns Saturating-vs-Modulo Behavior of the Lns instantiation. Special-value
// handling (NaN propagation, zero, infinity) follows IEEE-754 conventions and
// is the responsibility of the algorithm.

#include <array>
#include <cstddef>
#include <limits>

#include <math/constexpr_math.hpp>
#include <universal/number/lns/lns_fwd.hpp>
#include <universal/number/lns/lns_correct_rounding.hpp>   // the correctly rounded default (#2128)

namespace sw { namespace universal {

// ============================================================================
// Shared log-add dispatcher (used by all sb_add / sb_sub-based policies)
// ============================================================================
//
// Routes special values (NaN, +/-0, +/-inf), then dispatches by sign to either
// same-sign log-add or mixed-sign magnitude subtraction. The Gauss log-add path
// only sees finite, non-zero operands. Calls Policy::sb_add(d) for same-sign
// and Policy::sb_sub(d) for mixed-sign with d <= 0.
//
// Policies that build on this dispatcher only need to implement sb_add and
// sb_sub (per the algorithm contract documented at the top of this file).

namespace detail {

template<typename Policy>
constexpr double gauss_log_add(double a, double b) {
	if (a != a || b != b) return a + b;                                   // NaN propagates
	if (a == 0.0) return b;
	if (b == 0.0) return a;
	// Infinities: native double arithmetic gives the correct IEEE result
	// for all combinations (inf + inf = inf, inf + (-inf) = NaN,
	// inf + finite = inf). The Gauss log-add path below assumes finite,
	// non-zero operands; routing inf through log2 would produce inf-inf
	// in the same-sign branch and a spurious 0 from the La == Lb check in
	// the mixed-sign branch.
	{
		constexpr double dinf = std::numeric_limits<double>::infinity();
		if (a == dinf || a == -dinf || b == dinf || b == -dinf) return a + b;
	}

	bool sign_a = a < 0.0;
	bool sign_b = b < 0.0;
	double abs_a = sign_a ? -a : a;
	double abs_b = sign_b ? -b : b;

	if (sign_a == sign_b) {
		// Same sign: log2(|a + b|) = max(La, Lb) + sb_add(min - max)
		double La = sw::math::constexpr_math::log2(abs_a);
		double Lb = sw::math::constexpr_math::log2(abs_b);
		double Lmax = (La >= Lb) ? La : Lb;
		double Lmin = (La >= Lb) ? Lb : La;
		double Lresult = Lmax + Policy::sb_add(Lmin - Lmax);
		double mag = sw::math::constexpr_math::exp2(Lresult);
		return sign_a ? -mag : mag;
	}
	else {
		// Mixed sign: magnitude subtraction; result sign follows larger magnitude.
		double La = sw::math::constexpr_math::log2(abs_a);
		double Lb = sw::math::constexpr_math::log2(abs_b);
		if (La == Lb) return 0.0;                                            // exact cancellation
		bool a_larger = (La > Lb);
		double Lmax = a_larger ? La : Lb;
		double Lmin = a_larger ? Lb : La;
		double Lresult = Lmax + Policy::sb_sub(Lmin - Lmax);
		// log2 of zero or negative -- happens when the sb_sub argument
		// rounds to 0; treat as exact cancellation.
		if (Lresult != Lresult) return 0.0;
		double mag = sw::math::constexpr_math::exp2(Lresult);
		bool result_neg = a_larger ? sign_a : sign_b;
		return result_neg ? -mag : mag;
	}
}

}  // namespace detail

// ============================================================================
// Algorithm 1: DoubleTripAddSub -- the default, correctly rounded
// ============================================================================
//
// It used to cast both operands to double, add natively and cast back. It is the
// default, and the correctness oracle the other algorithms cross-validate against.

// Since #2128 the default is correctly rounded at every width (USER decision): the name stays,
// as it is the historical default and the oracle the other algorithms cross-validate against, but
// it no longer routes the operands through double. lns_rounding::addsub
// (lns_correct_rounding.hpp) works in the log domain: a double fast path for the correction term
// log2(1 +- 2^-d) where it is clear of a tie by a wide margin, and efloat with Ziv's retry
// elsewhere. The old double trip, double(a) + double(b) converted back, was wrong in 99.7% of
// lns<64,59> sums, by up to 88234 units, and overflowed double past its range (lns<32,20>).
template<typename Lns>
struct DoubleTripAddSub {
	static constexpr Lns& add_assign(Lns& lhs, const Lns& rhs) {
		return lns_rounding::addsub(lhs, rhs, false);
	}
	static constexpr Lns& sub_assign(Lns& lhs, const Lns& rhs) {
		return lns_rounding::addsub(lhs, rhs, true);
	}
};

// ============================================================================
// Algorithm 2: DirectEvaluationAddSub -- exact via cm::log2 + cm::exp2
// ============================================================================
//
// Implements the Gauss log-add formulation directly using the constexpr_math
// facility (Epic #763):
//
//     a + b > 0:
//       Let La = log2(|a|), Lb = log2(|b|), and arrange La >= Lb.
//       log2(a + b) = La + log2(1 + 2^(Lb - La))
//
// The "1 + 2^d" form for d <= 0 stays well-behaved: as d -> -infinity, the
// correction goes to 0 (and the sum equals the larger operand, which is the
// correct answer in the lns domain). At d = 0, the correction is exactly 1
// (i.e., a + a = 2a in the log domain is +1).
//
// For subtraction with same-sign operands, the analogous formula is
//     log2(a - b) = La + log2(1 - 2^(Lb - La))
// which has catastrophic cancellation when d -> 0. This algorithm doesn't
// special-case that -- callers needing exact cancellation should use a
// higher-precision intermediate or a different algorithm. The behavior
// matches what std::log2(1 - small) does in IEEE-754 double.
//
// Mixed-sign: a + (-b) reduces to a - b; (-a) + b reduces to b - a. We
// dispatch on signs and route to the single same-sign sb_add / sb_sub paths.
//
// Slow (two transcendentals per add) but accurate to within ~3-4 ulp of
// std::log2/std::exp2 over the lns dynamic range. Useful as a correctness
// oracle for the faster Phase B/C algorithms, and as the recommended default
// for high-precision software targets.
//
// All work happens at the double level; we then encode the result back into
// the lns. The double-precision intermediate has more dynamic range than any
// reasonable lns target (which is at most 64 bits significand), so no overflow
// concerns until the final encode.

template<typename Lns>
struct DirectEvaluationAddSub {
	// log2(1 + 2^d) for d <= 0. As d -> -infinity, correction -> 0.
	// As d -> 0, correction -> 1. The shared dispatcher in detail::gauss_log_add
	// only invokes sb_add with finite d <= 0.
	static constexpr double sb_add(double d) {
		// 2^d for d <= 0 stays in [0, 1]. The 1 + 2^d sum is exact in
		// double for any d, and cm::log2 handles the result.
		return sw::math::constexpr_math::log2(1.0 + sw::math::constexpr_math::exp2(d));
	}

	// log2(1 - 2^d) for d < 0. (At d == 0 the result is -infinity which is
	// the correct lns answer for a - a, but the caller should typically have
	// special-cased that as zero before reaching here.) For d close to 0,
	// the function returns a large negative value (approaching -infinity);
	// this correctly encodes near-zero results in the lns domain.
	static constexpr double sb_sub(double d) {
		double t = 1.0 - sw::math::constexpr_math::exp2(d);
		return sw::math::constexpr_math::log2(t);
	}

	static constexpr Lns& add_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<DirectEvaluationAddSub>(double(lhs), double(rhs));
		return lhs = result;
	}
	static constexpr Lns& sub_assign(Lns& lhs, const Lns& rhs) {
		// a - b = a + (-b); negate via the lns operator-() which is a single
		// sign-bit flip.
		double result = detail::gauss_log_add<DirectEvaluationAddSub>(double(lhs), double(-rhs));
		return lhs = result;
	}
};

// ============================================================================
// Algorithm 3: LookupAddSub -- Mitchell-style precomputed table + linear interp
// ============================================================================
//
// The original Mitchell 1962 LNS algorithm: precompute sb_add(d) over a finite
// d-grid, then index + linearly interpolate at runtime. For ML inference and
// embedded DSP this is the SRAM-friendly hardware default -- one indexed
// memory read + one mul-add per operation, no transcendentals at runtime.
//
// Table generation runs at compile time via sw::math::constexpr_math::log2/exp2
// (Epic #763), so no offline tooling is needed and the table follows the
// instantiation: a different (Lns, IndexBits) pair gets its own table.
//
// Parameterization
// ----------------
//   IndexBits -- log2 of the number of table entries.
//                Default: min(Lns::rbits + 2, 10) -- caps at 1024 entries so a
//                64-bit lns doesn't try to allocate a 4-million-entry table.
//                Override for higher accuracy or smaller SRAM as needed.
//
// d-range
// -------
// d = Lb - La with d <= 0. As d -> -infinity, sb_add(d) -> 0; in lns precision
// (2^-rbits) the correction is below ULP once |d| > rbits + ~2. We pick that
// as the table cutoff: |d| >= d_range => sb_add returns 0 directly.
//
// sb_sub special-case
// -------------------
// sb_sub(d) = log2(1 - 2^d) has unbounded slope as d -> 0 (catastrophic
// cancellation). Linear interpolation in the lowest table cell is not safe;
// for |d| < step we fall back to direct evaluation via cm::log2/cm::exp2.
// This preserves accuracy in the cancellation regime at the cost of one
// transcendental call per sub in that narrow band.
//
// Correct rounding (#2305)
// ------------------------
// add_assign and sub_assign are correctly rounded, as the default is. The
// table's interpolated correction comes with a bound on its error (the cell's
// curvature, the placing of d in the cell, the table entries' rounding), and
// is taken when the nearest exponent is clear of a tie by that bound. Else the
// sum goes on to lns_rounding::addsub's double path and efloat. With the
// default IndexBits the table answers 92% of the sums that reach it at rbits 3,
// 96% to 99% at rbits 4 to 12, 82% at rbits 16 and 50% at rbits 24, where only
// the cells far from d = 0 are fine enough; IndexBits 16 takes rbits 16 back to
// 99.7%. sb_add and sb_sub remain the raw table approximations.

template<typename Lns,
         unsigned IndexBits = ((Lns::rbits + 2u < 10u) ? Lns::rbits + 2u : 10u)>
struct LookupAddSub {
	// Shift safety: 1 << IndexBits must fit in std::size_t. On narrow ABIs
	// (e.g., 16-bit embedded targets) std::size_t may be smaller than 30 bits,
	// so the SRAM cap below is not by itself a sufficient shift-width guard.
	static_assert(IndexBits < std::numeric_limits<std::size_t>::digits,
	              "LookupAddSub: IndexBits must be smaller than the bit width of std::size_t");
	// SRAM cap: 2^30 doubles = 8 GB, far past any realistic embedded budget.
	static_assert(IndexBits < 30,
	              "LookupAddSub: IndexBits >= 30 would exceed practical SRAM budgets");
private:
	static constexpr std::size_t table_entries = std::size_t(1) << IndexBits;
	static constexpr double      d_range = double(Lns::rbits) + 2.0;
	static constexpr double      step    = d_range / double(table_entries);

	// log2(1 + 2^d) for d = -i*step, i in [0, table_entries].
	// Endpoint i = table_entries gives the value at d = -d_range.
	static constexpr std::array<double, table_entries + 1u> make_add_table() {
		std::array<double, table_entries + 1u> t{};
		for (std::size_t i = 0; i <= table_entries; ++i) {
			double d = -double(i) * step;
			t[i] = sw::math::constexpr_math::log2(
			           1.0 + sw::math::constexpr_math::exp2(d));
		}
		return t;
	}

	// log2(1 - 2^d) for d = -i*step, i in [1, table_entries].
	// Index 0 is unused (corresponds to d = 0, where the function is -infinity);
	// callers route the |d| < step cell through direct evaluation instead.
	static constexpr std::array<double, table_entries + 1u> make_sub_table() {
		std::array<double, table_entries + 1u> t{};
		t[0] = 0.0;
		for (std::size_t i = 1; i <= table_entries; ++i) {
			double d = -double(i) * step;
			double v = 1.0 - sw::math::constexpr_math::exp2(d);
			t[i] = sw::math::constexpr_math::log2(v);
		}
		return t;
	}

	static constexpr auto add_table = make_add_table();
	static constexpr auto sub_table = make_sub_table();

	// Per-cell error bounds for the correctly rounded path (#2305). Cell i spans
	// d in [-(i+1)*step, -i*step]; u_i = 2^(-i*step) is u at its end nearest 0.
	//   sb_add: f'' = ln2 * u/(1+u)^2, f' = u/(1+u), both largest at u_i (u <= 1)
	//   sb_sub: |f''| = ln2 * u/(1-u)^2, |f'| = u/(1-u), both largest at u_i
	// Linear interpolation is within step^2/8 * max|f''| of f on the cell, and
	// the slope times (|d| + 1) * 2^-50, |d| <= (i+1)*step, bounds the error of
	// placing d in the cell. 1/64 of slack covers the rounding of u_i. Stored as
	// float, rounded up, so a table of 2^IndexBits doubles carries 2^IndexBits
	// floats of bounds (4 KB at the default 1024). Cell 0 of sb_sub is
	// unbounded: never used.
	static constexpr double ln2 = 0.693147180559945309417232121458176568;
	static constexpr std::array<float, table_entries> make_bound(bool add) {
		std::array<float, table_entries> b{};
		for (std::size_t i = 0; i < table_entries; ++i) {
			if (!add && i == 0) { b[i] = 0.0f; continue; }
			const double u = sw::math::constexpr_math::exp2(-double(i) * step);
			const double w = add ? 1.0 + u : 1.0 - u;
			const double curvature = step * step / 8.0 * ln2 * u / (w * w);
			const double slope = u / w;
			const double bound = (curvature + slope * (double(i + 1u) * step + 1.0) * 0x1p-50) * (1.0 + 1.0 / 64.0);
			b[i] = static_cast<float>(bound * (1.0 + 0x1p-20));   // float rounds by 2^-24 at most: still above bound
		}
		return b;
	}
	static constexpr auto add_bound = make_bound(true);
	static constexpr auto sub_bound = make_bound(false);

public:
	// The table's estimate of the scaled correction t = 2^rbits * log2(1 +- 2^-d),
	// d = dk / 2^rbits, with a bound on its error, for lns_rounding::addsub. The
	// bound sums the cell's bound above (interpolation, and the placing of d in
	// the cell), an error of 2^-40 (relative, plus absolute) in each of
	// the two table entries, generous for constexpr_math's log2 and exp2, and
	// the rounding of the mul-add and the scaling. No estimate in sb_sub's cell
	// 0 (cancellation), past the table, or past rbits 44, where the scaling
	// leaves no room in a double.
	static constexpr bool scaled_correction(std::int64_t dk, bool effectiveAdd, double& t, double& margin) {
		if constexpr (Lns::rbits > 44u) {
			(void)dk; (void)effectiveAdd; (void)t; (void)margin;
			return false;
		}
		else {
			constexpr double scale = double(std::uint64_t(1) << Lns::rbits);
			if (dk <= 0) return false;
			const double abs_d = double(dk) / scale;   // exact: dk < 2^53, scale a power of 2
			if (abs_d >= d_range) return false;
			const double idx_f = abs_d / step;
			const std::size_t idx = static_cast<std::size_t>(idx_f);
			if (idx >= table_entries) return false;
			if (!effectiveAdd && idx == 0) return false;
			const auto& tab = effectiveAdd ? add_table : sub_table;
			const double frac = idx_f - double(idx);
			const double lo = tab[idx], hi = tab[idx + 1u];
			const double c = lo + frac * (hi - lo);
			const double alo = lo < 0.0 ? -lo : lo, ahi = hi < 0.0 ? -hi : hi;
			const double err = double(effectiveAdd ? add_bound[idx] : sub_bound[idx])
			                 + (alo + ahi + 1.0) * 0x1p-40;
			t = c * scale;
			const double at = t < 0.0 ? -t : t;
			margin = err * scale + (at + 1.0) * 0x1p-50;
			return true;
		}
	}

	// Linear interp: log2(1 + 2^d) for d <= 0. The shared dispatcher in
	// detail::gauss_log_add only invokes sb_add with finite d <= 0.
	static constexpr double sb_add(double d) {
		if (d > 0.0) d = 0.0;
		double abs_d = -d;
		if (abs_d >= d_range) return 0.0;
		double idx_f = abs_d / step;
		std::size_t idx = static_cast<std::size_t>(idx_f);
		double frac = idx_f - double(idx);
		return add_table[idx] + frac * (add_table[idx + 1u] - add_table[idx]);
	}

	// log2(1 - 2^d) for d < 0. d == 0 is exact-cancellation territory and
	// must be handled by the caller (we return 0.0 as a safe sentinel).
	static constexpr double sb_sub(double d) {
		if (d >= 0.0) return 0.0;
		double abs_d = -d;
		if (abs_d >= d_range) return 0.0;  // 1 - 2^d ~= 1, log2 ~= 0
		double idx_f = abs_d / step;
		std::size_t idx = static_cast<std::size_t>(idx_f);
		if (idx == 0) {
			// Cancellation regime: log2(1 - 2^d) has unbounded slope.
			// Direct evaluation -- one transcendental pair, only in this band.
			double t = 1.0 - sw::math::constexpr_math::exp2(d);
			return sw::math::constexpr_math::log2(t);
		}
		double frac = idx_f - double(idx);
		return sub_table[idx] + frac * (sub_table[idx + 1u] - sub_table[idx]);
	}

	// Correctly rounded (#2305): the table's estimate is taken when it is clear
	// of a tie by its error bound, and otherwise the sum goes to the default's
	// double path and efloat. sb_add and sb_sub above stay the raw table
	// approximations, for callers that want them.
	static constexpr Lns& add_assign(Lns& lhs, const Lns& rhs) {
		return lns_rounding::addsub<Lns, LookupAddSub>(lhs, rhs, false);
	}
	static constexpr Lns& sub_assign(Lns& lhs, const Lns& rhs) {
		return lns_rounding::addsub<Lns, LookupAddSub>(lhs, rhs, true);
	}
};

// ============================================================================
// Algorithm 4: PolynomialAddSub -- closed-form via (1+x)/(1-x) substitution
// ============================================================================
//
// Approximates sb_add(d) = log2(1 + 2^d) for d in (-inf, 0] using the classical
// log-domain identity
//
//     log2((1+x)/(1-x)) = (2 / ln 2) * (x + x^3/3 + x^5/5 + ...)
//
// Setting (1+x)/(1-x) = 1 + u (where u = 2^d in (0, 1]), we get
//
//     x = u / (2 + u)
//
// which maps u in (0, 1] to x in (0, 1/3]. The series in odd powers of x then
// converges rapidly: |x|^9 / 9 <= (1/3)^9 / 9 ~= 5.6e-6 over the entire
// domain, so a degree-7 truncation
//
//     log2(1 + u) ~= (2/ln 2) * (x + x^3/3 + x^5/5 + x^7/7)
//
// gives ~5.6e-6 absolute error worst-case. No table, one transcendental at
// runtime (the 2^d to recover u from d), and a single division.
//
// For sb_sub(d) = log2(1 - 2^d) the analogous substitution gives
// x = u / (2 - u), but x stays in [0, 1/3] only for u <= 0.5 (i.e., d <= -1).
// Past that we are in the catastrophic-cancellation regime where any series
// expansion in x diverges; same as Lookup, we fall back to direct
// cm::log2/cm::exp2 evaluation in that band.
//
// Use case: zero memory cost, predictable latency, ~6e-5 ULP error. A good
// default for general-purpose firmware where SRAM is at a premium.

template<typename Lns>
struct PolynomialAddSub {
	// log2(1 + 2^d) for d <= 0. Returns 0 once 2^d is below useful precision.
	static constexpr double sb_add(double d) {
		if (d > 0.0) d = 0.0;
		// Past d ~ -(rbits + 2), 2^d is below the lns ULP and the correction
		// is indistinguishable from 0 after encoding.
		constexpr double d_floor = -(double(Lns::rbits) + 2.0);
		if (d < d_floor) return 0.0;

		double u = sw::math::constexpr_math::exp2(d);    // 2^d in (0, 1]
		double x = u / (2.0 + u);                         // x in (0, 1/3]
		double x2 = x * x;
		double x3 = x * x2;
		double x5 = x3 * x2;
		double x7 = x5 * x2;
		// Coefficients: c_k = 2 / (k * ln 2) for odd k = 1, 3, 5, 7
		constexpr double inv_ln2 = 1.4426950408889634;    // 1 / ln(2)
		constexpr double c1 = 2.0 * inv_ln2;
		constexpr double c3 = c1 / 3.0;
		constexpr double c5 = c1 / 5.0;
		constexpr double c7 = c1 / 7.0;
		return c1 * x + c3 * x3 + c5 * x5 + c7 * x7;
	}

	// log2(1 - 2^d) for d < 0. Falls back to direct evaluation in the
	// cancellation regime u > 0.5 (where x = u/(2-u) > 1/3 and the series
	// no longer converges fast enough to be useful).
	static constexpr double sb_sub(double d) {
		if (d >= 0.0) return 0.0;
		constexpr double d_floor = -(double(Lns::rbits) + 2.0);
		if (d < d_floor) return 0.0;

		double u = sw::math::constexpr_math::exp2(d);     // 2^d in (0, 1)
		if (u > 0.5) {
			// Cancellation regime: direct evaluation.
			double t = 1.0 - u;
			return sw::math::constexpr_math::log2(t);
		}
		// (1-x)/(1+x) = 1 - u  =>  x = u / (2 - u). For u <= 0.5: x <= 1/3.
		double x = u / (2.0 - u);
		double x2 = x * x;
		double x3 = x * x2;
		double x5 = x3 * x2;
		double x7 = x5 * x2;
		constexpr double inv_ln2 = 1.4426950408889634;
		constexpr double c1 = 2.0 * inv_ln2;
		constexpr double c3 = c1 / 3.0;
		constexpr double c5 = c1 / 5.0;
		constexpr double c7 = c1 / 7.0;
		return -(c1 * x + c3 * x3 + c5 * x5 + c7 * x7);
	}

	static constexpr Lns& add_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<PolynomialAddSub>(double(lhs), double(rhs));
		return lhs = result;
	}
	static constexpr Lns& sub_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<PolynomialAddSub>(double(lhs), double(-rhs));
		return lhs = result;
	}
};

// ============================================================================
// Algorithm 5: ArnoldBaileyAddSub -- piecewise-linear, zero transcendentals
// ============================================================================
//
// Cheapest of the configurable algorithms: the function sb_add(d) is
// approximated by a small set of linear pieces matching the function value
// at integer d-knots. Each piece evaluates as a + b*d -- two multiplies, one
// add, no transcendentals, no table lookup, no division.
//
// Knots (chosen so the function value is just sw::math::constexpr_math::log2
// at compile time):
//
//     d =  0 -> sb_add =  1.000000
//     d = -1 -> sb_add =  0.584963   (= log2(1.5))
//     d = -2 -> sb_add =  0.321928   (= log2(1.25))
//     d = -3 -> sb_add =  0.169925   (= log2(1.125))
//     d = -4 -> sb_add =  0.087463   (= log2(1.0625))
//     d = -5 -> sb_add =  0.044394   (= log2(1.03125))
//     d <= -6 -> sb_add ~= 0
//
// Within each interval [k-1, k] we use the secant a + b*d (i.e., linear
// interpolation between consecutive knots). The maximum error is bounded by
// the curvature of log2(1 + 2^d), which is largest near d = 0 (~2.5%) and
// drops rapidly as d -> -infinity.
//
// References
// ----------
// Tabulating sb(d) = log2(1 + 2^d) at discrete values of d and
// interpolating between them is the standard approach to LNS addition,
// originating with:
//
//   Kingsbury, N. G. and Rayner, P. J. W. (1971). "Digital filtering
//   using logarithmic arithmetic." Electronics Letters, 7(2), 56-58.
//
// The integer-d spacing used here is unusually coarse; published LNS
// implementations (e.g., Lewis, Coleman, Arnold et al.) use finer
// fractional spacing with higher-order interpolation when accuracy
// matters. This implementation trades accuracy for the absence of
// tables and transcendentals.
//
//   M. G. Arnold, T. A. Bailey, J. R. Cowles and M. D. Winkel, ``Arithmetic
//   Co-transformations in the Real and Complex Logarithmic Number Systems,"
//   IEEE Transactions on Computers, vol. 47, no. 7, pp. 777-786, July 1998.
//
//   M. Arnold, T. Bailey, J. Cowles and J. Cupal, ``Initializing RAM-based
//   Logarithmic Processors," Journal of VLSI Signal Processing, vol. 4,
//   no. 2-3, pp. 243-252, May 1992.
//
//   M. Arnold, T. Bailey, J. Cowles and J. Cupal, ``Error Analysis of the
//   Kmetz/Maenner Algorithm," Journal of VLSI Signal Processing, vol. 33,
//   pp. 37-53, Oct. 2002.
//
//   P. D. Vouzis, C. Collange and M. G. Arnold, ``A Novel Cotransformation
//   for LNS Subtraction," Journal of VLSI Signal Processing, vol. 59, no. 1,
//   pp. 29-40, Jan. 2010.
//
//   Arnold, M. G. and Walter, C. D. (2001). "Unrestricted faithful rounding is
//   good enough for some LNS applications." Proc. 15th IEEE Symposium on
//   Computer Arithmetic, 237-246.
//
// The implementation here is "in the style of" that family rather than a
// direct port of any single paper -- it picks a small, hand-readable knot
// set sufficient to bound worst-case error at ~2.5% over the lns dynamic
// range, leaving more sophisticated multi-segment fits to specialization.
//
// Use case: lowest energy per operation, predictable latency, no SRAM, modest
// accuracy (~2.5% relative error worst-case). Good fit for energy-constrained
// edge AI inference where the LNS storage already costs more than the add
// circuitry.

template<typename Lns>
struct ArnoldBaileyAddSub {
private:
	// Knot values, computed at compile time so we do not bake in approximate
	// constants. f(k) = log2(1 + 2^k), k in [-5, 0].
	static constexpr double f_at_zero    = 1.0;                                                    // log2(2)
	static constexpr double f_at_minus1  = sw::math::constexpr_math::log2(1.0 + 0.5);              // log2(1.5)
	static constexpr double f_at_minus2  = sw::math::constexpr_math::log2(1.0 + 0.25);             // log2(1.25)
	static constexpr double f_at_minus3  = sw::math::constexpr_math::log2(1.0 + 0.125);            // log2(1.125)
	static constexpr double f_at_minus4  = sw::math::constexpr_math::log2(1.0 + 0.0625);           // log2(1.0625)
	static constexpr double f_at_minus5  = sw::math::constexpr_math::log2(1.0 + 0.03125);          // log2(1.03125)

	// Linear interpolation between two knots given d in [d_left, d_right].
	static constexpr double interp(double d, double d_left, double d_right,
	                                double f_left, double f_right) {
		double frac = (d - d_left) / (d_right - d_left);
		return f_left + frac * (f_right - f_left);
	}

public:
	static constexpr double sb_add(double d) {
		if (d > 0.0) d = 0.0;
		if (d <= -6.0) return 0.0;
		// Piecewise-linear over [-5, 0]; tail beyond -5 ramps to 0 by -6.
		if (d > -1.0) return interp(d, -1.0, 0.0, f_at_minus1, f_at_zero);
		if (d > -2.0) return interp(d, -2.0, -1.0, f_at_minus2, f_at_minus1);
		if (d > -3.0) return interp(d, -3.0, -2.0, f_at_minus3, f_at_minus2);
		if (d > -4.0) return interp(d, -4.0, -3.0, f_at_minus4, f_at_minus3);
		if (d > -5.0) return interp(d, -5.0, -4.0, f_at_minus5, f_at_minus4);
		// d in [-6, -5]: ramp f_at_minus5 -> 0
		return interp(d, -6.0, -5.0, 0.0, f_at_minus5);
	}

	// log2(1 - 2^d) for d < 0. Knots derived analogously, with direct-eval
	// fallback in the cancellation regime u > 0.5 (i.e., d > -1) where the
	// function has unbounded slope and any low-degree fit is poor.
	static constexpr double sb_sub(double d) {
		if (d >= 0.0) return 0.0;
		if (d <= -6.0) return 0.0;  // log2(1 - tiny) ~= 0
		if (d > -1.0) {
			// Cancellation regime: direct evaluation.
			double t = 1.0 - sw::math::constexpr_math::exp2(d);
			return sw::math::constexpr_math::log2(t);
		}
		// d in [-6, -1]: g(d) = log2(1 - 2^d) is well-behaved here.
		// Knots: g(-1)=-1, g(-2)=log2(0.75)=-0.4150, g(-3)=log2(0.875)=-0.1926,
		//        g(-4)=-0.0931, g(-5)=-0.0458.
		constexpr double g_at_minus1 = -1.0;
		constexpr double g_at_minus2 = sw::math::constexpr_math::log2(0.75);
		constexpr double g_at_minus3 = sw::math::constexpr_math::log2(0.875);
		constexpr double g_at_minus4 = sw::math::constexpr_math::log2(0.9375);
		constexpr double g_at_minus5 = sw::math::constexpr_math::log2(0.96875);
		if (d > -2.0) return interp(d, -2.0, -1.0, g_at_minus2, g_at_minus1);
		if (d > -3.0) return interp(d, -3.0, -2.0, g_at_minus3, g_at_minus2);
		if (d > -4.0) return interp(d, -4.0, -3.0, g_at_minus4, g_at_minus3);
		if (d > -5.0) return interp(d, -5.0, -4.0, g_at_minus5, g_at_minus4);
		return interp(d, -6.0, -5.0, 0.0, g_at_minus5);
	}

	static constexpr Lns& add_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<ArnoldBaileyAddSub>(double(lhs), double(rhs));
		return lhs = result;
	}
	static constexpr Lns& sub_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<ArnoldBaileyAddSub>(double(lhs), double(-rhs));
		return lhs = result;
	}
};

// ============================================================================
// Algorithm 6: CORDICAddSub -- hyperbolic CORDIC (hardware-codesign tier)
// ============================================================================
//
// Implements sb_add(d) = log2(1 + 2^d) and sb_sub(d) = log2(1 - 2^d) via the
// classical hyperbolic CORDIC algorithm: one iteration per bit of precision,
// only adds, shifts, and a small table of atanh(2^-k) constants.
//
// CORDIC is the wrong choice on a CPU (slow per operation; one dependent
// iteration per rbit) but the right answer for an FPGA / ASIC LNS pipeline,
// where each iteration is one cycle of a fully-bypassed datapath. This
// implementation lets a hardware-codesign team study the iteration / accuracy
// trade-off in software before committing to silicon.
//
// Algorithm
// ---------
// Two-pass:
//   Pass 1 (rotation mode):   v = 2^d   via   exp(d * ln 2)
//   Pass 2 (vectoring mode):  log2(1 +/- v)
//
// Rotation-mode hyperbolic CORDIC drives z to 0:
//     x_{i+1} = x_i + sigma_i * y_i * 2^-i
//     y_{i+1} = y_i + sigma_i * x_i * 2^-i
//     z_{i+1} = z_i - sigma_i * atanh(2^-i),   sigma_i = sign(z_i)
//
// Starting from (x_0, y_0, z_0) = (1, 0, z), after N iterations:
//     x_N = K_h * cosh(z),  y_N = K_h * sinh(z),  z_N -> 0
// where K_h ~= 1.20749... is the hyperbolic CORDIC gain (product over i of
// 1/sqrt(1 - 2^{-2i})). Then exp(z) = cosh(z) + sinh(z) = (x_N + y_N) / K_h.
//
// Vectoring-mode hyperbolic CORDIC drives y to 0 (sigma_i = -sign(y_i)).
// Starting from (w+1, w-1, 0):
//     z_N -> (1/2) * ln(w)
// so ln(w) = 2 * z_N. Gain cancels because we only consume z.
//
// Convergence and repetitions
// ---------------------------
// Hyperbolic CORDIC, unlike circular CORDIC, requires repeating iterations
// 4, 13, 40, 121, ... to guarantee convergence (the angle radii do not form
// a telescope without these). The sequence is r_{k+1} = 3*r_k + 1, r_0 = 4.
// For software MaxIterations <= 60, only 4, 13, and 40 fall in range.
//
// Range reduction
// ---------------
// Rotation-mode convergence range is |z| <= sum_i atanh(2^-i) ~= 1.118.
// For sb_add we need 2^d for d in [d_floor, 0]; we split d into integer
// and fractional parts (d = q + f, q integer, f in [0, 1)) so 2^d = 2^q * 2^f
// and only the fractional part goes through CORDIC. 2^q is a shift.
//
// sb_sub uses the same reduction but adds a cancellation-regime fallback
// for d in (-1, 0): log2(1 - 2^d) has unbounded slope as d -> 0, and the
// 2^d -> u -> u - 1 path inside CORDIC amplifies any few-ULP noise in u
// into many ULPs in u - 1. At low MaxIterations the residual z that
// cordic_exp leaves behind is larger than the true magnitude of u - 1, so
// the chain produces nonsense (sometimes negative arguments to cordic_log2).
// We resolve this the same way the other software policies do
// (PolynomialAddSub, LookupAddSub, ArnoldBaileyAddSub): direct evaluation
// via cm::log2/cm::exp2 in the d in (-1, 0) band. Hardware retargets of
// this policy would substitute a co-transformation or small lookup here.
//
// Iteration parameterization
// --------------------------
// MaxIterations is a non-type template parameter so a hardware-codesign
// consumer can sweep truncated iteration budgets without recompiling the
// surrounding lns. The default is rbits + 6 iterations, and at least 12
// (#2150): CORDIC converges about one bit per iteration and its error bound is
// 4 * 2^-iterations, so six iterations past rbits keep the error below an
// eighth of a unit and 1 + 1 rounds to 2. The loop is capped at 60 iterations,
// so for rbits > 54 the bound is 4 * 2^-60, up to 2^(rbits - 58) units
// (two units at rbits = 59). The default used to be rbits, which
// ran no iterations at all at rbits = 0 (lns<8,0>: 1 + 1 = 1, 4 + 4 = 4) and
// too few at rbits = 1 (lns<8,1>: 1 + 1 = 2.83), with an error bound of 4 log
// units that let tolerance checks pass anyway.
template<typename Lns>
constexpr unsigned cordic_default_iterations() {
	return (Lns::rbits + 6u < 12u) ? 12u : Lns::rbits + 6u;
}

template<typename Lns, unsigned MaxIterations = cordic_default_iterations<Lns>()>
struct CORDICAddSub {
private:
	// Cap iteration count so the table size and shift exponents stay bounded
	// in pathological instantiations. LNS rbits beyond 60 has no realistic
	// consumer.
	static constexpr unsigned N = (MaxIterations > 60u) ? 60u : MaxIterations;

	static constexpr double LN2     = 0.6931471805599453;   // ln(2)
	static constexpr double INV_LN2 = 1.4426950408889634;   // 1 / ln(2)

	// Hyperbolic-CORDIC repetition indices: 4, 13, 40, 121, ...
	// r_{k+1} = 3 * r_k + 1, r_0 = 4. Required for convergence: without
	// these repeats the post-iteration error envelope blows up past i = 4.
	static constexpr bool is_repeat_iteration(unsigned i) {
		unsigned r = 4u;
		while (r <= 60u) {
			if (r == i) return true;
			r = 3u * r + 1u;
		}
		return false;
	}

	// atanh(2^-i) for i in [1, N+1]. Index 0 is unused.
	// Computed at compile time via sw::math::constexpr_math::log
	// (atanh(x) = 0.5 * ln((1+x)/(1-x))).
	static constexpr std::array<double, N + 2u> make_atanh_table() {
		std::array<double, N + 2u> t{};
		t[0] = 0.0;
		for (unsigned i = 1u; i <= N + 1u; ++i) {
			double x = sw::math::constexpr_math::exp2(-double(i));
			t[i] = 0.5 * sw::math::constexpr_math::log((1.0 + x) / (1.0 - x));
		}
		return t;
	}
	static constexpr auto ATANH = make_atanh_table();

	// Pseudo-rotation shrink factor: product over (i, including repeats) of
	// sqrt(1 - 2^{-2i}). Each hyperbolic pseudo-rotation step multiplies the
	// hyperbolic norm by this factor, so after K iterations the cumulative
	// shrink is K_h_inv ~= 0.82816... (for infinite iterations).
	//
	// For rotation mode starting from (1, 0), the converged state is
	// (x, y) = K_h_inv * (cosh(z_0), sinh(z_0)), so we recover the true
	// hyperbolic vector by dividing out K_h_inv (equivalently, multiplying
	// by the gain K_h = 1 / K_h_inv ~= 1.20749).
	static constexpr double compute_K_h_inv() {
		double K = 1.0;
		for (unsigned i = 1u; i <= N; ++i) {
			double t = sw::math::constexpr_math::exp2(-double(i));
			double factor = sw::math::constexpr_math::sqrt(1.0 - t * t);
			K *= factor;
			if (is_repeat_iteration(i)) {
				K *= factor;
			}
		}
		return K;
	}
	static constexpr double K_H_INV = compute_K_h_inv();
	static constexpr double K_H     = 1.0 / K_H_INV;

	// Rotation-mode hyperbolic CORDIC. Returns exp(z) for |z| <= ~1.118.
	// Starting from (x_0, y_0, z_0) = (1, 0, z) and driving z to 0:
	// after N iterations, (x, y) ~= K_h_inv * (cosh(z), sinh(z)).
	// exp(z) = cosh(z) + sinh(z) = (x + y) / K_h_inv = (x + y) * K_h.
	static constexpr double cordic_exp(double z) {
		double x = 1.0;
		double y = 0.0;
		double zr = z;
		for (unsigned i = 1u; i <= N; ++i) {
			double shift = sw::math::constexpr_math::exp2(-double(i));
			double sigma = (zr >= 0.0) ? 1.0 : -1.0;
			double nx = x + sigma * y * shift;
			double ny = y + sigma * x * shift;
			double nz = zr - sigma * ATANH[i];
			x = nx; y = ny; zr = nz;
			if (is_repeat_iteration(i)) {
				sigma = (zr >= 0.0) ? 1.0 : -1.0;
				double rx = x + sigma * y * shift;
				double ry = y + sigma * x * shift;
				double rz = zr - sigma * ATANH[i];
				x = rx; y = ry; zr = rz;
			}
		}
		return (x + y) * K_H;
	}

	// Compute 2^d for arbitrary d via range reduction:
	// d = q + f with q integer (floor), f in [0, 1). Then 2^d = 2^q * 2^f.
	// 2^f goes through cordic_exp(f * ln 2); 2^q is a binary shift.
	static constexpr double cordic_pow2(double d) {
		// Integer floor without std::floor (cm has no floor exposed).
		int q = static_cast<int>(d);
		if (d < 0.0 && d != static_cast<double>(q)) q -= 1;
		double f = d - static_cast<double>(q);   // f in [0, 1)
		double pow2_f = cordic_exp(f * LN2);
		// Apply 2^q via scaling. Bound q to keep shifts in range.
		if (q >= 0) {
			if (q > 60) return pow2_f * static_cast<double>(1ull << 60) * static_cast<double>(1ull << (q - 60));
			return pow2_f * static_cast<double>(1ull << q);
		}
		int nq = -q;
		if (nq > 60) return pow2_f / static_cast<double>(1ull << 60) / static_cast<double>(1ull << (nq - 60));
		return pow2_f / static_cast<double>(1ull << nq);
	}

	// Vectoring-mode hyperbolic CORDIC, reduced argument. For w in [1, 2)
	// initialize (x, y, z) = (w + 1, w - 1, 0); drive y to 0. Final z = ln(w)/2.
	// The K_h gain applies symmetrically to x and y, so the y/x ratio (which
	// drives z's accumulation) is undistorted.
	static constexpr double cordic_ln_in_unit(double w) {
		double x = w + 1.0;
		double y = w - 1.0;
		double z = 0.0;
		for (unsigned i = 1u; i <= N; ++i) {
			double shift = sw::math::constexpr_math::exp2(-double(i));
			double sigma = (y < 0.0) ? 1.0 : -1.0;
			double nx = x + sigma * y * shift;
			double ny = y + sigma * x * shift;
			double nz = z - sigma * ATANH[i];
			x = nx; y = ny; z = nz;
			if (is_repeat_iteration(i)) {
				sigma = (y < 0.0) ? 1.0 : -1.0;
				double rx = x + sigma * y * shift;
				double ry = y + sigma * x * shift;
				double rz = z - sigma * ATANH[i];
				x = rx; y = ry; z = rz;
			}
		}
		return 2.0 * z;
	}

	// ln(w) for arbitrary w > 0 via range reduction to m in [1, 2).
	static constexpr double cordic_ln(double w) {
		if (w <= 0.0) {
			// Caller should never pass non-positive w; return -inf for safety.
			return -std::numeric_limits<double>::infinity();
		}
		int k = 0;
		double m = w;
		while (m >= 2.0) { m *= 0.5; ++k; }
		while (m < 1.0)  { m *= 2.0; --k; }
		return cordic_ln_in_unit(m) + static_cast<double>(k) * LN2;
	}

	static constexpr double cordic_log2(double w) {
		return cordic_ln(w) * INV_LN2;
	}

public:
	// log2(1 + 2^d) for d <= 0. Beyond d_floor the correction is below the
	// lns ULP and we return 0 directly.
	static constexpr double sb_add(double d) {
		if (d > 0.0) d = 0.0;
		constexpr double d_floor = -(double(N) + 2.0);
		if (d < d_floor) return 0.0;
		double v = cordic_pow2(d);           // v = 2^d in (0, 1]
		double w = 1.0 + v;                  // w in [1, 2]
		// log2(w) with w in [1, 2]: cordic_ln_in_unit is exact for that range.
		return cordic_ln_in_unit(w) * INV_LN2;
	}

	// log2(1 - 2^d) for d < 0. Two regimes:
	//   d in (-1, 0): cancellation. Direct evaluation via cm::log2/cm::exp2.
	//     CORDIC vectoring on log2(1 - 2^d) is ill-conditioned at d -> 0;
	//     at low MaxIterations the residual exp error exceeds the true value
	//     of u - 1 and the chain produces invalid arguments to log. Matches
	//     the cancellation-regime fallback in PolynomialAddSub, LookupAddSub,
	//     and ArnoldBaileyAddSub. Hardware retargets would substitute a
	//     co-transformation or small lookup here.
	//   d in [d_floor, -1]: 1 - 2^d in [0.5, 1), pure CORDIC via range reduction.
	static constexpr double sb_sub(double d) {
		if (d >= 0.0) return 0.0;
		constexpr double d_floor = -(double(N) + 2.0);
		if (d < d_floor) return 0.0;
		if (d > -1.0) {
			double t = 1.0 - sw::math::constexpr_math::exp2(d);
			return sw::math::constexpr_math::log2(t);
		}
		double v = cordic_pow2(d);           // v in (0, 0.5]
		double w = 1.0 - v;                  // w in [0.5, 1)
		return cordic_log2(w);
	}

	static constexpr Lns& add_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<CORDICAddSub>(double(lhs), double(rhs));
		return lhs = result;
	}
	static constexpr Lns& sub_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<CORDICAddSub>(double(lhs), double(-rhs));
		return lhs = result;
	}
};

// ============================================================================
// Algorithm 7: ArnoldCotransformationAddSub -- Novel Cotransformation Combination
// ============================================================================
//
// Implements the "Novel Cotransformation Combination" from
//
//     P. D. Vouzis, S. Collange, and M. G. Arnold,
//     "A Novel Cotransformation for LNS Subtraction,"
//     J. Signal Processing Systems, vol. 58, no. 1, pp. 29-40, Jan. 2010.
//     DOI: 10.1007/s11265-008-0282-7.
//
// for high-accuracy sb_sub. Fills the "fast + faithful" quadrant of the
// add/sub policy matrix: the only Universal policy that delivers within
// ~1 ULP of DirectEvaluation with no runtime transcendentals.
//
// The cancellation singularity at d -> 0 is bypassed by an algebraic
// identity that re-expresses sb_sub(d) in terms of two small auxiliary
// LUTs whose arguments are bounded away from the singularity, plus a
// single call to sb_add (which has no singularity).
//
// Mathematical derivation (paper Eq. 12 and Eq. 18, ported to our convention)
// --------------------------------------------------------------------------
// The dispatcher calls Policy::sb_sub(d) with d <= 0 (d = Lmin - Lmax).
// Let z = -d > 0. Split z = z_h + z_l where z_h is a multiple of
// delta_h = 2^(j - f) (with f = rbits, j = SplitJ) and z_l in [0, delta_h).
//
// Define:
//     F3(z_l) = log2(1 - 2^(-z_l))   for z_l in [0, delta_h)
//     F4(z_h) = log2(1 - 2^(-z_h))   for z_h in [delta_h, e_F4]
//
// Both are sb_sub values at negative arguments; F3 covers the cancellation
// regime (small magnitude), F4 covers the tail (bounded magnitude). The
// LUT contents are precomputed at compile time via cm::log2/cm::exp2 so the
// singular values are baked in exactly -- the runtime path only does
// lookups, not transcendentals.
//
// The Novel Combination then evaluates:
//
//     sb_sub(d) = F4(z_h) + sb_add( F3(z_l) - F4(z_h) - z_h )
//
// (We derive this by applying the paper's Eq. 12 to d_b(-z) using the
//  identity d_b(z) - z = d_b(-z) -- see Vouzis/Collange/Arnold 2010 Sec. 4.1.)
//
// The argument to sb_add is guaranteed to be negative when z_h > z_l > 0
// (the common case after bit-split), so the call lands in sb_add's safe
// domain. sb_add is approximated by the same Mitchell-style interpolation
// table as LookupAddSub -- no cotransformation needed there since sb_add
// has no singularity.
//
// Special cases
// -------------
//   idx_h == 0 (z < delta_h):       result = F3(z_l) directly (z is wholly in F3's domain)
//   z_l == 0  (z exact multiple):    result = F4(z_h) directly (F3(0) = -inf but sb_add(-inf) = 0,
//                                                              so the cotransformation collapses)
//
// SplitJ auto-tune
// ----------------
// The paper's parametric memory-minimization formula gives optimum j for
// each (b, f). For b = 2 we use the closed-form approximation
//     j_opt = (f + 4) / 2
// which matches Table 1 of the paper (f=8 -> j=6 with 99 LUT words). Clamped
// to [2, 14] for safety on extreme rbits.
//
// LUT sizes (b = 2, f = rbits)
// ----------------------------
//     F3:        2^j entries        (z_l grid at ulp = 2^-f spacing)
//     F4:        ~(f+2) * 2^(f-j)   (z_h grid at delta_h spacing, up to e_F4 ~ f+2)
//     sb_add:    2^IndexBits        (Mitchell-style)
//
// Example: lns<32,16>, IndexBits=10, j=10:
//     F3 = 1024, F4 = ~64, sb_add = 1024  -> total ~2112 doubles = 16.5 KB
//
// References
// ----------
//   - Coleman, J. N. (1995). "Simplification of Table Structure in Logarithmic
//     Arithmetic." IEE Electronics Letters, 31, 1905-1906.
//   - Arnold, M. G., Bailey, T. A., Cowles, J. R., Winkel, M. D. (1998).
//     "Arithmetic Co-Transformations in the Real and Complex Logarithmic
//     Number Systems." IEEE TC, 47(7), 777-786.
//   - Arnold, M. G. (2002). "An Improved Cotransformation for Logarithmic
//     Subtraction." Proc. ISCAS'02, 752-755.
//   - Vouzis, P., Collange, S., Arnold, M. (2007). "Cotransformation Provides
//     Area and Accuracy Improvement in an HDL Library for LNS Subtraction."
//     Proc. 10th EUROMICRO DSD, 85-93.
//   - **Vouzis, P. D., Collange, S., Arnold, M. G. (2010). "A Novel
//     Cotransformation for LNS Subtraction." J. Signal Processing Systems,
//     58(1), 29-40.**   (primary reference -- the algorithm shipped here)

namespace detail {

// SplitJ auto-tune for b = 2: minimizes xi_F4 + xi_F3 = (f+2)*2^(f-j) + 2^j.
// Setting derivatives equal gives 2^(2j) = (f+2) * 2^f, i.e. j_opt = (f + log2(f+2))/2.
// For typical rbits (4..24), (f+4)/2 is within +/-1 of optimum.
//
// Capped at 10 to keep F3 (2^j entries) below 1024 -- larger F3 LUTs blow
// out clang's default constexpr step limit during table generation. Users
// wanting paper-optimal j at high rbits can override SplitJ explicitly and
// raise `-fconstexpr-steps` (clang) or `-fconstexpr-ops-limit` (gcc).
constexpr unsigned cotransformation_default_split_j(unsigned f) {
	unsigned j = (f + 4u) / 2u;
	if (j < 2u) j = 2u;
	if (j > 10u) j = 10u;
	return j;
}

}  // namespace detail

template<typename Lns,
         unsigned IndexBits = ((Lns::rbits + 2u < 10u) ? Lns::rbits + 2u : 10u),
         unsigned SplitJ    = detail::cotransformation_default_split_j(Lns::rbits)>
struct ArnoldCotransformationAddSub {
private:
	static constexpr unsigned f = Lns::rbits;

	static_assert(IndexBits < std::numeric_limits<std::size_t>::digits,
	              "ArnoldCotransformationAddSub: IndexBits must fit in std::size_t");
	static_assert(IndexBits < 30u,
	              "ArnoldCotransformationAddSub: IndexBits >= 30 would exceed practical SRAM");
	static_assert(SplitJ >= 1u,
	              "ArnoldCotransformationAddSub: SplitJ must be >= 1");
	static_assert(SplitJ <= 20u,
	              "ArnoldCotransformationAddSub: SplitJ > 20 would exceed practical SRAM");

	// ulp = 2^(-f), the smallest log-domain step
	static constexpr double ulp     = sw::math::constexpr_math::exp2(-double(f));
	// delta_h = 2^(j - f), the bit-split granularity. For j < f, delta_h < 1.
	static constexpr double delta_h = sw::math::constexpr_math::exp2(double(int(SplitJ) - int(f)));
	// e_F4: the smallest z_h above which F4(z_h) is below half-ULP. The function
	// |log2(1 - 2^-z_h)| ~ 2^-z_h / ln(2) for large z_h, so we want z_h ~ f + 2
	// (a safety margin past the strict 2^-z_h < ln(2)*2^-(f+1) threshold).
	static constexpr double e_F4 = double(f) + 2.0;

	// sb_add LUT (same structure as LookupAddSub)
	static constexpr std::size_t sb_table_entries = std::size_t(1) << IndexBits;
	static constexpr double      sb_d_range       = double(f) + 2.0;
	static constexpr double      sb_step          = sb_d_range / double(sb_table_entries);

	static constexpr std::array<double, sb_table_entries + 1u> make_sb_table() {
		std::array<double, sb_table_entries + 1u> t{};
		for (std::size_t i = 0; i <= sb_table_entries; ++i) {
			double d = -double(i) * sb_step;
			t[i] = sw::math::constexpr_math::log2(
			           1.0 + sw::math::constexpr_math::exp2(d));
		}
		return t;
	}
	static constexpr auto sb_table = make_sb_table();

	// F3 LUT: F3[i] = log2(1 - 2^(-i*ulp)) for i = 1, 2, ..., 2^j - 1.
	// Entry F3[0] would be log2(1 - 1) = -infinity; we store a sentinel
	// (the rest of the code short-circuits f3_idx == 0).
	static constexpr std::size_t f3_entries = std::size_t(1) << SplitJ;
	static constexpr std::array<double, f3_entries> make_F3() {
		std::array<double, f3_entries> t{};
		// Sentinel for unused entry 0: a very negative finite value.
		t[0] = -1.0e9;
		for (std::size_t i = 1; i < f3_entries; ++i) {
			double z_l = double(i) * ulp;
			t[i] = sw::math::constexpr_math::log2(
			           1.0 - sw::math::constexpr_math::exp2(-z_l));
		}
		return t;
	}
	static constexpr auto F3_table = make_F3();

	// F4 LUT: F4[k] = log2(1 - 2^(-(k+1)*delta_h)) for k = 0, 1, ..., f4_entries - 1.
	// k = 0 corresponds to z_h = delta_h (smallest positive multiple).
	// Table extends up to z_h ~ e_F4; past that, F4(z_h) is below half-ULP and we
	// clamp to 0 at runtime.
	//
	// Hard-capped at 4096 entries to bound compile time + memory. The product
	// e_F4 * 2^(f-j) grows fast for high rbits; without a cap, lns<32,24> would
	// require ~425K F4 entries (>3 MB) and exceed clang's constexpr step limit.
	// When the LUT is short of e_F4, sb_sub falls back to direct evaluation for
	// z_h beyond the LUT (rare at typical rbits, since the LUT-uncovered tail
	// has small magnitude contribution).
	static constexpr std::size_t F4_HARD_CAP = 4096u;
	static constexpr std::size_t f4_entries_uncapped =
	    static_cast<std::size_t>(e_F4 * sw::math::constexpr_math::exp2(double(int(f) - int(SplitJ))) + 0.99);
	static constexpr std::size_t f4_entries =
	    (f4_entries_uncapped > F4_HARD_CAP) ? F4_HARD_CAP : f4_entries_uncapped;
	// Largest z_h covered by the LUT (past this, sb_sub falls back to direct eval).
	static constexpr double f4_z_h_max = double(f4_entries) * delta_h;
	static constexpr std::array<double, f4_entries> make_F4() {
		std::array<double, f4_entries> t{};
		for (std::size_t k = 0; k < f4_entries; ++k) {
			double z_h = double(k + 1) * delta_h;
			t[k] = sw::math::constexpr_math::log2(
			           1.0 - sw::math::constexpr_math::exp2(-z_h));
		}
		return t;
	}
	static constexpr auto F4_table = make_F4();

public:
	// sb_add(d): linear interp on the Mitchell-style table, same as LookupAddSub.
	static constexpr double sb_add(double d) {
		if (d > 0.0) d = 0.0;
		double abs_d = -d;
		if (abs_d >= sb_d_range) return 0.0;
		double idx_f = abs_d / sb_step;
		std::size_t idx = static_cast<std::size_t>(idx_f);
		double frac = idx_f - double(idx);
		return sb_table[idx] + frac * (sb_table[idx + 1u] - sb_table[idx]);
	}

	// sb_sub(d): Novel Cotransformation Combination.
	static constexpr double sb_sub(double d) {
		if (d >= 0.0) return 0.0;
		constexpr double d_floor = -(double(f) + 2.0);
		if (d < d_floor) return 0.0;
		double z = -d;                              // z > 0

		// Bit-split z = z_h + z_l
		double idx_h_d = z / delta_h;
		std::size_t idx_h = static_cast<std::size_t>(idx_h_d);
		double z_h = double(idx_h) * delta_h;
		double z_l = z - z_h;                       // in [0, delta_h)

		// F3 index (z_l is essentially a multiple of ulp; small rounding noise
		// from cm::log2 is absorbed by the round-to-nearest).
		double f3_idx_d = z_l / ulp;
		std::size_t f3_idx = static_cast<std::size_t>(f3_idx_d + 0.5);
		// Promote z_l rounding up to delta_h into the next d_h bucket.
		if (f3_idx >= f3_entries) {
			f3_idx -= f3_entries;
			++idx_h;
			z_h = double(idx_h) * delta_h;
		}

		if (idx_h == 0) {
			// z = z_l < delta_h: result is F3 directly. z_l > 0 implies f3_idx > 0
			// (else d would have been 0 and the dispatcher would have short-circuited).
			return F3_table[f3_idx];
		}

		// F4 lookup. Beyond the LUT, fall back to direct evaluation -- this
		// only fires when SplitJ + rbits combine to exceed the F4_HARD_CAP
		// (rare; typical instantiations are within budget).
		std::size_t f4_idx = idx_h - 1;
		double F4_neg_zh;
		if (f4_idx < f4_entries) {
			F4_neg_zh = F4_table[f4_idx];
		} else if (z_h >= e_F4) {
			F4_neg_zh = 0.0;
		} else {
			F4_neg_zh = sw::math::constexpr_math::log2(
			                1.0 - sw::math::constexpr_math::exp2(-z_h));
		}

		if (f3_idx == 0) {
			// z exact multiple of delta_h: F3 is sentinel -inf-equivalent,
			// sb_add of that argument would be 0, leaving F4 as the result.
			return F4_neg_zh;
		}

		double F3_zl = F3_table[f3_idx];
		double z_hat = F3_zl - F4_neg_zh - z_h;
		return F4_neg_zh + sb_add(z_hat);
	}

	static constexpr Lns& add_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<ArnoldCotransformationAddSub>(double(lhs), double(rhs));
		return lhs = result;
	}
	static constexpr Lns& sub_assign(Lns& lhs, const Lns& rhs) {
		double result = detail::gauss_log_add<ArnoldCotransformationAddSub>(double(lhs), double(-rhs));
		return lhs = result;
	}
};

// ============================================================================
// Customization point: traits class
// ============================================================================
//
// Default specialization picks DoubleTripAddSub. Users override per
// instantiation:
//
//     namespace sw::universal {
//         template<>
//         struct lns_addsub_traits<lns<16, 8, std::uint16_t>> {
//             using type = DirectEvaluationAddSub<lns<16, 8, std::uint16_t>>;
//         };
//     }

template<typename Lns>
struct lns_addsub_traits {
	using type = DoubleTripAddSub<Lns>;
};

template<typename Lns>
using lns_addsub_algorithm_t = typename lns_addsub_traits<Lns>::type;

// ============================================================================
// Per-algorithm tolerance contract (for regression suite consumers)
// ============================================================================
//
// Each policy advertises an upper bound on the **log-domain** error of its
// add_assign / sub_assign results, so a regression test that must work with
// any configured algorithm can derive the right value-domain tolerance. For
// most policies that is the error of their sb_add(d) / sb_sub(d). A bound of
// 0 means the results are correctly rounded: LookupAddSub's are (#2305),
// though its sb_add / sb_sub remain the raw table approximations.
//
// We track log-domain rather than value-domain error because of the
// encoding-boundary amplification:
//
//   Algorithm log-domain error E can shift the encoded result by up to
//   ceil(E / 2^-rbits) ULPs (plus 1 for rounding noise). One lns ULP in
//   the encoding maps to a value-domain relative error of (2^(2^-rbits) - 1),
//   which is 19% at rbits=2 but only 0.27% at rbits=8 -- so a flat
//   per-algorithm value-domain bound would be wrong by orders of magnitude
//   across configurations. The helper below derives the correct tolerance
//   from the algorithm's log-domain bound and the LnsType's rbits.
//
// Bounds (matching the benchmark envelopes from
// benchmark/performance/arithmetic/lns/log_add_algorithms.cpp):
//
//   DoubleTripAddSub          -- 0 (correctly rounded at every width since #2128)
//   DirectEvaluationAddSub    -- 0 (oracle, by construction)
//   LookupAddSub<Lns, N>      -- 0 (correctly rounded since #2305: the table, checked by its error bound)
//   PolynomialAddSub          -- ~5e-6 log-domain (degree-7 truncation)
//   ArnoldBaileyAddSub        -- ~0.025 log-domain (piecewise-linear secant)
//
// Users specializing the traits to a custom algorithm must specialize this
// trait too (default is 0, forcing bit-exact comparison).

template<typename Alg>
struct lns_addsub_log_error_bound {
	static constexpr double value = 0.0;  // default: exact
};

template<typename Lns>
struct lns_addsub_log_error_bound<DoubleTripAddSub<Lns>> {
	static constexpr double value = 0.0;
};
template<typename Lns>
struct lns_addsub_log_error_bound<DirectEvaluationAddSub<Lns>> {
	static constexpr double value = 0.0;
};
template<typename Lns, unsigned IndexBits>
struct lns_addsub_log_error_bound<LookupAddSub<Lns, IndexBits>> {
	// Correctly rounded since #2305: the table's estimate is checked against its error bound.
	static constexpr double value = 0.0;
};
template<typename Lns>
struct lns_addsub_log_error_bound<PolynomialAddSub<Lns>> {
	// Degree-7 (1+x)/(1-x) truncation: x^9/9 at x=1/3 gives 5.6e-6.
	static constexpr double value = 1.0e-5;
};
template<typename Lns>
struct lns_addsub_log_error_bound<ArnoldBaileyAddSub<Lns>> {
	// Piecewise-linear secant error worst case ~0.02 log-domain.
	static constexpr double value = 2.5e-2;
};
template<typename Lns, unsigned MaxIterations>
struct lns_addsub_log_error_bound<CORDICAddSub<Lns, MaxIterations>> {
	// CORDICAddSub caps its runtime loop at N = min(MaxIterations, 60) to keep
	// the atanh table size and shift widths bounded. The error bound must
	// reflect the iterations actually run, not the template argument -- using
	// MaxIterations directly would underestimate the tolerance for
	// MaxIterations > 60 and cause spurious regression failures.
	static constexpr unsigned effective_iterations =
	    (MaxIterations > 60u) ? 60u : MaxIterations;
	// Hyperbolic CORDIC converges one bit per iteration. The rotation +
	// vectoring chain plus the cancellation-regime argument transform leave a
	// few-ULP residual; a 4 * 2^-effective_iterations engineering bound covers
	// the envelope observed empirically in the cordic_precision_assessment tool.
	static constexpr double value =
	    4.0 * sw::math::constexpr_math::exp2(-double(effective_iterations));
};
template<typename Lns, unsigned IndexBits, unsigned SplitJ>
struct lns_addsub_log_error_bound<ArnoldCotransformationAddSub<Lns, IndexBits, SplitJ>> {
	// Novel Cotransformation Combination achieves faithful rounding: the
	// sb_add interpolation error is ~step^2/8 = (sb_d_range/2^IndexBits)^2/8,
	// and the cancellation regime is handled exactly via F3/F4 LUTs at compile
	// time. Worst-case log-domain error is dominated by the sb_add linear-interp
	// envelope plus a few ULPs. A 2 * 2^-rbits engineering bound matches the
	// "within 1 ULP of DirectEvaluation" target from Vouzis/Collange/Arnold 2010.
	static constexpr double value =
	    2.0 * sw::math::constexpr_math::exp2(-double(Lns::rbits));
};

template<typename Alg>
inline constexpr double lns_addsub_log_error_bound_v = lns_addsub_log_error_bound<Alg>::value;

// Compare two lns values using the active algorithm's tolerance contract.
// Bit-exact for exact algorithms (rel_tol == 0); for approximate algorithms,
// derive a value-domain relative tolerance from the log-domain error bound
// and the LnsType's rbits, accounting for encoding-boundary ULP shifts.
template<typename LnsType>
constexpr bool lns_eq_within_alg_tolerance(const LnsType& c, const LnsType& cref) {
	using Alg = lns_addsub_algorithm_t<LnsType>;
	constexpr double E = lns_addsub_log_error_bound_v<Alg>;
	// Both-NaN counts as equivalent in regression terms (lns has no payload
	// distinction, and IEEE-defined NaN != NaN would otherwise spuriously
	// fail symmetric NaN-propagation cases). One-sided NaN is always a fail.
	if (c.isnan() && cref.isnan()) return true;
	if (c.isnan() != cref.isnan()) return false;
	if constexpr (E == 0.0) {
		return c == cref;
	}
	else {
		if (c == cref) return true;

		// One lns ULP in log domain.
		constexpr double log_ulp = 1.0 / static_cast<double>(1ull << LnsType::rbits);
		// Max ULPs the algorithm error can shift the encoded result, plus
		// 2 for boundary-rounding noise. (The +2 covers a half-ULP rounding
		// on each side of a boundary.)
		constexpr double ulp_shift = (E / log_ulp) + 2.0;
		// Value-domain relative error for that ULP shift:
		//   |2^(N * log_ulp) - 1| where N = ulp_shift.
		// For small N * log_ulp this is approximately N * log_ulp * ln(2);
		// for large it grows exponentially. Use cm::exp2 for the exact form.
		constexpr double rel_tol =
			sw::math::constexpr_math::exp2(ulp_shift * log_ulp) - 1.0;

		// In the log domain, where the bound E is stated: the two exponents may differ by ulp_shift
		// units. This compared values with the magnitude floored at 1, an absolute error below 1, so
		// any result smaller than 1 passed with a relative error of up to rel_tol / |ref| (#2150).
		if (c.iszero() || cref.iszero() || c.sign() != cref.sign()) return false;
		// The distance is formed exactly: in unsigned arithmetic for int64 exponents (through double,
		// 2^60 and 2^60 + 64 compared equal), in efloat for wider ones.
		(void)rel_tol;
		int64_t kc = 0, kref = 0;
		if (lns_rounding::exponentInt64(c, kc) && lns_rounding::exponentInt64(cref, kref)) {
			const uint64_t distance = (kc >= kref) ? static_cast<uint64_t>(kc) - static_cast<uint64_t>(kref)
			                                       : static_cast<uint64_t>(kref) - static_cast<uint64_t>(kc);
			return static_cast<double>(distance) <= ulp_shift;
		}
		const lns_rounding::E d = lns_rounding::exponentOf(c) - lns_rounding::exponentOf(cref);
		return abs(d) <= lns_rounding::E(ulp_shift);
	}
}

}}  // namespace sw::universal
