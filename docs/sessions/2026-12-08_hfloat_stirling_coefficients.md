# Development Session: hfloat Stirling Coefficients for Any Precision

**Date:** 2026-12-08
**Status:** Complete -- 1 PR merged, #2190 closed, 1 defect filed (#2192)
**Focus:** Remove the exponential cost and the 140-hex-digit limit of hfloat's lgamma and tgamma
(#2190, a follow-up of #2189), after filing the exponent overflow found while testing erf.
**Issue closed:** #2190
**PR merged:** #2193 (da267402)
**Issue filed:** #2192

## Session Overview

| work | issue | PR | merge |
|---|---|---|---|
| hfloat exponent arithmetic overflows `int` for es >= 29 | #2192 | (filed) | |
| lgamma's Stirling coefficients generated for the precision | #2190 | #2193 | da267402 |

## Key Decisions

- **#2192 is wider than the division it was found in.** While testing erf on hfloat<6,29> in #2189,
  `minpos / maxpos` came out wrong. Reproducing it on main showed that every operation forming
  4 times the hex exponent in `int` overflows once es >= 29:
  - hfloat<6,29>: `minpos * minpos` and `minpos / maxpos` give maxpos;
  - hfloat<6,30>: `minpos / maxpos` gives 1 and `double(minpos)` gives inf;
  - hfloat<6,31> does not compile (`1 << es` in the bias).

  The issue lists the UBSan sites (`floor_div4`, `normalize_chop`, the conversion to double) and
  asks for 64-bit exponent arithmetic plus a `static_assert` on es.
- **Coefficients from the tangent numbers, in relative arithmetic.** c_k = B_2k / (2k (2k - 1)) =
  (-1)^(k-1) T_k / ((2k - 1) 2^2k (2^2k - 1)). Brent and Harvey's recurrence for T_k uses only
  products by small integers and sums of positive values, so its relative error grows by a few
  units per step. Exact Bernoulli numbers would need integers of some 2K log2 K bits.
- **Z0 and K are chosen together, by cost.** `plan_stirling(P)` picks the cheapest shift target Z0
  and number of terms K whose first term left out is below 2^-(P + 16). Both grow linearly with P:
  Z0 = 97 and K = 61 at hfp128's second evaluation, and Z0 = 939 and K = 546 at 500 hex digits.
  The cost weights (one product per shift step, about three per term) were measured. The result
  hardly depends on them.
- **The next term bounds the rest.** Stirling's series envelops lgamma for z > 0, so the sum stops
  at the plan's K + 1st term, or at the first term below 2^-(P + 4), and adds that term's magnitude
  to the error. No closed-form tail bound is needed.
- **The time budget is a count, not a clock.** #2190's checklist asked for tests "within a time
  budget". The test bounds the plan instead (Z0 <= P/4 + 8, K <= P/6 + 8 from 104 to 4224 bits).
  That bound holds under the -O0 sanitizer and coverage builds and the emulated CI targets.
  CodeRabbit's pre-merge "Linked Issues" check asked for a per-call budget. The reply explained
  that the plan bounds each call's products, and that a counter would add test-only state to the
  kernel.

## Implementation Details

All in `include/sw/universal/number/hfloat/math/hex_erf_gamma_kernel.hpp` unless noted:

- **`stirling_coefficients<GE>()`** generates |c_1| .. |c_(K+1)| once per engine at P + 32 bits,
  with tracked errors, and stores them at the series' P + 16 bits. The helpers:
  - `mul_small` and `div_small` work limb by limb, since a full product costs the square of the
    engine integer's width;
  - `rel_scale` and `rel_add` handle relative values;
  - division by 2^2k - 1 is a geometric series of shifts.
- **The series** reads each term c_k / z^(2k - 1) as a relative value at P fraction bits.
  `rel_mul_lean` uses one full product and bounds the error by shifts (at most twice the exact
  bound). `units_above` turns a term's error into whole units.
- **The shift** now goes up to the plan's Z0, which no longer has to be a power of two.
- **`msb_of`** (`hex_kernel.hpp`) scans limbs instead of bits. Every hfloat kernel calls it on each
  trim. Results are unchanged.
- **The width limit is gone:** `gamma_supported` and its two `static_assert`s are removed from
  `math/functions/error_and_gamma.hpp`.

## Technical Insights

- **A fixed left shift lost the small coefficients' precision.** The first version widened T_k by
  32 bits before dividing by 2k - 1, but T_1 = 1 has one bit, so c_1 kept 33. The tracked error
  was right, so Ziv's first and second evaluations could not decide. The last pass truncated
  anyway, and the golden tables caught it at about 1e-12 relative. The fix widens to keep + 16
  bits. The kernel-bounds test passed throughout, because the bound was honest. It now also checks
  that the bound is tight (below 2^20 z units).
- **blockbinary's right shift clears vacated bits one at a time.** `operator>>=` ends with a
  `setbit` loop over the shifted-out range. That is a few hundred iterations per trim, more than
  a full 544-bit product. It is a large part of what remains of the series' cost, and of every
  hfloat kernel's. It was not changed here.
- **Error bounds:** `lgamma_pos`'s bound fell from 2^111 units to about 2^12. The 128 guard bits
  of the gamma engine stay: they still serve lgamma near its zeros and the exponent of tgamma.

## Testing & Validation

- **New tests** in `static/float/hfloat/math/error_and_gamma.cpp`:
  - `VerifyGammaAtWidth<100>` (level 1) and `<500>` (level 2): lgamma(1/2), lgamma(5/2),
    tgamma(-5/2), tgamma(1/3) and lgamma(1000.25), through both Ziv evaluations, against mpmath at
    9000 bits;
  - `VerifyKernelBounds`: z past Z0, bound tightness, and the plan's cost budget.
- **Random arguments against mpmath:** 3,600 erf/erfc/tgamma/lgamma cases across hfp32, hfp64,
  hfp128 and hfloat<40>, bit for bit, and the same 3,600 through the second evaluation alone.
- **Builds:** all 17 hfloat tests pass under gcc and clang with no warnings. ASan and UBSan are
  clean. Main's headers cannot compile the new test (hfloat<500,7> hits the old `static_assert`).
- **CI:** the Coverage job failed twice before any test ran: apt could not install lcov, and the
  job reported an unhealthy runner. A rerun passed each time.

## Performance Characteristics

| lgamma, per call | main | #2193 |
|---|---|---|
| hfp32 | 79 us | 69 us |
| hfp64 | 87 us | 97 us |
| hfp128 | 185 us | 164 us |
| hfloat<40> | 445 us | 244 us |
| `lgamma_pos` at 448 bits (hfp128, second evaluation) | 1,170 us | 340 us |
| hfloat<500,7> lgamma(1/2) | does not compile | 66 ms |

The first call at each precision also generates the coefficients: 8 ms at 100 hex digits and
0.4 s at 500.

## Next Steps

- #2192: hfloat exponent arithmetic in 64 bits, and a bound on es.
- blockbinary's bit-by-bit cleanup in `operator>>=`: not filed.
- #2185: the UBSan timeout of `cfloat_exact_reference` stays open.

## References

- Kernel: `include/sw/universal/number/hfloat/math/hex_erf_gamma_kernel.hpp`
- R. P. Brent and D. Harvey, "Fast computation of Bernoulli, Tangent and Secant numbers" (2011)
- Previous session: `docs/sessions/2026-12-07_hfloat_native_math_and_multidouble_exp2_exp10.md`
