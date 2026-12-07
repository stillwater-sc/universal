# Development Session: dfloat pow, Trigonometry, erf and Gamma

**Date:** 2026-12-06
**Status:** Complete -- 3 PRs merged, #2172 and #2173 closed
**Focus:** Finish the dfloat follow-ups of the math library benchmark (#2164): the functions that
still went through double after #2166 moved exp and log onto the decimal significand.
**Issues closed:** #2172, #2173
**PRs merged:** #2180, #2181, #2182

## Session Overview

| work | issue | PR | merge |
|---|---|---|---|
| pow, hypot, fmod, remainder, hyperbolic functions | #2172 | #2180 | 4d32cbc2 |
| sin, cos, tan, asin, acos, atan, atan2 | #2173 (part) | #2181 | 27055103 |
| erf, erfc, tgamma, lgamma | #2173 | #2182 | 858575c7 |

#2173 was split in two PRs, trigonometry first, because each half added its own kernel header and
test of several hundred lines. The erf/gamma branch was stacked on the trigonometry branch, never
pushed until #2181 merged, then rebased onto main. Its tree was byte-identical to the tested one,
so no force-push was needed. The user admin-merged each PR.

With these, every dfloat math function is decimal-native. The only remaining `double(x)` in
`dfloat/math/functions/` is in comments that record what the functions used to do.

## Key Decisions

- **Native, not efloat (user, carried from #2164).** Every kernel computes on decimal integers in
  the fixed-point engine of #2166 (`math/decimal_kernel.hpp`) and rounds once after its Ziv test.
- **A table limit is an error, not a silent wrong answer.** Payne-Hanek needs digits of 2/pi past
  the argument's exponent. They are stored to 8000 digits, which covers every dfloat with es <= 12
  up to 1605 digits. Past them, sin/cos/tan return NaN with EDOM.
- **The correct-rounding claim is qualified.** ziv's second evaluation is rounded without a test.
  It is correctly rounded unless the exact result lies within about 10^-(2 ndigits + 30) of a
  midpoint. Its precision is capped at 210 digits, so the closeness bound holds up to 85 digits.
  For 86 to 194 digits it is weaker. That cap predates this work (#2166) and is not filed.
- **One CHANGELOG behaviour change per PR.** Each squash commit carries a `BEHAVIOUR-CHANGE`
  trailer: results that were double-accurate are now correctly rounded, and several special values
  set errno where they did not.

## Implementation Details

### #2172: pow, hypot, fmod, remainder, hyperbolic

- **fmod and remainder are exact.** Both work on the significands, and 10^g mod |y| (by squaring)
  reduces the exponent gap. remainder gets the quotient's parity from a reduction mod 2|y|.
- **hypot** sums the aligned squares exactly and rounds one integer square root, with a sticky
  digit.
- **pow** follows the special-value table of C99 F.9.4.4. Some powers are computed exactly and
  rounded once:
  - an integer y whose power has at most 2 ndigits + 4 digits;
  - an exact fractional power y = N/D with D = 2^a 5^b (`pow_rational`), for example
    pow(25, 5.5) = 5^11, a rounding midpoint.

  Any other power is exp(y log|x|), with log near 1 in the log1p factor form.
- **The hyperbolic functions** use factor forms near 0, with x exact. Away from 0 they use exp on
  the decimal exponent, an integer square root for asinh and acosh, and two exact logs for atanh.

### #2173, first half: trigonometry (`math/decimal_trig_kernel.hpp`)

- **Reduction by pi/2** is Payne-Hanek on the decimal digits of 2/pi:
  - digits that contribute a multiple of 4 are never read;
  - the window grows with the cancellation, so r keeps P + 12 significant digits;
  - the hardest arguments cancel 10, 19 and 38 digits in decimal32, decimal64 and decimal128.
- **sin r = r S(r^2)** keeps a tiny r relative.
- **atan** moves y by the nearest i/10.
- **asin and acos** take atan of the smaller over the larger of |x| and sqrt(1 - x^2), with
  1 - x^2 exact.
- **atan2** follows C99 F.9.1.4.

### #2173, second half: erf and gamma (`math/decimal_erf_gamma_kernel.hpp`)

- **erf and erfc for x^2 < 2.3 (P + 3)** use the alternating Taylor series. Its working precision
  is chosen from x, because the terms grow to e^(x^2) before they cancel. Past that, erfc uses its
  asymptotic series, with e^(-x^2) from the exp kernel.
- **lgamma** is Stirling's series:
  - its 60 coefficients B_2k / (2k (2k - 1)) are stored as exact fractions;
  - x is shifted up until the tail is below 10^-(P + 3);
  - for x < 0, it reflects through the exact distance to the nearest integer.
- **tgamma:**
  - exact factorials for small positive integers;
  - exp(lgamma) otherwise;
  - for x < 0, pi / (sin(pi x) Gamma(1 - x)).

## Technical Insights

- **The Stirling coefficients amplify truncation.** They reach 10^113, so a power of 1/z truncated
  at P digits lost 40 digits of a 200-digit lgamma. The sum now carries 125 guard digits.
- **gcc constant-evaluated the static tables.** It tried to constant-initialize them for every
  instantiation, which took the erf/gamma test from 24 s to 103 s to compile. A non-constexpr call
  inside each static initializer (`runtime_only()`) stops it.
- **A sticky digit moves the center.** `decide_wide` cuts a wide V to ndigits + 30 digits and
  keeps a sticky digit. That digit moves the center by up to 9 units at the cut scale, so the
  error allowance must be 10 units, not 2. With 2, an interval that held a midpoint could be
  decided (local CodeRabbit review).
- **Near a pole, reflection lifts tiny results back into range.** For x < 0 the underflow cutoff
  on lgamma(1 - x) must add the bound on 1/|sin(pi x)|. Without it, decimal32 tgamma(-72.00001),
  a representable subnormal -163e-101, came out as -0 (CodeRabbit on #2182).
- **atan's midpoint bias applies only to an exact ratio.** The factor form must stay below z when
  its series vanishes, but only when the ratio y/x was exact. A truncated ratio already lies below
  the true value (CodeRabbit on #2181).
- **CodeRabbit found real defects in all three PRs**, among
  them:
  - pow(-1, 1e60) was inf;
  - pow(25, 5.5) missed ties-to-even;
  - dfloat<300> cos ran past the stored 2/pi;
  - the exact-factorial overflow returned inf without ERANGE;
  - lgamma's finite overflow left errno unset.

  Each fix has a test that fails without it.

## Testing & Validation

- **New tests:** `static/float/dfloat/math/pow_hypot_fmod_hyperbolic.cpp`, `trigonometry.cpp` and
  `error_and_gamma.cpp`. Each has mpmath golden tables for decimal32, decimal64 and decimal128
  (BID and DPD), exact cases, special values and dfloat<200> checks.
- **Random arguments against mpmath:**
  - trigonometry: 2315 + 1175 per format;
  - erf/gamma: 14,400 across seeds, plus 108 edge cases;
  - negative tgamma near the underflow edge: 6435.

  The only mismatches were artifacts of the checker's atan2 underflow model.
- **Builds:** all 25 dfloat tests pass under gcc and clang with no warnings. ASan and UBSan are
  clean on the new tests. Every new test fails on the old headers.

## Performance Characteristics

| decimal128 | time per call |
|---|---|
| sin, cos, tan, atan | 30-200 us |
| erf, erfc | 0.3-0.9 ms |
| tgamma, lgamma | 0.06-0.5 ms |

Two changes brought erf and gamma from 5 ms down to these times:
- `decide_wide` trims V and its error to ndigits + 30 digits before rounding;
- `fast_digits` counts digits by bisection over cached powers of 10.

## Next Steps

- #2175, #2176: the same native math for hfloat, plus an hfp32 fast path.
- #2179: the multi-double exp2 and exp10 lose up to 8 bits through a rounded x ln 2 / x ln 10.
- ziv's 210-digit cap on the second evaluation (86-194 digit dfloats): not filed.
- #2161 stays open until Ubuntu's QEMU carries the `xststdcsp` fix.

## References

- Kernels: `include/sw/universal/number/dfloat/math/decimal_kernel.hpp`,
  `decimal_trig_kernel.hpp`, `decimal_erf_gamma_kernel.hpp`
- Previous session: `docs/sessions/2026-12-06_native_math_for_dfloat_hfloat_and_the_multidoubles.md`
