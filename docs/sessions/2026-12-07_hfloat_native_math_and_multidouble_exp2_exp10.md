# Development Session: hfloat Native Math, and exp2/exp10 for the Multi-Doubles

**Date:** 2026-12-07
**Status:** Complete -- 4 PRs merged, #2175, #2176 and #2179 closed, 1 follow-up filed (#2190)
**Focus:** Finish the hfloat follow-ups of the math library benchmark (#2164): the functions that
still went through double after #2167 moved sqrt, exp and log onto the hex significand. Also fix
the multi-double exp2 and exp10, which lost bits through a rounded x ln 2.
**Issues closed:** #2175, #2176, #2179
**PRs merged:** #2184, #2186, #2188, #2189
**Issue filed:** #2190

## Session Overview

| work | issue | PR | merge |
|---|---|---|---|
| hfloat pow, hypot, fmod, remainder, hyperbolic functions | #2175 | #2184 | b1f6bff0 |
| dd, qd and cascades: exact reductions for exp2 and exp10 | #2179 | #2186 | b309f0ce |
| hfloat sin, cos, tan, asin, acos, atan, atan2 | #2176 (part) | #2188 | d8d278af |
| hfloat erf, erfc, tgamma, lgamma | #2176 | #2189 | 6544b253 |

#2176 was split into two PRs, trigonometry first, as #2173 was for dfloat. Each half added a kernel
header and a test of several hundred lines. The erf/gamma kernel reuses `trig_engine` and
`rel_trim` from the trigonometry kernel. The user admin-merged each PR.

With these, every hfloat math function is hex-native. Before them, hfp64's 56 and hfp128's 112
fraction bits were cut to 53, and the double result was rounded to nearest before it was
truncated.

## Key Decisions

- **Native, not efloat (user, carried from #2164).** Every kernel computes on binary integers in
  the fixed-point engine of #2167 (`math/hex_kernel.hpp`). Its result is truncated once, as
  System/360 does, after a Ziv test at P1 = fbits + 40 and P2 = 2 fbits + 96 bits.
- **HFP has no NaN or infinity, so the #2167 convention carries over.** A domain error gives 0
  with EDOM. A pole or an overflow saturates with ERANGE. An underflow gives 0 with ERANGE.
- **A table limit is an error, not a silent wrong answer.** The trigonometric reduction stores
  4096 bits of 2/pi. An argument past them, possible only with a wide exponent field (hfloat<6,12>
  at 16^1500), gives 0 with EDOM. The second evaluation's window draws that line for both
  evaluations, so whether an argument is in the domain does not depend on its result.
- **The gamma functions stop at 140 hex digits.** lgamma's argument shift costs twice as much
  for every 61 bits of precision (see Technical Insights). A `static_assert` in tgamma and lgamma
  stops formats past 140 hex digits at compile time and cites #2190. The fix, coefficients
  generated for the precision in use, is filed there and not done here.
- **One behaviour change per PR.** Each squash commit carries a `BEHAVIOUR-CHANGE` trailer:
  results that were double-accurate are now hex-native and truncated, and several special values
  set errno where they did not.

## Implementation Details

### #2175: pow, hypot, fmod, remainder, hyperbolic (#2184)

- **fmod and remainder are exact.** They work on the significands. The exponent gap is reduced
  with 2^g mod |y| by repeated squaring, so fmod(16^2000, 3) takes a few dozen products.
- **hypot** sums the aligned squares exactly and takes one integer square root.
- **pow** forms every dyadic result exactly: powers of 2, integer powers of the significand, and
  fractional powers A / 2^b of a perfect 2^b-th power. A Ziv test can never decide such a value,
  because it lies on a hex-digit boundary. Any other power is exp(y log|x|), with es + 24 more bits
  for log.
- **The hyperbolic functions** use series in an exact x near 0, and exp or log with exact integer
  square roots away from 0.

### #2179: multi-double exp2 and exp10 (#2186)

- Both moved into the shared `multidouble_exact.hpp`, next to #2168's `reduce_ln2`.
- **exp2** splits x = n + f exactly and returns ldexp(exp(f ln 2), n). An integer x gives 2^n
  exactly.
- **exp10** forms x ln 10 - m ln 2 as an exact sum of `two_prod`s with five-double constants. The
  representable powers 10^k come out exactly.
- dd exp2 kept 98.5 of 106 bits at x = 772.8 before, and exp2(dd(100)) was not exactly 2^100.

### #2176, first half: trigonometry (#2188, `math/hex_trig_kernel.hpp`)

- **Reduction by pi/2** is binary Payne-Hanek. The window carries fbits + 64 extra bits, so the
  remainder keeps P bits even next to a multiple of pi/2. The hardest hfp128 argument leaves a
  remainder of 2^-119.3.
- **sin r = r S(r^2)** keeps a tiny r relative.
- **atan** moves the argument to the nearest i/16, with constants cached per precision.
- **asin and acos** use atan of x / sqrt(1 - x^2) and of its inverse, with 1 - x^2 exact.
- **atan2** follows the C99 quadrants. HFP has no signed zero.

### #2176, second half: erf and gamma (#2189, `math/hex_erf_gamma_kernel.hpp`)

- **erf** is (2x / sqrt(pi)) e^(-x^2) times a series of positive terms, so it keeps its relative
  precision.
- **erfc** is 1 + erf(|x|) for x < 0. For small positive x it is 1 - erf(x) at 2P + 32 bits.
  Past that it uses the asymptotic series, down to the format's own underflow.
- **lgamma** is Stirling's series with 30 exact coefficients, after the argument is shifted up to
  Z0 = 2^((P + 118) / 61 + 1). x < 0 uses the reflection formula.
- **tgamma:**
  - (n - 1)! exactly for a positive integer n <= 300;
  - exp of lgamma otherwise;
  - a dedicated branch for a tiny x;
  - saturation past 2^(P + 16).
- **The error bound of every series is tracked term by term**, in a narrow error integer of
  nb + 160 bits. A fixed allowance had been too small at the extremes.

## Technical Insights

- **Ziv's second evaluation needs its own tests.** It runs only when the first cannot decide, so
  random tests almost never reach it. A test hook, `hfloat_kernel::ziv_last_pass_only`, skips the
  first evaluation. The golden tables and the sweeps pass through the second evaluation alone.
- **Stirling's coefficients set the cost.** With a fixed table of 30 terms, the series reaches
  2^-P only once z^61 > 2^(P + 118). The shift up to that z costs twice as much for every 61 bits:
  - 128 products for hfp128;
  - 4,096 at about 100 hex digits;
  - 2^36 at 460 hex digits.

  Coefficients generated for the precision would make the shift linear in P (#2190).
- **Formats at the edges found most of the defects.** The tests now include:
  - hfloat<1,1>, which holds neither 1 nor 2: erfc(0) must set ERANGE, and lgamma's root test
    must ask whether 2 is representable;
  - hfloat<6,12> and hfloat<6,29>, whose exponents pass the engine integer's width: tiny
    arguments take lgamma = -ln|x| directly, and erf's scales are computed in long long;
  - hfloat<60,8>, which holds 64! exactly;
  - hfloat<2,12>, where tgamma at tiny powers of two is 1/x truncated.
- **CodeRabbit found real defects in #2189 over several rounds.** Among them:
  - error bounds that did not cover the dropped terms;
  - lgamma at 2^P and past it;
  - exact factorials beyond 64!;
  - the constant ln(2 pi)/2, whose error was not carried into lgamma's bound.

  Each fix has a test that fails without it. One finding, that lgamma's cost at high precision
  was too high, was rejected with a citation of #2190.

## Testing & Validation

- **New tests:** `static/float/hfloat/math/pow_hyperbolic.cpp`, `trigonometry.cpp` and
  `error_and_gamma.cpp`. Each has truncated mpmath golden tables for hfp32, hfp64 and hfp128,
  special values and errno, and wide or narrow formats. `error_and_gamma.cpp` also checks the
  kernels' error intervals against a 400-bit evaluation.
- **Random arguments against mpmath, bit for bit:**
  - pow/hyperbolic: 9,200 random and 1,104 edge cases;
  - trigonometry: 3,900 random and 1,228 edge cases;
  - erf/gamma: 6,000 random and 743 edge cases, also through the second evaluation alone.
- **Multi-doubles:** `VerifyExp2Exp10` checks random arguments against ereal<8>, every 2^k
  exactly and every representable 10^k exactly. It runs in the five `exponent.cpp` suites, and it
  failed 2015 to 2175 cases per type before the fix.
- **Builds:** all 17 hfloat tests and all 155 multi-double tests pass under gcc and clang with no
  warnings. ASan and UBSan are clean on the new hfloat tests. Every new test fails on main.

## Performance Characteristics

| hfp32 / hfp64 / hfp128 | before (through double) | after, per call |
|---|---|---|
| fmod, hypot | 0.04-0.06 us | 1.2-3.4 us |
| hyperbolic functions | 0.04-0.07 us | 3.4-11.6 us |
| pow | 0.05 us | 11 / 15 / 31 us |
| trigonometric functions | 0.05 us | 4-47 us |
| erf, erfc, tgamma, lgamma | 0.05 us | 0.05-0.6 ms |

This is the trade-off #2167 made for exp and log.

## Next Steps

- #2190: Stirling coefficients generated for the precision in use, so lgamma and tgamma scale
  past 140 hex digits.
- The optional hfp32 fast path of #2175 was not done.
- Offered and not filed: hfloat<6,29> division overflow, found while testing erf's scales.
- #2161 stays open until Ubuntu's QEMU carries the `xststdcsp` fix.

## References

- Kernels: `include/sw/universal/number/hfloat/math/hex_kernel.hpp`, `hex_trig_kernel.hpp`,
  `hex_erf_gamma_kernel.hpp`; `include/sw/universal/number/shared/multidouble_exact.hpp`
- Previous session: `docs/sessions/2026-12-06_dfloat_pow_trig_erf_and_gamma.md`
