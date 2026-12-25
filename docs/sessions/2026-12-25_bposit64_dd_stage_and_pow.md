# Development Session: bposit<64,6,5> Double-Double Stage, and bposit and lns pow (issues #2281, #2299, #2310)

**Date:** 2026-12-23 to 2026-12-25
**Status:** #2281, #2299 and #2310 closed
**Focus:** three findings of the width-class mathlib benchmark. `bposit<64,6,5>` was 4 to 140 times slower
than the 48-bit class (#2281), its `pow` saturated in-range results (#2299), and `lns` `pow` went
through `double` from 32 bits (#2310, filed this session).
**PRs merged:** #2311 (4f08dab5, bposit dd stage), #2312 (8c48888a, bposit pow screen), #2313
(a5039469, lns pow)

## Decisions (user, 2026-12-23)

- **Scope of the dd stage (#2281).** Ten functions get a double-double stage before quad-double:
  `sqrt`, `cbrt`, `exp`, `exp2`, `exp10`, `expm1`, `log`, `log2`, `log10` and `log1p`. The
  trigonometric, hyperbolic and error functions and `pow` keep quad-double alone.
- **The dd error budget.** 2^-90 relative.

## What was built

- **bposit dd stage (#2311).**
  - **The Ziv stages.** `evaluate_dd` (`bposit/math/correctly_rounded.hpp`) runs libm, then dd at
    2^-90, then qd at 2^-170. libm runs only when the type is exact in double. Each stage's result
    is taken only when it is clear of a rounding boundary by that stage's bound.
  - **The kernels.** dd's own `sqrt`, `cbrt` and `exp` family. `log_dd` and `log1p_dd`
    (`qd_kernels.hpp`) take a `std::log` seed and one Newton step.
  - **Rounding.** `wide_accumulator::round_to` reads a word at a time, where it was bit-serial.
  - **The test oracle.** The `erf` and `erfc` oracle saturates past 26, where ereal's
    `exp(-x^2)` underflowed double.
- **bposit pow range screen (#2312).**
  - **The bug.** `pow_exact` screened the result's range with `y * log2(double(x))`. Rounding
    x - 1 to double's grid is an absolute error in log2(x), and |y| multiplies it: x = 1 + 9 2^-56
    with y = 6.5e17 saw 2^208 for a true 2^117 and returned maxpos.
  - **The fix.** Types not exact in double screen with the quad-double product y log x, which the
    evaluation then reuses. When that product overflows, the sign of y log x is known exactly.
    Types exact in double keep the double screen.
- **lns pow in the log domain (#2313).**
  - **The exponent.** For a layout that fits a double, log2|x| = k 2^-rbits is exact from the
    encoding, so the result's exponent field is z = y k rounded to the nearest integer.
  - **The fast path.** `lns_math::powLogDomain` computes y k in double. When the product is exact
    (an `fma` residual of 0), a tie rounds to even. Otherwise z is taken when the nearest integer is
    clear of a tie by |z| 2^-46, and efloat decides the rest through `evaluate`'s Ziv loop.
  - **Out of double's range.** A log2 of 1024 or more gives maxpos or maxneg, and a log2 of -1075
    or less gives zero, as libm's inf and 0 converted. The test is decided on the exact z.
  - **A negative x.** It needs an integer y, decided exactly from y's exponent: only a power of 2
    that is at least 1 is an integer.

## Measurements (width-class benchmark)

| type | function | before | after |
|---|---|---|---|
| `bposit<64,6,5>` | sqrt, evaluations/s | 6.46e5 | 3.19e6 |
| `bposit<64,6,5>` | exp, evaluations/s | 1.97e5 | 7.20e5 |
| `bposit<64,6,5>` | log, evaluations/s | 7.35e4 | 7.67e5 |
| `bposit<64,6,5>` | pow, worst ULPs / correctly rounded | 9.0e15 / 99.7% | 0.50 / 100% |
| `lns<32,24>` | pow, worst ULPs / correctly rounded | 1.14 / 99.7% | 0.50 / 100% |
| `lns<40,30>` | pow, worst ULPs / correctly rounded | 914 / 95.3% | 0.50 / 100% |

- **bposit accuracy.** The dd stage decided all 52522 probe arguments, and its results match qd
  alone. bposit's 64-bit results are unchanged.
- **lns speed.** `lns` `pow` is 5 to 24 times faster up to 40 bits: a product of two doubles
  replaces libm's `pow`.
- **The baseline.** It was not retaken. The write-up's history records each change.

## Tests

- **#2311.**
  - New dd-then-qd runs in `correct_rounding.cpp`: `bposit<16,4,2>` sampled at level 1 and
    exhaustive at level 2, and `bposit<32,6,5>` sampled at level 3. `bposit<64,6,5>` is sampled at
    levels 2 and 3, through the default engine, which now runs the dd stage.
  - **Mutation check.** `log_dd` without its Newton step fails 347 cases.
- **#2312.** New `VerifyPowNearOne` (level 1) on `bposit<64,6,5>` and `bposit<32,6,5>`. It fails 8
  of 96 cases on the old screen.
- **#2313.**
  - **`VerifyPow` and `VerifyPowWrapping`** (`lns/math/correctly_rounded.cpp`) test against an
    exponent-domain reference. They fail 106 cases on the old pow.
  - **A new exhaustive `lns<9,1>` run** in `pow.cpp`, where |y| reaches 2^64.
  - **The exhaustive check's reference.** `std::pow` on doubles misjudged exact ties and a
    negative base with y past 2^53. It now decides both from y's exponent.

## CodeRabbit findings (all valid, all fixed)

- **#2313, local reviews:**
  - the verifier's reference for a negative base with a huge y;
  - the cutoff at log2 1100, where Wrapping layouts wrapped results that libm made inf;
  - 2^-1075, the tie that libm rounds to 0.
- **#2313, GitHub:**
  - **The cutoffs.** They tested the rounded product, so a product that rounds onto a cutoff
    mis-wrapped. They are now decided on the exact z.
  - **efloat precision.** The exact cutoff product was untagged efloat and rounded at the
    thread's default precision. It now carries 128 bits, with a regression test at
    `set_default_precision(32)`.
- **#2311 and #2312:** no findings.

## Open

- The dd stage for the other `bposit<64,6,5>` functions: trigonometric, hyperbolic, error
  functions and `pow`.
- `areal` and `dbns` math libraries, so that the width classes include them.
