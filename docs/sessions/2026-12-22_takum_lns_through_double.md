# Development Session: takum, takum_log and lns Functions Through double (issue #2294)

**Date:** 2026-12-22
**Status:** #2294 closed: three PRs merged, with the width-class baseline retaken on the last
**Focus:** the trigonometric, hyperbolic and error functions of `takum`, `takum_log` and `lns`
went through `double` without a check, so wide types lost precision and narrow ones rounded to
the wrong neighbour where libm's result lay near a rounding boundary.
**PRs merged:** #2301 (346147c2, takum), #2303 (052f96cf, takum_log), #2302 (2fee48ec, lns,
baseline retake and write-up)
**Issues filed:** #2304 (takum_log conversion level 4), #2305 (lns log_add_algorithms levels 2-4)

## Decisions (user, 2026-12-22)

- **Three PRs**, one per type: takum, then takum_log, then lns with the baseline retake and the
  write-up done once at the end. Only the last carries "Resolves #2294".
- **The lns check applies to every unary function**, not only the periodic ones and erf. Each
  libm result costs about one more libm call, and every lns function that fits a double is
  correctly rounded.

## What was built

- **takum (#2301).** The 14 functions go through `takum_math::evaluate`
  (`include/sw/universal/number/takum/math/efloat_engine.hpp`): a libm fast path checked by a
  margin of (2 libmUlps + 1) ULPs, with efloat at the takum's width behind it. libmUlps is now per
  function (erfc 10). `cot` is `1/tan`, so `cot(0)` is NaR, and `sin` of a wide-range takum past
  2^1024 is a value instead of NaR.
- **takum_log (#2303).** A new engine entry, `evaluate_real`, for functions of the real line.
  It rounds L = 2 ln|f(v)|, with the condition number |v f'(v)/f(v)| in the margin.
  - **The fast-path margin** is 3 eps + 2^-50 max(1, |L|). A margin of 2^-44 sent every
    `takum_log<48>` result to efloat.
  - **A periodic argument** is reduced in efloat at W + log2|v| bits, and is NaR past 2048 bits.
  - **An exact zero result** (L = -inf) returns 0, not minpos.
  - **atan2 on the axes** goes through efloat; only a zero result returns early.
- **lns (#2302).** `lns_math::unary` brackets every libm result. The spread
  |f(d (1 + 2^-50)) - y| + 2 libmUlps ulp(y) must round to a single lns. Otherwise the function
  falls to `unaryWide`, in efloat. erf and erfc go through `unary` (erfc at 10 ULPs).
  `lns<48,36>` does not fit a double (its max_exponent is 1023), so its erf and erfc are in
  efloat. The new test `static/logarithmic/lns/math/correctly_rounded.cpp` checks this.

## CodeRabbit findings (all valid, all fixed)

- **#2303, local review:** `acos(1)` and `acosh(1)` returned minpos. An L of -inf now returns 0,
  and tests cover both (4843c574).
- **#2303, GitHub:** atan2 on the axes went through double. Fixed in 081be690. Four axis tests
  fail on the old code and pass on the new, with gcc and with clang.
- **#2302:** no findings, local or on GitHub.

## Baseline retake

- The width benchmark was rerun on the merged tree, gcc, full run. Only the #2294 rows changed,
  and all of them to 0.50 ULP or less and 100% correctly rounded. The rows that are still not
  correctly rounded are the known ones: float libm, the cfloat log midpoints, fixpnt, the double
  and cfloat64 tanh, exp2 and tan, bposit64 pow (#2299), and lns pow.
- **The write-up** (`docs/experiments/mathlib-width-classes.md`) refreshes the phase 1 cost
  table. In phase 2 the 64-bit row reads takum 17.8 and lns 15.1 digits; on trig, 48-bit
  takum_log reads 13.5 digits and the 64-bit takum and takum_log 18.4. The exception rows for
  takum<64>, takum_log<64> and lns<64,48> are gone.
- **The cost of the checks:**
  - lns trig is 11 to 40 times slower;
  - takum_log is 54 to 105 times slower from 20 to 40 bits, 13 and 26 times at 48 and 64 bits,
    and 3 times to 16 bits;
  - takum is 1.5 times slower to 28 bits; takum<64> is 2.4 times slower.

## Pre-existing failures, filed

- **#2304:** `takum_log` conversion, level 4. The test passes `double(e)` and expects l == 2
  exactly. At 58 fraction bits, `double(e)` is not e.
- **#2305:** `lns` log_add_algorithms, levels 2 to 4.
  - Lookup misrounds by 1 ULP, and the tolerance of 0.05 relative error is below 1 ULP at
    rbits 3.
  - The `lns<16,8>` corner case expects -3 + 5 == 2. The rounded inputs correctly give 1.99459.

## Open

- #2305 needs a decision: should Lookup be correctly rounded, or should the tolerance be in ULPs?
- #2304: the takum_log level-4 conversion test.
- #2299: the bposit<64,6,5> pow range screen.
- #2281: bposit<64,6,5> past 53 bits of significand.
- `lns` `pow` from 32 bits goes through `double`.
