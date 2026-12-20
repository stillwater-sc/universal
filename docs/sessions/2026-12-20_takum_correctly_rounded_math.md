# Development Session: takum exp, log and pow Correctly Rounded (issue #2280)

**Date:** 2026-12-20
**Status:** Complete (PR #2287 merged as c7dd4ec0; #2280 closed; takum_log moved to #2286)
**Focus:** takum evaluated its exp, log and pow families in double and converted the result.
`takum<64,3>` carries 60 bits near 1, 7 more than a double, and the width-class benchmark
(#2277) measured its `exp` at 64 ULPs and its `log` at 1.5e60 ULPs.
**PRs merged:** #2287 (c7dd4ec0); docs #2285 (d5518496), the width-class write-up's digits prose

## Decisions (user)

- **The engine:** double first, then efloat: the efloat engine of the posit math library
  (#1855), with Ziv's test on the takum side, for the takums whose precision exceeds a double's.
- **The narrow widths:** a Ziv test on the double result as well. The first plan kept the plain
  double path through `takum<48,3>`, on the strength of the benchmark, which tests only sqrt, exp
  and log. A correct-rounding check over all nine functions found `takum<48,3>` `log2` off in 2
  of 400 samples and `takum<49,3>` `pow` in 1, so the double result is now accepted only when an
  interval of 2 x 4 + 1 double ulps around it rounds to one takum.
- **takum_log** is a separate issue (#2286): its values e^(l/2) are not dyadic, and it rounds in
  the log domain, so it needs a log-domain engine.

## What was built

- `include/sw/universal/number/takum/math/efloat_engine.hpp`:
  - the exact takum to efloat conversion;
  - the efloat to takum rounding, through the wide encoder the arithmetic uses (`assign_wide`);
  - the efloat Ziv loop (W from p + 30 bits, doubling);
  - the checked libm fast path, wherever a double holds the argument (`takum<57,3>` and
    narrower).
- **The takum overloads** of exp, exp2, exp10, expm1, log, log2, log10, log1p and pow go through
  it. The wide-range paths (#1626) still go first.
- `static/tapered/takum/math/correctly_rounded.cpp` checks that no neighbour of each result is
  closer to a 600-bit efloat reference. It covers `takum<16,3>` to `takum<64,3>`, the arguments
  next to 1 and 0, and the saturation, zeros and poles at every width.

## Checks

- **Mutations:**
  - the old double path fails 527 cases;
  - accepting libm's result unchecked fails 11 (`takum<48,3>` and `takum<56,3>`).
- **Platforms:** gcc and clang pass all 29 takum and takum_log tests, and CI's 11 platforms
  passed.
- **The width-class benchmark, retaken on main:**
  - only `takum<64>` `exp` and `log` changed in accuracy: now 0.50 ULP, 100% correctly rounded,
    17.8 digits against the posit's 17.5;
  - `takum<64>` runs at about half the posit's rate;
  - the narrow takums pay 1.2 to 2x for the checking conversion.
- **Reviews:**
  - local CodeRabbit: clean;
  - GitHub CodeRabbit: two nitpicks, both fixed, namely the saturation checks now run at the
    fast-path widths too, and the efloat limb comment was corrected (its parameter counts 32-bit
    words).

## Issues filed

- **#2286:** takum_log exp, log and pow through double. It needs a log-domain engine and an exact
  log-domain reference.

## Still open

#2281 (bposit<64> slowdown), #2282 (width classes phase 2) and #2286 (takum_log), all in Backlog.
