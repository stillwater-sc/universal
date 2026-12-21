# Development Session: Mathlib Width Classes, Phase 2 Part 1 (issue #2282)

**Date:** 2026-12-21
**Status:** Part 1 of 3 complete (PR #2293 merged as ee9197b5); #2282 stays open for parts 2 and 3
**Focus:** the width-class benchmark (#2277) measured `sqrt`, `exp` and `log`. Phase 2 adds
`exp2`, `log2`, `pow`, the trig functions, `atan`, `tanh` and `erf`, and an exact reference that
lets `lns` and `takum_log` into the classes past 32 bits.
**PRs merged:** #2293 (ee9197b5); docs #2291 (f704b7af), the #2286 wrap-up
**Issues filed:** #2294

## Decisions (user)

- **Three PRs:**
  - this one: `exp2`, `log2`, `atan`, `tanh`, `erf` and the exact log-domain reference;
  - then `sin`, `cos` and `tan`;
  - then `pow`.
- **Trig domain:** the full class domain, with inputs next to the multiples of pi/2, so that a
  type whose argument reduction is wrong shows it.
- **pow:** x next to 1 with |y| large, |y log x| bounded by the class range, and uniform x with a
  fixed set of y.
- **Readers' questions before the merge:** both fixed in this PR (see below).

## What was built

- **Domain shapes** (`benchmark/accuracy/mathlib/mathlib_benchmark.hpp`): exponential (`exp`,
  `exp2`), logarithmic (`log`, `log2`) and saturating (`atan`, `tanh`, `erf`).
  - A saturating function's inputs stop one binade past the magnitude where its result is its
    limit at the class width's precision (`saturation_log2`).
  - An input whose result underflows is not scored. That is decided against T's min() at the
    reference precision, as CodeRabbit pointed out: a log2 rounded through double admitted
    `fixpnt<64,32>` atan(2^-32).
- **The exact reference:** `lns` (2^l) and `takum_log` (sqrt(e)^l) have l read exactly from the
  encoding, and efloat computes the value. Both now join the classes to 64 bits. lns stops there
  because it needs rbits < 64.
- **The driver and plot:**
  - `--fn` takes all eight functions;
  - `--linear` adds draws uniform in x for exp and exp2;
  - plot.py draws a panel per function.
- **Readers' questions:**
  - *Where is cfloat?* `cfloat<64,11>` has the same results as `double`, and the native line,
    drawn after it, covered it. The natives and bfloat16 are now drawn first, as wide pale bands,
    and the legend names the cfloat that shares their curves.
  - *Why do the logarithmic types peak at x = -38 on exp?* That bin held one sample. The draws
    uniform in exponent crowd near 0, while the curve bins on x. exp and exp2 now draw 256 more
    inputs uniform in x, and bins of fewer than 5 samples are drawn faint.
  - Those inputs are scored too, which moved the exp and exp2 summaries: the tapered types lose
    up to 0.9 digits to 64 bits.

## Findings

- `takum<64>` and `takum_log<64>` `atan`, `tanh` and `erf` (63 to 119 ULPs), and `lns<64,48>`
  `erf` (4.3 ULPs), go through `double`. Filed as #2294, which covers all 14 trig, hyperbolic and
  error functions of takum and takum_log, and lns `erf` and `erfc`.
- glibc: `float` `log2` (97.2% correctly rounded), and `double` `tanh` (91.3%) and `exp2` (one
  result of 576).
- The wide `fixpnt` types are far off on every function. That is the #2015 decision.

## Verification

- gcc 15.2 and clang build `accuracy_mathlib_width` and the #2164 `accuracy_mathlib` clean.
- Both compilers agree on all 752 rows of the baseline.

## Open

- #2282 part 2: `sin`, `cos` and `tan`.
- #2282 part 3: `pow`.
- #2294.
