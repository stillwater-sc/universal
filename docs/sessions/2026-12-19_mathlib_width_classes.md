# Development Session: Mathlib Benchmark by Width Class (issue #2277)

**Date:** 2026-12-19
**Status:** Complete (PR #2283 merged as 55dd730b; #2277 closed)
**Focus:** Compare number systems at equal width. The #2164 mathlib benchmark puts every type on
one chart; this measures the width/precision/accuracy triad, and the cost of an evaluation, for
`sqrt`, `exp` and `log` in 15 width classes: 4, 8, 16, 32, 64, 128 and 256 bits, and the
embedded widths 10, 12, 14, 20, 24, 28, 40 and 48.
**PRs merged:** #2283 (55dd730b)

## Decisions (user)

- **cfloat at the embedded widths:** the es of the nearest IEEE width at or above: 10, 12, 14 -> 5;
  20, 24, 28 -> 8; 40, 48 -> 11. The type keeps that format's range and gives up precision. The
  option was first worded "at or below", which did not match the mapping; CodeRabbit caught the
  wording, and the mapping was kept.
- **fixpnt:** n/2 fraction bits, Saturate.
- **The class domain:** the intersection of the floating-point types' ranges. `lns` and `fixpnt`
  hold a fixed band and are sampled on the part of the domain they hold. This replaced a strict
  intersection over every type, which shrank the 8-bit domain to [0.5, 2].
- **Scope:** phase 1 only (sqrt, exp, log), `bposit<n,6,5>` for n <= 64, and the 4-bit class as an
  exhaustive table. Phase 2 is #2282.

## What was built

- **The harness** (`benchmark/accuracy/mathlib/mathlib_benchmark.hpp`):
  - an optional class domain;
  - the error in ULPs of the type itself, i.e. accuracy relative to precision;
  - a precision curve at the powers of 2;
  - per-sample points for the binned curves;
  - an exhaustive table for types of at most 8 bits.
- **The classes and their rules:** `width_classes.hpp`.
- **`width/`:** the driver `accuracy_mathlib_width`, `plot.py` (a five-panel figure per class), the
  baseline (txt, csv, curves, precision, 4-bit tables).
- **The write-up:** `docs/experiments/mathlib-width-classes.md`, with 14 figures; published on the
  docs site under Experiments.

## Results

- From 20 to 48 bits, posit and takum deliver 0.8 to 1.7 digits more than the cfloat of their
  width; the posit pays for it with its efloat engine, 7 to 16 times the cost of cfloat.
- At 256 bits cfloat is slightly ahead of the posit; dd and qd deliver 2.1 and 7.5 digits fewer
  than the cfloat of their width.
- Every result of the four 4-bit types is correctly rounded.

## Problems found and fixed

- **The seeded inputs depended on the compiler.** The exponent and the significand were drawn
  inside one call's arguments, and gcc and clang evaluate arguments in different orders. The draws
  are now sequenced in gcc's order, so the #2164 baseline is unchanged (168 rows identical) and
  clang matches it (264 width rows identical).
- **The through-double reference fails near 1 past 32 bits** for the logarithmic types:
  `takum_log<48>` showed 130 ULPs in `log`, `lns<40,30>` 261. Both are reference artifacts, so
  `takum_log` and `lns` stop at 32 bits. An exact reference is in #2282.
- **Families with no sqrt, exp or log** (areal, dbns, the microfloats) are listed as skipped with
  the reason; `fp4` stands in at 4 bits.

## Review

- **Local CodeRabbit:** `--fn` ignored by the 4-bit table, the README plot path, the cfloat rule
  wording (fixed); "missing PNGs" rejected, since the review skips binary files.
- **GitHub CodeRabbit:** a zero reference (`sqrt(0)`, `log(1)`) accepted minpos or any finite
  result; the 4-bit domain included lns and fixpnt; the fp4 description (all fixed, the tables
  unchanged).
- **Merge:** CodeRabbit's clean review posted no review object, so `main`'s required review
  blocked the merge; the user merged.

## Issues filed

- **#2280:** takum evaluates `exp` and `log` through double; `takum<64>` loses 7 bits.
- **#2281:** `bposit<64,6,5>` is 16 to 150 times slower than `bposit<48,6,5>`: with 56 fraction
  bits it has no libm fast path, and every call is evaluated in quad-double.
- **#2282:** phase 2: exp2, log2, pow, sin, cos, tan, atan, tanh, erf, and an exact reference for
  the logarithmic types past 32 bits.

## Still open

#2280, #2281 and #2282, all in Backlog.
