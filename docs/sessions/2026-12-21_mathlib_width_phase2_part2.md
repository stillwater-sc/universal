# Development Session: Mathlib Width Classes, Phase 2 Part 2 (issue #2282)

**Date:** 2026-12-21
**Status:** Part 2 of 3 complete (PR #2296 merged as 1fbd54fd); #2282 stays open for part 3
**Focus:** `sin`, `cos` and `tan` on the full width-class domain, with the inputs where argument
reduction is hardest: the encodings nearest the multiples of pi/2.
**PRs merged:** #2296 (1fbd54fd); docs #2295 (d7e9b4e1), the part 1 wrap-up
**Issues updated:** #2294 (comment with the trig findings)

## What was built

- **A periodic domain shape** (`benchmark/accuracy/mathlib/mathlib_benchmark.hpp`): sin, cos and
  tan take inputs of either sign over the whole class domain, to 2^1016 at 256 bits.
  - Half the hard cases are near 0, as for the saturating functions.
  - The other half are the encoding nearest k pi/2, for multiples up to 2^(p - 3) and below 2^1000.
    `nearest_to()` refines `T(double(v))` by its residual in T's own arithmetic, with p / 50 + 3
    steps. It scales a residual below double's range in and out by exact powers of 2.
- **New functions are appended to the `Fn` enum**, which seeds each function's inputs, so the
  existing rows keep their samples. All 752 part 1 rows are unchanged in accuracy; the baseline
  now has 1034.
- **The write-up** (`docs/experiments/mathlib-width-classes.md`) gains a "sin, cos and tan" section,
  with a digits table, an exceptions table and costs.

## CodeRabbit findings (all valid, all fixed)

- **The log-domain reference lost the phase of a large input.** efloat computes an lns or
  takum_log value as exp2 or exp at the reference precision, an error of |x| 2^-bits. For a
  periodic function that error is in the angle. The exponent is now widened by the value's
  magnitude. `lns<48,36>` at 2^900 gave sin 0.783 before and 0.9245 after, as a 2560-bit
  reference does. The width classes stop at 2^183.9 and were not affected; the #2164 driver was.
- **The hard cases of a wide efloat past double's range were dropped**, because `T(double(v))`
  came back infinite: hence the 2^1000 bound.
- **`nearest_to()` reached only about 500 bits**, eight 53-bit steps: hence the step count and the
  residual scaling. efloat<64> now lands 2^-2050.8 from pi/2, within half an ulp.

## Findings

- **takum_log** (from 20 bits), **takum<64>** and **lns** (from 32 bits) convert the argument to
  `double`, and the rounding of x is a phase error:
  - takum_log: 0 digits at worst, 40% to 81% correctly rounded;
  - takum<64>: 0 digits for 1 < |x| < 2^60;
  - lns: up to 3.7e3 ULPs, since its efloat fallback checks only the result.

  These are in a comment on #2294.
- glibc: float sin 98.8% and cos 99.4% correctly rounded; double tan 99.7%.
- posit and takum are 0.5 to 1.4 digits ahead of cfloat at every width.

## Verification

- gcc and clang build `accuracy_mathlib_width` and `accuracy_mathlib` clean, and agree on all
  1034 rows.
- Each fix was rerun against the baseline, with no row changed.

## Open

- #2282 part 3: `pow`.
- #2294, with the trig scope added.
