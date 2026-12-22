# Development Session: Mathlib Width Classes, Phase 2 Part 3 (issue #2282)

**Date:** 2026-12-21
**Status:** #2282 complete: part 3 merged (PR #2298, 8f56e6b8), and the issue closed
**Focus:** `pow`, the benchmark's first function of two arguments, with x next to 1 and |y| large,
where the error of log x is multiplied by |y log x|.
**PRs merged:** #2298 (8f56e6b8); docs #2297 (dd73e302), the part 2 wrap-up
**Issues filed:** #2299 (bposit<64,6,5> pow range screen)

## What was built

- **A power domain shape** (`benchmark/accuracy/mathlib/mathlib_benchmark.hpp`). x > 0 and y,
  with x, |y| and the result all inside the class domain.
  - **Uniform:** x is drawn uniform in exponent, with y each of 0.5, 2.5, -1.75 and 1/3 (as the
    type rounds it) in equal shares.
  - **Hard cases:** x = 1 +- d with y the encoding nearest L / log2 x, for a result near 2^L and
    |L| up to the domain's edge. |y log x| reaches 700 at 256 bits.
- **Two arguments through the harness.** `make_inputs` returns the y values alongside x, and
  `apply`, `apply_oracle` and the timing loop take a second argument. A `Point` records y and
  log2 of the result, and the curves bin pow on log2 of the result.
- **`Fn::Pow` comes last** in the enum, so the 1034 rows of parts 1 and 2 keep their inputs and
  accuracy. The baseline now has 1128 rows.
- **The 4-bit tables gain a pow grid** for each type, with x as the row and y as the column. Every
  cell is correctly rounded: fp4 60/60, posit<4,2> 105/105, lns<4,3> 105/105, fixpnt<4,2>
  112/112.
- **The write-up** (`docs/experiments/mathlib-width-classes.md`) gains a "pow" section, with a
  digits table, an exceptions table and costs. The cost tables are refreshed from the new run.

## CodeRabbit findings (all valid, all fixed in b02c1468)

- **The uniform draw missed the edge binades:** the x exponent range was truncated at both ends.
  It now spans floor(a) to floor(b) of the domain intersected with the range y allows.
- **efloat hard cases past 2^1024 were dropped**, because `T(double(v))` overflowed. The new
  `leading_to()` builds the seed from a mantissa and an exponent. efloat<64> had up to 26 hard
  cases past 2^1000, the largest 2^2019.8. This replaces part 2's 2^-900 scaling loop in
  `nearest_to()`.
- **The 4-bit grid printed exact values through double**, so 2^-2048 showed as 0 and 2^2048 as
  inf. The new `show_exact()` writes m*2^e past double's range.

## Findings

- **The posit trails `cfloat` on pow from 28 bits**, by 0.3 digits at 28 bits and 13.1 at 256.
  Its results spread over the whole domain, where its fraction bits thin out. Every result is
  still correctly rounded.
- **b-posit and the takums match or lead `cfloat` from 20 bits**, by up to 1.2 digits. `lns`
  leads to 28 bits.
- **The multi-component types lose the bits of y log x.** `dd` reaches 103 ULPs (30.9 digits);
  `qd` 7.9 ULPs.
- **`bposit<64,6,5>` saturates in-range results** (#2299). It screens the range with
  `y * log2(double(x))`, and x = 1 + 9*2^-56 rounds to 1 + 2^-52. pow(x, 6.5e17) returns maxpos
  6.3e57 where the answer is 1.8e35: 9.0e15 ULPs, 99.7% correctly rounded. The quad-double
  evaluation that follows the screen is correct.
- **`lns<32,24>` and `lns<40,30>`** convert x to `double` before falling back to efloat, so the
  rounding of x is multiplied by |y|: 1.14 and 914 ULPs. This is listed in the write-up's Next
  steps.
- **The #2164 driver** (`--fn pow`) runs on every type. glibc `powl` is 91.9% correctly
  rounded; `ereal<16,double>` has a worst case of 162 digits, against its 256-digit cap.

## Verification

- gcc and clang build `accuracy_mathlib_width` and `accuracy_mathlib` clean, and agree on all
  1128 rows and the 4-bit tables.
- After the CodeRabbit fixes, the full rerun changed none of the non-pow rows.
- The #2299 reproduction was confirmed against main before filing.

## Open

- #2299: bposit<64,6,5> pow range screen.
- #2294: takum/takum_log/lns functions that go through `double`.
- `lns` `pow` from 32 bits through `double`.
- #2281: bposit<64,6,5> past 53 bits of significand.
