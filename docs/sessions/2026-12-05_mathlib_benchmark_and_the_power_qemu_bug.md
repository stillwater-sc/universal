# Development Session: The Math Library Benchmark, and the POWER QEMU Bug

**Date:** 2026-12-05
**Status:** Complete -- 2 PRs merged, #2164 closed, #2161 explained and left open, 3 defects filed
**Focus:** Benchmark `sqrt`, `exp` and `log` across every number system on one scale, and find
why the POWER cross-compiled tests fail on Ubuntu 26.04.
**Issues closed:** #2164
**Issues filed:** #2164 (the benchmark's tracking issue), #2166, #2167, #2168
**PRs merged:** #2165, #2169 (and the wrap-up of the previous session, #2163)

## Session Overview

| work | issue | PR | merge |
|---|---|---|---|
| record that the POWER failures on Ubuntu 26.04 are a QEMU bug | #2161 (stays open) | #2165 | 0294f76c |
| mathlib benchmark: sqrt, exp, log in 56 types | #2164 | #2169 | b28e5abe |

#2164 was opened in this session as a tracking issue for a benchmark across number systems. The
user's decisions on its parameters (A1-A5) are recorded in its body. #2169 resolved it in one PR,
with the harness, a committed baseline and a write-up in the docs site's Experiments section. The
benchmark's first run found three library defects, filed as #2166-#2168.

The user admin-merged both PRs, as branch protection requires.

## Key Decisions

- **POWER stays on Ubuntu 24.04 (user, #2161).** The failures are a QEMU emulation bug, not a
  Universal or GCC defect. The CI image records the cause, and #2161 stays open until Ubuntu's
  QEMU carries a fix. The QEMU report was drafted for the user to file.
- **Benchmark parameters (user, #2164):**
  - A1: `positN` follows the 2022 standard, es = 2 at every width;
  - A2: both `takum` and `takum_log`;
  - A3: `lns` carries 3/4 of its bits as fraction bits (`lns8` = `lns<8,6>`, `lns32` = `lns<32,24>`);
  - A4: `fixpnt` saturates;
  - A5: `efloat` and `ereal` at full precision.
- **Decimal and hex math must be native (user).** The first drafts of #2166 and #2167 proposed
  `efloat` as the engine, following the posit library (#1855). The user pointed out that a binary
  engine is the wrong fit for a decimal format. Both issues were rewritten:
  - dfloat: `dfloat` working values and decimal integer arithmetic on the significand, as the
    native `sqrt` (#1725) does;
  - hfloat: `hfloat` working values and integer arithmetic on the hex significand, truncated once.

  `efloat` keeps one role, as the benchmark's reference.

## Implementation Details

### #2161: the QEMU bug

The ten POWER tests that failed with GCC 15 all touched float subnormals. The cause is QEMU's
emulation of `xststdcsp` (VSX Scalar Test Data Class Single-Precision) in
`target/ppc/fpu_helper.c`. It ORs a range test into the match unconditionally, so a float
subnormal matches every data class: NaN, infinity, zero and denormal at once. The bug arrived in
QEMU 7.2 (commit da3c53bac3d8) and is still in 10.2.1 and master.

It only shows on 26.04, for two reasons:
- Ubuntu 26.04's glibc is built for a POWER9 baseline, and its libm uses `xststdcsp` in 134
  places;
- GCC 15 defaults to `-mcpu=power9`.

Ubuntu 24.04 targets POWER8, which has no test-data-class instructions. A `-mcpu=power8` build
does not help on 26.04: the libraries themselves need POWER9. The "0 FAIL" from that first attempt
was really a SIGILL crash. #2165 records the cause in the Dockerfile and the toolchain file, and
keeps the POWER image on 24.04.

### #2164: the benchmark

`benchmark/accuracy/mathlib/`, behind `UNIVERSAL_BUILD_BENCHMARK_MATHLIB`. One translation unit
per family, one `add<T, Kind, Step>()` line per type. No CI tier builds it.

- **Reference:** `efloat` at the type's precision plus at least 128 bits (tiers of 256, 512, 1024
  and 2560 bits). `efloat`'s functions are checked bit for bit against MPFR (#1782).
- **Exact conversion:**
  - binary, hex and multi-component values are peeled into doubles, `h = double(r)`,
    `r -= T(h)`, with exact rescaling of the residual at every step;
  - decimals go through their significand digits;
  - logarithmic values go through double, within 2^-53.
- **Inputs:** 256 uniform in exponent plus 64 near the hard cases, inside each type's own domain.
  A `log` result that would underflow is left out, as is an `exp` result outside the range.
- **Reported:** evaluations per second (the median of 5 repeats); worst, median and mean digits
  against a cap of (precision + 1) * log10 2; the correctly rounded fraction; special values.
- **Output:** a console table, a CSV, `plot.py` charts, and a committed baseline (gcc 15.2 `-O3`,
  i7-12700K). A full run takes under a minute.

## Technical Insights

- **What "correctly rounded" means depends on the format.**
  - Linear formats: nearest in value.
  - Logarithmic formats round the exponent, so nearest in log2, and `sqrt` of an odd exponent
    lands exactly on a tie.
  - Posits and takums round the bit string. Where the encoding has run out of fraction bits, that
    puts the midpoint at the geometric mean of the neighbours. The benchmark accepts nearest in
    value or in log, and compares the log distances at the reference's precision. In double,
    neighbouring wide-posit encodings have equal log distances.
- **Tapered precision shows in the median, not the CR column.** Every posit result is correctly
  rounded, yet posit256's `sqrt` median is 61 of 76 digits. Uniform-in-exponent inputs land where
  the posit has fewer bits.
- **The platform libm is measured too.** glibc 2.43's `logf` is correctly rounded on 99% of the
  inputs; its misses sit a fraction of an ulp past a rounding midpoint (x = 1 - 2^-23).
  `long double` `expl`/`logl`: 89-91%.

## Testing & Validation

- gcc 15 and clang, every translation unit with `-Wall -Wpedantic` and no warnings; CMake
  Release build.
- The `efloat` rows reaching their caps (616 digits at 2048 bits) check the exact conversion end to
  end.
- Baselines were rerun only on an idle machine. Another session's `-j16` build had to finish first.
- Flag escaping was checked with `-DMB_LABEL="a;b" -DMB_Q="x\ y" -Wl,--as-needed -DMB_GT=1>0`.

## Challenges & Solutions

| problem | cause | fix |
|---|---|---|
| `efloat<16>` and wider reported inexact conversions | the residual of a value near 2^-700 fell below double's range after a few peels | rescale before every peel step |
| hfp64 `max()` converted 2^196 too large (CodeRabbit) | `double(max())` rounds up to 2^252, `T(2^252)` saturates back to `max()`, the residual reads 0; a round-trip check through double cannot see it | a value of a type wider than double at or past `double(max())` is scaled by 1/16 first |
| `lns8` had no `exp` inputs | inputs were built by multiplying in T, which underflowed | one rounding from a double when in range |
| `fixpnt<8,4>` got no `exp` hard cases | all hard-case proposals were below its resolution | hard cases stop at the type's smallest exponent; short rows say so |
| posit8/takum8 failed the CR check | bit-string rounding past the fraction bits is geometric | the Tapered rule |
| NaN results did not count against CR (local review) | they left the denominator | they count; decimal128 `log` CR fell from 0.47 to 0.11 |
| a `;` in the flags broke the build (CodeRabbit) | a compile definition is a list item, split again even after `$<SEMICOLON>` | the flags go into a header written by `file(GENERATE)` |
| `ereal<32, double>` would not compile | `max_safe_limbs` = 19 for double limbs | reported as skipped |

## Performance Characteristics

From the baseline (median digits; evaluations per second):
- `cfloat` is correctly rounded from `fp8` to `fp256`; `fp128` runs two to three orders of
  magnitude slower than `fp64`.
- `efloat` reaches its cap at every precision. At 2048 bits it does 1e5 to 1.6e6 evaluations per
  second. `efloat<4>` is more accurate and faster than `dd` on all three functions.
- `ereal` reaches its cap at 2e2 to 9e4 evaluations per second, about three orders of magnitude
  slower than `efloat`.
- The narrow `lns` and `takum_log` `sqrt` run at 3e8 to 5e8 evaluations per second, faster than
  any other non-native type.
- The posit `exp` and `log` run at about 1e6 at every width: they share one `efloat` engine.

## Next Steps

- #2166: dfloat's math library goes through double; decimal-native `exp`/`log` on a wider `dfloat`.
- #2167: hfloat's math library goes through double, `sqrt` included; hex-native, truncated.
- #2168: dd, qd and the cascades lose digits in `log` near 1 (the Newton step cancels).
- #2161: file the QEMU report (drafted), link it from #2161 and the Dockerfile, and move POWER to
  26.04 once Ubuntu's QEMU is fixed.
- The benchmark: more functions (`sin`, `cos`, `atan`, `pow`), a second machine and compiler, and a
  rerun after #2166-#2168.

## References

- `benchmark/accuracy/mathlib/` and `docs/experiments/mathlib-benchmark.md`
- `benchmark/accuracy/adaptive/characterize.cpp` (#1040), the first digits-of-accuracy tool
- `benchmark/accuracy/efloat/mpfr_check.cpp` (#1782)
- QEMU `target/ppc/fpu_helper.c`, `xststdcsp`, commit da3c53bac3d8

## Appendix

```bash
cmake -DUNIVERSAL_BUILD_BENCHMARK_MATHLIB=ON -DCMAKE_BUILD_TYPE=Release ..
cmake --build . --target accuracy_mathlib
./benchmark/accuracy/mathlib/accuracy_mathlib --csv mathlib.csv --specials
python3 ../benchmark/accuracy/mathlib/plot.py mathlib.csv ../docs/img/experiments
```
