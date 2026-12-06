# Development Session: Native Math for dfloat, hfloat and the Multi-Doubles

**Date:** 2026-12-05 to 2026-12-06
**Status:** Complete -- 3 PRs merged, #2166, #2167 and #2168 closed, 4 follow-ups filed
**Focus:** Fix the three defects the math library benchmark (#2164) found: dfloat's and hfloat's
math went through double, and dd, qd and the cascades lost digits in `log` near 1.
**Issues closed:** #2166, #2167, #2168
**Issues filed:** #2172, #2173 (dfloat follow-ups), #2175, #2176 (hfloat follow-ups)
**PRs merged:** #2171, #2174, #2177

## Session Overview

| work | issue | PR | merge |
|---|---|---|---|
| dfloat: decimal-native, correctly rounded exp and log | #2166 | #2171 | af224507 |
| hfloat: hex-native, truncated sqrt, exp and log | #2167 | #2174 | ffc3cad0 |
| dd, qd, cascades: log near 1 and exp's ln 2 reduction | #2168 | #2177 | db3d4d3c |

The three issues ran in order, each one resolved and taken through CI and the CodeRabbit review
loop before the next began. The user admin-merged each PR, as branch protection requires.

## Key Decisions

- **Decimal and hex math are native (user, carried from #2164).** dfloat computes with decimal
  integers on its significand, hfloat with binary integers on its hex significand. `efloat` stays
  the benchmark's reference and is not an engine for either.
- **hfloat truncates.** Every System/360 result is truncated toward zero, so the math library
  truncates once after a Ziv test instead of rounding to nearest.
- **hfloat keeps the conventions the double shim gave.** HFP has no NaN or infinity: `log(0)` is
  maxneg with ERANGE, a negative argument is 0 with EDOM, overflow saturates to maxpos and
  underflow is 0, with ERANGE.
- **Follow-ups are filed, not folded in (user).** pow, hypot, fmod, the hyperbolic and
  trigonometric functions, erf and gamma still go through double in dfloat (#2172, #2173) and
  hfloat (#2175, #2176). Each header says so and cites its issue; the follow-up PRs re-point or
  remove those notes.

## Implementation Details

### #2166: dfloat (`math/decimal_kernel.hpp`)

A working value is an integer V read as V 10^-P, and every step is integer arithmetic with a
counted error bound. The reductions work on the decimal exponent:
log(c 10^k) = log(c) + k ln(10), exp(x) = 10^k exp(x - k ln(10)), which covers the whole range.
Arguments near 1 for `log`, and tiny ones for `expm1`/`log1p`, use a factor form x F(x) with x
exact. A Ziv test (P = ndigits + 16, then 2 ndigits + 40) rounds once to nearest, ties to even.
Exact results (exp(0), log10(10^k), exp2(k)) are produced exactly. The truncations, min/max,
nextafter and fpclassify moved onto the significand as well.

### #2167: hfloat (`math/hex_kernel.hpp`)

An hfloat 0.f 16^e enters exactly as f 2^(4e - fbits). The working value is V 2^-P on a
`blockbinary`, and the reductions work on the binary exponent. The constants ln 2, ln 10 and
ln(1 + i/16) are summed by atanh series at the precision needed and cached, so every width is
covered. The Ziv test truncates: it accepts when chop(V - err) == chop(V + err). `sqrt` takes the
exact integer root of the hex significand (`limb_kernels::sqrtrem`), with the radicand scaled so
the root has at least fbits + 4 bits, so its floor truncates like the exact root.

### #2168: the multi-doubles

- **`log` near 1.** The Newton step x + a exp(-x) - 1 cancels near 1, and its error stays near
  the precision of 1. For |a - 1| < 1/4, `log` now calls the existing atanh series
  `multidouble::log1p_small` on a - 1, which is exact there.
- **`exp`.** The issue suspected the reduction, and it was: x - m ln 2 used a multi-double ln 2
  whose rounding error, times m, became a relative error of the result (2^-102 at m = 60 for
  dd). `multidouble::reduce_ln2` forms the reduction exactly in an `exact_sum`, with a
  five-double ln 2 and a `two_prod` per limb.

## Technical Insights

- **A non-canonical zero hung hfloat's `sqrt` and `log`** (CodeRabbit on #2174). `iszero()`
  compared the whole encoding, so a zero fraction with a nonzero exponent (0x41000000) was not
  zero. Normalization then looped. `iszero()` now masks the fraction bits.
- **Hard-coded `MANUAL_TESTING 1` hides tests.** Four multi-double `exponent.cpp` files (dd,
  dd_cascade, td_cascade, qd_cascade) ran only their print-only manual block in CI. They now run
  the regression branch, which holds #2168's exp check.
- **A multi-double cannot hold its precision near the bottom of double's range.** At exp(-699)
  qd's low limbs fall below 2^-1074, and only about 65 of its 212 bits exist. The exp check caps
  its requirement at the bits above 2^-1074.
- **The benchmark harness flushed small wide hfloat values** on their way to the reference.
  `peel_to_oracle` now lifts them by a power of 16 first, when the range has room.

## Testing & Validation

- dfloat: `static/float/dfloat/math/exp_log.cpp` (mpmath tables) and `integral.cpp`.
- hfloat: `static/float/hfloat/math/exp_log.cpp` (mpmath tables for hfp32/64/128, exact cases,
  wide formats, the edges CodeRabbit found) and `integral.cpp`. About 20,800 random mpmath cases,
  0 failures; ASan and UBSan clean.
- multi-doubles: `VerifyLogNearOne` and `VerifyExpRange` against `ereal<8>`, in all five types;
  every one fails on the old headers (11 to 1108 cases per test). All 88
  `static/highprecision/*/math` tests pass.
- Every new test was checked to fail before its fix, under gcc and clang.

## Performance Characteristics

| row (mathlib benchmark, worst digits) | before | after |
|---|---|---|
| decimal128 exp / log correctly rounded | 0.09 / 0.11 of inputs | all inputs |
| hfp128 exp, log, sqrt | about 16 | 32.5 (truncation floor), median 33.6 |
| dd log | 16.72 | 32.05 |
| dd exp | 29.81 | 31.93 |
| qd, td_cascade, qd_cascade log and exp | below cap | at cap |

The native kernels are slower than the double shims they replace: decimal exp/log run at 2e5
(decimal32) to 5e4 (decimal128) evaluations per second, hfloat at 4.8e5 (hfp32) to 1.6e5
(hfp128). hfp32 lost about 80x against a shim that happened to be accurate for its 24 bits; a
fast path is an item in #2175.

## Next Steps

- #2172, #2173: dfloat pow, hypot, fmod, hyperbolic, trigonometric, erf and gamma.
- #2175, #2176: the same for hfloat, plus an hfp32 fast path.
- The multi-double `exp2(x)` is exp(x ln 2) with a rounded product, the same shape as #2168's
  reduction for large x. It is outside the benchmark and not filed.
- #2161 stays open until Ubuntu's QEMU carries the `xststdcsp` fix; the user files the QEMU report.

## References

- Write-up: `docs/experiments/mathlib-benchmark.md`
- Baseline: `benchmark/accuracy/mathlib/baseline.txt`, `baseline.csv`
- Kernels: `include/sw/universal/number/dfloat/math/decimal_kernel.hpp`,
  `include/sw/universal/number/hfloat/math/hex_kernel.hpp`,
  `include/sw/universal/number/shared/multidouble_exact.hpp`
