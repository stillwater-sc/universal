# Development Session: QA Sweep #2368 (fixpnt, dfixpnt) and Its Follow-ups

**Date:** 2027-01-01
**Status:** sweep #2368 closed -- #2369, #2370 and #2371 resolved
**Focus:** the three tracking issues of the 2026-12-31 fixed-point QA sweep.
**PRs merged:** #2372 (9a53465a0), #2373 (b395859b2), #2374 (39007baa1)

## Background

The QA sweep of 2026-12-31 (#2368) covered fixpnt and dfixpnt. Its findings were triaged into
three tracking issues: #2369 fixpnt, #2370 dfixpnt, and #2371 for the smaller findings in
microfloat, bposit printing and parsing, and the quire, takum_log and zfpblock tests.

## The decisions

The user made these at triage, before the work started:

| question | decision |
|---|---|
| fixpnt Saturate `<<` | saturates like `* 2^n`; Modulo keeps the raw shift |
| dfixpnt Saturate `floor`/`ceil` out of range | return maxneg or maxpos |
| Modulo dfixpnt from a double past its range | wraps, as the integer path does |
| microfloat ties when there are no fraction bits | to even, as the reference does |

## #2372: fixpnt

- Arithmetic and comparisons with native operands are computed from the operand's value, not from
  the operand converted to the fixpnt first.
- Saturate `<<` saturates. `pow(x, n)` with an integer exponent is exact, and `rsqrt` is correctly
  rounded. The math functions work past double's range.
- The mathlib verifier's reference is qd: only glibc's long double libm was usable, since IBM
  double-double, MinGW and Apple x87 each got some results wrong.

## #2373: dfixpnt

- Native operands through an exact decimal work type (`decimal_work.hpp`). A Modulo value from a
  double wraps, computed by doubling modulo 10^W, which is exact.
- long double conversion is correctly rounded. Saturate `floor`/`ceil` return maxneg or maxpos
  when out of range.

## #2374: the follow-ups

- **microfloat mixed operands are exact** (`exact_mixed.hpp`). The exact value is rounded to odd
  into a double, then once into the format. long double takes a 128-bit path with a tail, and IBM
  double-double goes through its (hi, lo) pair. Integers up to 64 bits, bool and unscoped enums are
  operands. `__int128` is not: it kept only its low 64 bits.
- **fbits == 0 ties to even.**
- **bposit printing past long double** follows `%g`: trailing zeros are stripped, `showpoint`
  keeps the point, a negative precision is 6, and width, fill and `internal` padding apply.
- **efloat `parse()` raises Inexact** only for an inexact literal. A literal with more digits than
  parse keeps at first (2^-60 in 43 digits) is decided with more digits. The bposit reader stops as
  soon as a parse is exact: an exact midpoint read went from 8.5 to 2.3 us.
- **Tests:** quire self-subtraction of infinities and overflow, takum_log's integral shortcuts at
  the characteristic boundary, zfparray 2D/3D copy and move, a partial cache block, and the
  reversible path of each block.

Verified on x86 (gcc, clang), riscv64 (binary128 long double), ppc64le (IBM double-double) and with
`LONG_DOUBLE_SUPPORT=0` (as on MSVC).

## What was found along the way

- RISC-V canonicalizes a NaN in the float-to-double conversion, so a NaN's sign is not known there;
  the microfloat reference no longer compares it in that case.
- The Clang-Tidy job failed once on apt timeouts, a runner problem; a rerun passed.

## Still open

Nothing from this sweep.
