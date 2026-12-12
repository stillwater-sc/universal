# Development Session: Multi-Double Tests Off the Manual Branch (tracking issue #2205)

**Date:** 2026-12-12
**Status:** Complete -- PR #2228 merged (61845811); #2205 left open for the user to close
**Focus:** Run the 24 dd, qd, cascade and floatcascade regression tests that hard-coded
`MANUAL_TESTING 1` at their CMake regression level, and fix what the re-enabled checks exposed.
**PRs merged:** #2228

## Background

#2205 came out of the triage of QA sweep #2201. A hard-coded `#define MANUAL_TESTING 1` overrides
the CMake regression level: CI ran only the manual branch, which returns success whatever it
prints. 24 tests in `static/highprecision/` and `internal/floatcascade/` did this. 11 of them had
an empty regression branch, and `dd/conversion/to_string.cpp` had a stray `return 0;` that skipped
its checks.

## What the re-enabled checks exposed

| defect | before | after |
|---|---|---|
| qd `nextafter` / `nexttoward` | returned `x` unchanged | steps one ulp of the last limb |
| dd, dd_cascade `nextafter(x, x)`, NaN target | stepped down | `x`; NaN |
| dd, dd_cascade, qd `nextafter(max(), +inf)` | dd: `(inf, -inf)`, which reads as NaN | `+inf` |
| dd, dd_cascade `nextafter` after a carry into the high limb | skipped the closer value (10000 of 40000 step-backs failed) | finds it |
| 64-bit integer constructors, all five multi-double types | `dd(2^53 + 1)` = 2^53; qd's remainder overflowed near 2^63 | exact |
| `floatcascade::to_double()` | rounded the tail first; `{1, 2^-53, 2^-200}` gave 1 | one correctly rounded sum of the components |

The constants table in `dd/api/constants.cpp` paired `dd_log2` (ln 2) with log10(2)'s digits.

## What changed

- **`numerics/integer_split.hpp`** (new): an exact two-limb split of a 64-bit integer
  (hi32 * 2^32 + lo32, then a fast two-sum). dd, qd and the three cascades convert integers
  through it.
- **`verification/multidouble_api_checks.hpp`** (new): scientific-notation parsing, digit-table and
  construction checks, shared by the five constants and identities tests.
- **`next.hpp`** for dd, dd_cascade and qd: special cases first (NaN, `x == target`, zero, inf),
  then a step of the last limb and a renormalization. A carry into the high limb can leave the new
  low limb in a finer binade, so dd and dd_cascade try one step back of it.
- **`floatcascade::to_double()`**: the components are summed exactly into nonoverlapping partials
  (Shewchuk), then rounded top-down with Python `math.fsum`'s half-way correction. It is constexpr.
- **Tests**: the 24 files take the regression level; new checks in the three next tests, qd pow,
  the integer round trip, the constants and identities tests, and floatcascade constexpr,
  conversion and rounding (with a permutation-invariance test of 5000 random and 3000
  near-overflow cases).

## Review: five rounds on `to_double`

The first version summed the tail with round-to-odd. That assumed ordered, nonoverlapping limbs,
and CodeRabbit found inputs that break it. Each finding came with a test that failed on the
previous head:

1. Overlapping limbs gave the wrong rounding: replaced by the exact-partials sum.
2. `{a, a, -inf}` gave NaN; `{a, a, -a}` near the top of the range gave inf, because a partial sum
   overflowed before the cancellation.
3. The overflow retry (sum scaled down by 16) rounded a tie with the wrong sticky sign:
   `{max, 2^970, -16 dmin, dmin}` gave inf. The scaled path now decides the tie by the exact
   distance to each adjacent midpoint, adding back the low bits of subnormals that the scaling
   split off.
4. `quick_two_sum` overflowed in a constant expression. Overflow is now detected before the add,
   which a constant expression permits.
5. Past 16 components the retry could overflow again. The scale factor is 2^s with 2^s >= 2N.

Zero partials are dropped: a zero top partial was read as total cancellation, which the
permutation test exposed.

## Gotchas

- `0x1p1074` is out of range as a literal; the scaled path multiplies by 2^537 twice.
- `2^-1074 * 2^-4` underflows to zero; the split of subnormals uses integer division.
- dd_cascade's `sign()` returns an int, so the tests compare against zero instead.

## Filed

- #2226: dd print and parse do not round-trip past 30 significant digits. `to_string.cpp` checks up
  to 30 digits and cites it.
- #2227: mixed operations with a 64-bit integer round the integer to double first
  (`dd(v) == v` is false for v = 2^53 + 1).

## Still open

- td_cascade and qd_cascade have no `nextafter` of their own: a call resolves to `std::nextafter`
  and does not compile. Not filed yet.
- #2206 and #2207, the other two MANUAL_TESTING tracking issues from #2201.
