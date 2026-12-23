# Development Session: lns LookupAddSub Correctly Rounded, and the takum_log Level-4 Test (issues #2304, #2305)

**Date:** 2026-12-23
**Status:** #2304 and #2305 closed
**Focus:** two pre-existing failures filed during #2294. The `takum_log` level-4 conversion test
built e from a double, and the `lns` `LookupAddSub` policy misrounded by one ULP near rounding
boundaries, which the level 2-4 tests caught with a relative tolerance below one ULP.
**PRs merged:** #2307 (7c263cea, takum_log test), #2308 (d3f1059c, lns Lookup)

## Decision (user, 2026-12-23)

- **LookupAddSub is correctly rounded.** #2305 asked whether to make Lookup correctly rounded or
  to state its tolerance in ULPs. The user chose correct rounding. Lookup now returns the same
  encoding as the default policy for every sum and difference.

## What was built

- **takum_log conversion (#2307).** The level-4 check passed `double(e)` and expected l == 2. At
  58 fraction bits `double(e)` is not e: it rounds to just below l = 2. The test now builds e as
  `exp(TL(1))`, which is l = 2 exactly, and 1/e and sqrt(e) from it (l = -2 and l = 1, both
  exact). It also checks that `exp(1)` is within a tolerance of the double e. With the double
  literal put back, `takum_log<64,3>` fails 3 cases.
- **lns Lookup (#2308).**
  - **A correction hook in the rounder.** `lns_rounding::addsub` (`lns_correct_rounding.hpp`)
    takes an optional Correction policy. The policy gives an estimate of the scaled correction
    term and a bound on its error. The estimate is accepted only when the nearest exponent is
    clear of a tie by that bound. Otherwise the double path and then efloat take over, as before.
  - **Lookup's bounds.** `LookupAddSub::scaled_correction` interpolates its table. The bound is
    per cell and covers three errors: the interpolation (the curvature at the cell's end nearest
    d = 0), the placing of d in the cell, and the rounding of the table entries. Each table has
    one float bound array, rounded up, so the tables take 24 KB in all.
  - **No more conversion through double.** add_assign and sub_assign go through `addsub` and work
    on the exponents directly.
  - **The error-bound trait.** `lns_addsub_log_error_bound<LookupAddSub>` is 0. The trait bounds
    the add and sub results. Lookup's raw `sb_add` and `sb_sub` remain table approximations.

## Measurements

| layout | table answers | mismatches with the default policy |
|---|---|---|
| `lns<8,3>` | 91.6% | 0 (848 without the bound check) |
| `lns<10,4>` | 96.6% | 0 (7384 without the bound check) |
| `lns<12,8>`, all 33.5M pairs | 97.9% | 0 |
| `lns<16,8>` | 99.1% (99.7% at IndexBits 12) | 0 |
| `lns<20,12>` | 95.9% | 0 |
| `lns<24,16>` | 81.9% (99.7% at IndexBits 16) | 0 |
| `lns<32,24>` | 50.0% | 0 |

Lookup ops/s, before and after: `lns<8,4>` 8.5M to 77M, `lns<16,8>` 8.1M to 44M, `lns<24,16>`
6.3M to 12.7M, `lns<32,24>` 5.8M to 8.8M. The maximum error is 0.

## Tests

- `log_add_algorithms.cpp` compares Lookup with the correctly rounded `DoubleTripAddSub`, encoding
  for encoding, for both add and sub. The comparison is exhaustive up to `lns<10,4>` and sampled
  at `lns<16,8>` (200000 pairs, also with IndexBits 12) and `lns<32,24>` (50000 pairs). The
  `lns<16,8>` corner case "-3 + 5" expects the correctly rounded sum of the encoded operands,
  1.994592, not 2.
- `addition.cpp` and `subtraction.cpp` run `lns<13,0>` with Lookup through the full sweeps at
  level 3. `addition.cpp` adds a level-1 check of six sums past double's range.

## CodeRabbit findings (all valid, all fixed)

- **#2308, local review:**
  - The trait's definition still described the raw `sb_add`/`sb_sub` error. It now bounds the
    add and sub results, in the code and in the docs.
  - The four double bound arrays took 32 KB, twice the table. They are now one float array per
    operation, rounded up, with the same acceptance rates and results.
- **#2308, GitHub:** `VerifyAddition` and `VerifySubtraction` built the reference from
  `double(a) +- double(b)`.
  - **The failure.** Past double's range an operand or the sum is inf or 0 in double, so the
    reference became a range endpoint where the correctly rounded answer is a value. In
    `lns<13,0>`, 1 + 2^1024 gave maxpos.
  - **The fix.** The new `lns_addsub_reference` uses the double sum only where both operands and
    the sum are represented in double, and `lns_rounding::addsub` elsewhere (98ea8238). With the
    old reference the new checks fail: 4 spot checks, and 25 in each sweep.
  - **Already there before this PR.** The default policy had the same problem.
- **#2307:** no findings.

## Open

- #2299: the bposit<64,6,5> pow range screen.
- #2281: bposit<64,6,5> past 53 bits of significand.
- `lns` `pow` from 32 bits goes through `double`.
