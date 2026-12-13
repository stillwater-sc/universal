# Development Session: Integer, Rational, areal, sorn and Elastic Tests Off the Manual Branch (tracking issue #2207)

**Date:** 2026-12-13
**Status:** Complete -- PR #2235 merged (1d779fac); #2207 closed
**Focus:** Run the 26 integer, fixpnt, rational, areal, sorn and elastic regression tests that
hard-coded `MANUAL_TESTING 1` at their CMake regression level, and fix what the re-enabled checks
exposed.
**PRs merged:** #2235
**Issues filed:** #2234 (areal infpos/infneg and NaN results, decision item)

## Background

#2207 is the third of the tracking issues from QA sweep #2201 for tests that override the CMake
regression level with a hard-coded `#define MANUAL_TESTING 1`, after #2205 (multi-double) and #2206
(float and conversion). CI ran their manual branches, which print and return success. Each of the
26 files now has a level-1 regression branch that returns `EXIT_FAILURE` on a failure, with levels
2-4 enabled in a standalone build. `static/fixpnt/binary/api/api.cpp` read no guard at all; its
inert flag block is gone.

## What the re-enabled checks exposed

| defect | before | after |
|---|---|---|
| rational -> float/double/long double divided `Real(n) / Real(d)`, rounding twice | about 1 in 10 random `rb64` -> double an ulp off | `rational_exact::to_native` rounds once (a wide blockbinary quotient with a sticky bit), subnormals included, in every base |
| double -> `rational<nbits, base2>` searched fields up to 2^(nbits-1) - 1 | `rb8(0.004)` = 1/127 | 1/128, the closest: the field reaches 2^(nbits-1) when the sign moves to the other field, as `exact_store` already allowed |
| edecimal `operator>(long, const edecimal&)` evaluated `lhs < rhs` | `3 > edecimal(5)` true | false |
| erational `to_string()` | `"TBD"` | `"-3/64"` |
| areal under `AREAL_THROW_ARITHMETIC_EXCEPTION` threw nothing, and `SpecificValue::qnan` set the signalling NaN | `1 / 0` = inf with the switch on | throws `areal_divide_by_zero`, as cfloat does; a signalling NaN operand throws; a quiet NaN propagates quietly |

Two failures were in the tests:

- `mod_complex_mul.cpp` compared against a double reference that ignored fixpnt Modulo's
  wrap-around. It now uses an exact integer oracle of Modulo's rounding (round to nearest even at
  rbits, then wrap): exhaustive up to 6 bits, sampled with a fixed seed above that.
- edecimal `exceptions.cpp` defined `DECIMAL_THROW_ARITHMETIC_EXCEPTION`, which nothing reads; the
  macro is `EDECIMAL_THROW_ARITHMETIC_EXCEPTION`.

## New shared verifiers

- `verification/rational_test_suite.hpp`: an exact rational -> native oracle (a 320-bit blockbinary,
  no division) and a brute-force closest-rational oracle for native -> rational.
- `verification/erational_test_suite.hpp`: 40-digit operands against an `einteger` oracle, checking
  the value, lowest terms, the sign and that no -0 appears.
- `verification/sorn_test_suite.hpp`: sorn + - * tightness (the result is exactly the lattice
  intervals the exact set meets), next to `enclosure.cpp`'s soundness checks.

Each was mutation-checked: a wrong operator, or a result left unreduced, makes it fail.

## Review and CI

- The first local CodeRabbit review found six valid gaps: levels 2-4 defaulted off in four
  standalone builds, a quiet NaN operand did not propagate in areal division, and the
  `mod_complex_mul` sweeps at levels 3-4 were impractically long (now sampled: 1<<22 tuples of
  8- and 10-bit formats, 1<<24 of 12-bit).
- The full tier's Android ARM64 job failed: NDK libc++'s `std::complex<T>::operator*` calls
  `std::isinf`, `std::isnan` and `std::copysign` on T, which fixpnt does not provide. `complex_api.cpp`
  uses `sw::universal::complex<T>` (`universal/math/complex.hpp`), the library's own type, instead.

## Filed instead of fixed

- **#2234**: areal `SpecificValue::infpos`/`infneg` give maxpos/maxneg rather than infinity, and
  arithmetic NaN results are signalling. Whether areal should have an infinity encoding at all is
  a decision for the user, so it is filed with a decision item.

## Test results

| | gcc 15 | clang | ASan + UBSan, -O0 |
|---|---|---|---|
| the 26 files, CI level 1 | 26 PASS, no warnings | 26 PASS | 26 PASS, slowest 6 s |
| 93 other tests including the changed headers | 93 PASS | | |

The full CI tier passed on the merged head, including Android ARM64 and RISC-V.

## Still open

- #2234 (decision item).
- #2201's sweep: #2205, #2206, #2207 and #2209 are done.
