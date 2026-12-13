# Development Session: Float and Conversion Tests Off the Manual Branch (tracking issue #2206)

**Date:** 2026-12-12
**Status:** Complete -- PR #2232 merged (f62d4cc9); #2206 closed
**Focus:** Run the 23 cfloat, bfloat16, takum, conversion, native and internal-block regression
tests that hard-coded `MANUAL_TESTING 1`, had an empty regression branch, or only printed, at
their CMake regression level, and fix what the re-enabled checks exposed.
**PRs merged:** #2232
**Issues filed:** #2230 (decimal converter), #2231 (posit printing)

## Background

#2206 came out of the triage of QA sweep #2201, alongside #2205 (the multi-double tests) and #2207
(integer, fixpnt, rational, areal, sorn, elastic). A hard-coded `#define MANUAL_TESTING 1`
overrides the CMake regression level, so CI ran only the manual branch, which returns success
whatever it prints. Some files had a regression branch that was empty, or that no longer compiled
because nothing had built it in years: four `sqrt` tests passed an argument their verifier had
dropped, `logarithm.cpp` called a removed verifier, `normalization.cpp` instantiated an `es = 1`
type its static_assert refuses, and `single_precision.cpp` used names that no longer exist. The
issue also listed the four `static/native/float/` tests that only print.

## What the re-enabled checks exposed

| defect | before | after |
|---|---|---|
| cfloat `fma` was not fused: it ran in a `cfloat<nbits+fbits+2>`, which flushed small products and rounded twice | `fma(0.059998, 6.25, 386)` in cfloat<16,5> = 386.5; 139 of 10k random cfloat<16,5> triples wrong | the exact product and the addend are added in a `blocktriple<2F+1, ADD>` and rounded once (386.25) |
| `newtons_iteration` sqrt special values | sqrt(0) = 0.83462, sqrt(-1) = 1 | NaN and +/-0 return the argument, a negative one gives NaN |
| `value<>` `operator<<` went through double without the stream flags | `std::scientific` printed `3.14159`; `std::uppercase` printed `inf` | as the float prints it |
| `isRepresentable(a, b)` also removed the factors of 5 from b: the test for a finite decimal | `isRepresentable(1, 5)` = true | false |
| 14 cfloat mathlib verifiers | `return 0` at the first NaN pair, so the rest of the range went unchecked | a NaN pair is a match and the loop continues |
| `VerifyLog`, `VerifyLog2`, `VerifyLog10` | a NaN pair was a failure | a match |
| `to_blocktriple`, two `from_blocktriple` tests, `normalization` | `nrOfFailedTestCases = ...` kept only the last result | `+=` |
| `normalization.cpp` | checked 64 encodings and ignored the type's subnormal and max-exponent flags | every encoding, REP/ADD/MUL/DIV, the type's own flags |
| takum `VerifyAssignment` | NaR == NaR counted as a failure | a match |

The fused fma took three rounds:

1. **The rewrite.** The exact product (`normalizeMultiplication` and `mul` in a MUL blocktriple)
   and the addend are loaded into a `blocktriple<2F+1, ADD>`, added, and rounded once. A zero
   product goes through `+` to get IEEE's signs of zero. NaN operands, inf * 0 and inf - inf are
   NaN.
2. **A signalling NaN.** CodeRabbit's first local review noted that `operator+=` throws
   `cfloat_operand_is_nan` for a signalling NaN when `CFLOAT_THROW_ARITHMETIC_EXCEPTION` is on, and
   fma did not. It does now, and `api/exceptions.cpp` checks all three operand positions.
3. **One fraction bit.** The second local review found that the sum went to `convert()` in a MUL
   window of the target's width, floored at two fraction bits. With one fraction bit, the window
   rounded at the wrong position (`cfloat<4,2>` was wrong in 536 of 1728 triples, `cfloat<6,4>` in
   95644 of 216000), and without the floor its single bit below the fraction was guard and sticky
   at once. The sum now goes over in a `blocktriple<fbits, ADD>`, the layout cfloat's own addition
   hands to `convert()`, with guard, round and sticky bits. `fma.cpp` now checks every finite
   triple of cfloat<4,2>, <5,3>, <6,3,sat> and <6,4> against the exact reference, and
   cfloat<32,8> and <64,11> match `std::fma` on 200k random triples.

## Filed instead of fixed

The issue allowed a separate issue for a defect too large for this PR, referenced from the test.
Two were filed; their checks are in the tests behind a guard that names the issue, and they fail
today when the guard is set.

- **#2230**: `to_decimal_string(value<>)` (the Dragon/Grisu converter in `decimal_converter.hpp`)
  truncates its shortest digits to the precision, has no defaultfloat mode, maps precision 0 to 6,
  and loses digits for large decimal exponents: 9155 of 19986 doubles do not round-trip at
  precision 17. Only `dragon_test.cpp` and `grisu_test.cpp` use it. The Grisu3 core
  (`grisu3_mathgeolib`) is correct: every result it produces is the shortest round-tripping string,
  and `grisu_test.cpp` now checks that against `std::to_chars`.
- **#2231**: posit `operator<<` rounds an exact tie up, truncates in fixed notation (and writes a
  trailing `.` at precision 0), and prints scientific where a double prints `%g`. Its digits are
  right: at precision 17 every posit<16,1> and posit<32,2> value reads back exactly. Whether the
  default format should follow `%g` is a decision for the user.

## The tests

Each file now has a level-1 regression branch that returns `EXIT_FAILURE` on a failure:

- **cfloat**
  - four `sqrt` tests: exhaustive `VerifyCfloatSqrt` for 8- to 16-bit types, plus sqrt of
    +/-0, 1, -1, inf and maxpos;
  - `fma.cpp`: an exact reference (TwoSum on a double product, with the sign of the error picking
    the side at a midpoint), random and full-range operands, special values, exhaustive small
    formats;
  - `logarithm.cpp` and `hyperbolic.cpp`: exhaustive over 8- to 12-bit types;
  - `sqrt_algorithm_reference.cpp`: newtons_iteration within 1 ulp of `std::sqrt` on every
    4099th float encoding;
  - `random_arithmetic.cpp`: 10k per operator on four types (it ran 24M operations at level 1;
    the 1M runs moved to level 2, and 32/40/64-bit runs to level 3).
- **internal**
  - `single_precision.cpp`: blocktriple arithmetic through a `cfloat<32,8>` against native float,
    random and the exact, tie and carry cases;
  - `value/api.cpp`: `value<23>` arithmetic against float;
  - `value/experiment.cpp`: `set()`, and stream output against the float under each flag;
  - `dragon_test.cpp`: the Dragon helpers (power-of-2 and power-of-5 scaling, formatting).
- **conversions**
  - `to_decimal.cpp`: integer<64> and integer<128> products against exact decimal strings;
  - `to_string.cpp`: fixpnt prints its exact decimal value, and a posit at precision 17 round
    trips.
- **bfloat16 and takum**
  - `bfloat16/api/constants.cpp`: each constant is no farther from the true value than its two
    neighbours;
  - takum `assignment.cpp`: a round trip through double.
- **native float**
  - `fractionviz.cpp`: NaN classification and the quiet bit after arithmetic. `MaskToIeee754` now
    renders the 80-bit long double masks.
  - `manipulators.cpp`: to_binary, pretty_print and to_hex against the encoding read with
    `BitCast`.
  - `nextafter.cpp`: `ulp()` against the binade spacing, an oracle that does not go through
    nextafter.
  - `representable.cpp`: `isRepresentable` against an exact fma residual.

## Verification

- All 26 changed tests pass at CI level 1 with gcc and clang, and under ASan + UBSan at -O0 (the
  sanitizer job's configuration; the slowest took 9 s of its 600 s budget).
- The cfloat suite passes, 119/119.
- Each fix's test was compiled against the headers without the fix and fails there.
- The hyperbolic test passes on main as well, so it does not confirm the verifier fix; the
  logarithm test does.
- The full CI tier passed on the merged head, 24 checks across 11 platforms.

## Still open

- #2207: the same work for integer, fixpnt, rational, areal, sorn and the elastic types (26 tests).
- #2230 and #2231, above; #2231 needs the user's decision on posit's default format.
- #2205 is open for the user to close.
