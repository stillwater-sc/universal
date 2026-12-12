# Development Session: Exact Mixed-Type Operations in a blocktriple Intermediate (tracking issue #2209)

**Date:** 2026-12-12
**Status:** Complete -- PR #2224 merged (f6938f91); #2209 left open for the user to close
**Focus:** Compute mixed-type `+ - * /` and the compound forms in an exact intermediate, round once
into the result type, and compare mixed types without a lossy conversion.
**PRs merged:** #2224 (plus #2223, a chore: ignore the local `.codacy/` folder)

## Background

#2209 came out of QA sweep #2201. Mixed-type operators that could not use the checked double route
converted one operand to the promoted type first. Four rows failed on main:

| expression | main | now |
|---|---|---|
| `integer<1100>(4) / fixpnt<32,16>(0.5)` | throws divide by zero | 8 |
| `integer<1100>(2) * fixpnt<32,16>(0.5)` | 0 | 1 |
| `cfloat<16,12>(1.5 * 2^-1000) * cfloat<32,8>(1.0625)` | 1.5 * 2^-1000 | 1.625 * 2^-1000 |
| `lns<24,0>(2^1100)` against `cfloat<32,12>(2^1100)` | unordered | equal |

## Decision: blocktriple, not efloat

I first proposed efloat as the intermediate. The user asked why, since blocktriple was designed for
exactly this role. efloat had no real advantage: every source type already normalizes into a
blocktriple, the ADD, MUL and DIV layouts are exact for two such operands, and `convert(blocktriple,
T)` rounds into cfloat and posit. The user chose blocktriple.

## What changed

- **`convert/exact_intermediate.hpp`** (new): source traits for cfloat, posit, integer and fixpnt;
  loading both operands into the layout of the wider significand; the unrounded operation; the
  hand-over to the result type; integer truncation by the `integer(double)` rule, with saturation;
  `source_compare`; and the lns comparison in the exponent domain.
- **`convert/mixed_arithmetic.hpp`**: `mixed_binary` and `mixed_compound` route all eight operators
  (the checked double route for narrow pairs, then the intermediate, then the promoted type).
  `op_in_double` scales `*` and `/` operands into [1, 2) by powers of two. `mixed_compare` adds the
  source and lns branches. `significand_bits_v` counts a fixpnt's integer bits.
- **integer, fixpnt**: `normalize()` is constexpr, so `integer += fixpnt` stays a constant expression.
- **tests**: `VerifyExactIntermediate` and `VerifyExactIntermediateLns` in
  `static/conversions/cross_type_conversion.cpp`.

## Gotchas found on the way

- **The hand-over to cfloat and posit.** `convert(blocktriple, T)` rounds at the triple's own fbits.
  A layout wider than the result (from the wider operand) lost fraction bits: a saturating
  cfloat<16,12> maxpos times 0.5 gave 0.5. The result is handed over in a MUL-layout window of the
  result's width, with the lower bits folded into a sticky bit, as `cast_via_blocktriple` does.
- **precision_bits_v reads fbits.** For a fixed-point type that is the fraction alone, so
  `fixpnt<64,16>` counted 16 bits and its 63-bit values took the double route. `significand_bits_v`
  uses `numeric_limits<T>::digits - 1` when that is larger.
- **lns scale() is an int.** It wraps an exponent field of 32 bits or more, so the comparison reads
  floor(E) from the encoding.
- **The exact lns comparison.** E - floor(E) against log2(f) is decided digit by digit by squaring f.
  The squares double in width, so they live in a fixed array (2048 bits). Past that they are carried
  as truncated lower and upper bounds, and a digit counts when both agree. That keeps
  `mixed_compare` noexcept and constexpr. The one undecided case returns unordered, never a false
  equality: it needs a square within about 2^-2048 of 2.
- **Compound fallbacks** call the left type's own op= with an rvalue: an accumulator may define `+=`
  without `+`, or take only `T&&`.
- **PR title scope.** `convert` is not in the conventional-commits scope list; the PR went in as
  `fix(numeric)`.

## Verification

- Each fix has a test that fails on the commit before it. The original rows fail on main.
- Checked against an exact oracle: 200,000 random pairs each across nine type combinations, for all
  four operations and the comparisons (double as the oracle, round-to-odd for division), and
  2.7 million lns comparisons with up to 20 fraction bits. No failures.
- gcc and clang with UBSan locally; the full CI tier (11 platforms, ASan, UBSan, coverage,
  clang-tidy) on the final head.

## Review

CodeRabbit raised 14 findings over three local and two GitHub reviews: a signed-zero bug, small source
pairs and a zero numerator that still converted an operand first, the lns compare inside double's
range, a header that did not compile alone, the wrapped lns exponent, allocation in a noexcept
compare, the compound fallbacks, constexpr regressions, and the wide fixpnt. All were valid and are
fixed with tests.

## Still open

- #2209: close it (the PR says "Relates to").
- #2205-#2207: the regression tests that are still hard-wired to MANUAL_TESTING.
