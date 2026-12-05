# Development Session: The Logarithmic Sweeps and the Round-Once Cast

**Date:** 2026-12-03 to 2026-12-04
**Status:** Complete -- 6 PRs merged, QA sweeps #2136 and #2147 closed
**Focus:** Close the leftovers of v5.18.0, run a QA sweep of the logarithmic area, triage it with the
earlier logarithmic sweep #2136 into four tracking issues, and resolve them.
**Issues closed:** #2136, #2139, #2142, #2147, #2149, #2150, #2151, #2152
**PRs merged:** #2146, #2148, #2153, #2154, #2156, #2157

## Session Overview

The session opened on two leftovers of v5.18.0:
- **#2139:** a test of the double-expansion target bound with a saturating cfloat (#2146).
- **#2142:** the known issue of that release. fixpnt `cordic::atanh` was wrong on 8-bit layouts under
  MSVC 19.52 (#2148).

A QA sweep of the logarithmic area followed (#2147). It and the earlier sweep #2136 deep-passed the
same area, and #2147 had left out everything #2136 listed. So the two were triaged together, into four
tracking issues. The integer and universal_cast issue came first, because it held a regression from
#2141: NaturalNumber `sqrt` returned NaNN.

| sweep | tracking issue | PR | merge |
|---|---|---|---|
| #2147 | #2149 integer + universal_cast | #2153 | f0ca2dd9 |
| #2136, #2147 | #2150 lns | #2154 | 1c03f950 |
| #2136, #2147 | #2151 dbns | #2156 | 950c4deb |
| #2136, #2147 | #2152 follow-ups: lindex, dfixpnt, fixpnt, rational | #2157 | 54d9b426 |

Each PR went through local CodeRabbit reviews before every push and then GitHub reviews until a clean
review of the head commit. Branch protection requires an approving review, which CodeRabbit's clean
review does not satisfy. The user admin-merged each PR.

## Key Decisions

All decisions were made by the user on 2026-12-03, before the tracking issues were worked:

- **A1:** the #2104 integer-cast rule extends to lns, dbns and lindex. Truncate toward zero, saturate
  to ±max() (unsigned: max() − 1), NaN to the integer NaR.
- **A2:** lns transcendental functions use libm when the layout fits a double, and efloat with Ziv's
  strategy past it, as cfloat does (#2088).
- **A3:** dbns keeps the double path, and switches to the exact path only past double's range.
- **A4:** dfixpnt text input rounds excess fraction digits half away from zero, like the conversion
  from a double and `*` and `/`.
- **A5:** `ipow` propagates NaNN.

## Implementation Details

### #2149 integer and universal_cast (#2153)
- **NaturalNumber:**
  - `floor_sqrt` runs in a WholeNumber twin;
  - free `isnan`/`isfinite` see NaNN;
  - `ipow` and `pow` propagate it.
- **Integer operators:**
  - `*=` with a literal multiplies by a limb when the literal fits one;
  - comparisons with a literal outside the type's range are exact (`literal_range_side`).
- **universal_cast:** a narrowing cast between binary expansion types (dd, qd, wide cfloat) rounds once:
  - **round to odd** in a double or long double intermediate with two spare bits;
  - **round to nearest in double** for 52-bit targets;
  - **grid rounding** for 51-bit targets;
  - **guards:** every comparison runs on values, with qd and dd rebuilt from their limbs, plus read-back
    checks of the endpoints and the no-subnormal flush rule.
- **Platform rules CI found:**
  - dd and qd are not round-once targets: on aarch64, binary128 round to odd kept a stray bit of a dd target;
  - 51-bit targets take the grid rounding on every platform, because Apple arm64's long double is a double;
  - the IBM double-double long double is excluded from round to odd.

### #2150 lns (#2154)
- **Native input:** conversion rounds z = 2^rbits log2|v| once, with a double fast path and an efloat Ziv
  fallback.
- **lns to lns:** conversion goes exponent to exponent.
- **Wrapping:** a wrapped exponent never lands on the zero/NaN pattern.
- **Stepping:**
  - `++`/`--` step in value order;
  - `nextafter` follows it, and `nexttoward` takes any lns target.
- **Exact functions:** `rsqrt`, `frexp`, `ldexp`, `pow(x, int)` and `log2` are exact on the exponent.
- **The other transcendentals** go through `lns/math/evaluate.hpp`:
  - libm when the layout fits a double;
  - efloat past it, accepted when evaluations at W and W + 64 bits agree;
  - an exact tie rounds to even at the cap;
  - a periodic function starts at W ≥ log2|x| + 2 rbits + 96 and gives NaN past the 2048-bit cap.
- **Smaller changes:**
  - `quire_mul` sums the full exponents;
  - CORDIC add/sub runs rbits + 6 iterations by default;
  - `lns_eq_within_alg_tolerance` compares in the log domain.
- **Platform:** MSVC rejected `(1ll << 63) - 1` in a constant expression for `lns<65,0>`.

### #2151 dbns (#2156)
- **Arithmetic:**
  - double while |log2| < 500;
  - past that, exact exponent pairs for `*` and `/`, and the log domain for `+` and `-`, with L1 − L2 formed
    from the exponent differences;
  - x − x is zero on every path.
- **Conversion to float and double:** rounds once, from 3^b exact as a uint64 or an efloat. efloat's
  rounding mode is forced to nearest and its flags are restored.
- **The quire:**
  - `quire_mul` forms the exact product, and the dbns quire is sized to hold it;
  - `quire_resolve` reads the accumulator's bits instead of going through double.
- **Limits:** numeric_limits exponents come from the range, `epsilon()` comes from argmin_frac, and
  `ulp` is never negative.
- **Exact reference:** a new `verification/dbns_exact_reference.hpp` checks add/sub/mul/div exhaustively
  against efloat.

### #2152 follow-ups (#2157)
- **lindex:**
  - integer casts truncate exactly: a dd_cascade floor, with a qd_cascade retry near an integer;
  - a long double past DBL_MAX takes ln m + e·ln 2 in qd_cascade, from a three-double split that is
    exact for binary128;
  - `max_exponent` comes from maxpos for lbits 1 and 2;
  - conversion from double is staged in double for nbits ≤ 32.
- **dfixpnt:**
  - x / 0 without the throw follows the fixpnt rule;
  - text input rounds its excess fraction digits.
- **fixpnt:** integer comparisons skip the widening when the integer fits. `integer()`/`fraction()` for
  nbits == rbits are documented: a negative `fixpnt<8,8>` cannot hold a fraction in [0, 1).
- **rational:** Stein's binary gcd, and single-comparison `<=`/`>=`.

## Lessons

- **CodeRabbit's quota decides the pace.** Five reviews an hour are shared by the CLI and the GitHub app.
  A large PR draws 8 to 17 findings on its first GitHub review. Skipping the local review at 0 remaining
  keeps the last review for the gate.
- **"Linked Issues check" is a pre-merge warning, not a CI gate.** A PR comment that names the existing
  coverage, or explains a documented choice, answers it without spending a review on a new commit.
- **A conversion test's reference must be finer than the code under test.** The lns<80,60> long-double
  test used the long double log2, 64 bits for a 67-bit exponent. lindex's near-integer check used long
  double too.
- **A wide exponent field can hold a small value.** 2 in lns<70,63> has k = 2^63: an int64 overflow of
  the field does not mean the value is huge.
- **Another session's build blocks this one.** The build-safety hook blocks any command whose text names
  a build tool while a build runs anywhere on the machine. Wait on load and cc1plus, and keep edits out of
  build commands.

## Next Steps

- Release v5.19.0 with these six PRs, whose behaviour changes are listed in `[Unreleased]`.
