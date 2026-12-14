# Development Session: Multi-Double nextafter and Integer Operators, areal Infinities and Quiet NaN (issues #2238, #2227, #2234)

**Date:** 2026-12-14
**Status:** Complete -- PRs #2239, #2240 and #2242 merged; #2238, #2227 and #2234 closed
**Focus:** Three follow-ups to the area-14 sweep work: nextafter for td_cascade and qd_cascade,
exact mixed operations between the multi-double types and 64-bit integers, and areal's
`SpecificValue` infinities and the NaN kind its arithmetic delivers.
**PRs merged:** #2239 (8bd72a26), #2240 (3dfff751), #2242 (6065d78f)

## #2238: nextafter for td_cascade and qd_cascade (PR #2239)

Filed during #2205: td_cascade and qd_cascade had no working `nextafter`, and dd_cascade had no
`nexttoward`.

- `math/functions/next.hpp` for td_cascade and qd_cascade steps the last limb by one unit and
  renormalizes the expansion (`renorm4`/`renorm5`). A step past `max()` returns the infinity of
  the direction, instead of letting the renormalization turn the overflow into NaN. A step to
  zero keeps the sign of the start (`copysign(0, v[0])`). `nexttoward` takes a long double
  direction.
- dd_cascade gained `nexttoward`, and its `nextafter` keeps the sign of zero.
- `operator double` and `operator float` of dd_cascade go through `floatcascade::to_double()`,
  so `double(-0)` is -0 (it was +0).
- Each mathlib includes `next.hpp`; new `math/next.cpp` regression tests for td_cascade and
  qd_cascade.
- A step that lands on a tie and carries can fail to round-trip through the next step back.
  This limit is documented and tested, not hidden.

## #2227: mixed operations with an integer operand (PR #2240)

`dd(1) + (1LL << 53) + 1` and the like converted the integer through `double`, so 2^53 + 1 became
2^53 before the operation. #2205 made the constructors exact; the operators still picked the
`double` overload.

- dd, qd, dd_cascade, td_cascade and qd_cascade each have a block of integer operators,
  templates constrained by `std::integral`: `== != < > <= >=` and `+ - * /` in both operand
  orders, and `+= -= *= /=`. Each converts the integer exactly through the 64-bit constructors
  (`<T>_from_integer`). An exact-match template beats the `double` overload that needs a
  conversion, so there is no ambiguity, and narrow integer types and literals take the same path.
- A shared verifier, `verification/multidouble_integer_ops.hpp`
  (`VerifyIntegerOperators<Real>`), runs every operator with 2^53 + 1, 2^62 + 1, INT64_MAX,
  INT64_MIN, UINT64_MAX and 2^63 + 1 and their neighbours, in both orders; each type has an
  `arithmetic/integer_operators.cpp`. Against main's headers each test failed 52 cases.

Found on the way:

- **NaN compared as ordered against a multi-limb value** (local CodeRabbit review): `operator<`
  in dd and the three cascades decided on a lower limb when the higher limbs were not equal, and
  a NaN leading limb is equal to nothing, so `NaN < x` could be true. A lower limb is now
  compared only when the higher limbs are equal. This predates #2227; qd was already correct.
- **A zero divisor threw** in the verifier when QD exceptions are on; the divisions are guarded.
- **CodeRabbit on the PR:** the verifier had no `Integer / Real` check; added (the
  swapped-operand mutation fails 10 cases).

## #2234: areal infinities and the quiet NaN (PR #2242)

Filed during #2207.

| expression | before | after |
|---|---|---|
| `areal<16,5>(SpecificValue::infpos)` | maxpos, `isinf()` false | +inf, as `1 / 0` |
| `areal<16,5>(SpecificValue::infneg)` | maxneg | -inf |
| `inf - inf`, `0 * inf`, `0 / 0`, `inf / inf` | signalling NaN | quiet NaN |
| any NaN operand of `+ - * /` | signalling NaN | quiet NaN |
| `1 / (inf - inf)` under `AREAL_THROW_ARITHMETIC_EXCEPTION` | threw `areal_divide_by_nan` | quiet NaN |

**Decision** (user, 2026-12-14): arithmetic NaN results are the quiet NaN, as cfloat delivers
(IEEE-754 6.2). Only an explicitly signalling NaN operand throws. `setnan()` with no argument
still sets the signalling NaN, and `numeric_limits<areal>::infinity()`, built from `INFINITY`, did
not change.

Tests: `static/range/areal/api/special_cases.cpp` (`TestSpecificValues`, seven configurations
from one to eight blocks) and `exceptions.cpp` (dividing by an invalid result does not throw).
CodeRabbit noted that the special-cases test aborted when built with the throw switch on, since
its `+inf` reference was `1 / 0`; in that mode it now takes `+inf` from the double conversion.

## Verification

- #2227: the integer tests and the cascade `next.cpp` tests PASS with gcc and clang, and under
  ASan + UBSan; 216 of 222 multi-double tests and dependents PASS with gcc built one file at a
  time. The rest are integration/multifile (which links and passes when its files are built
  together), papers/systems-paper (needs the blas headers) and the ucalc warnings from the
  existing poxel tile_interval.
- #2234: 71 of 72 areal tests and dependents PASS with gcc and clang. The one failure,
  `education/internal/blocksignificant_operations.cpp`, does not compile on main either
  (`blocksignificand` with three template arguments) and is unrelated.
- CI: the full tier, sanitizers, coverage and clang-tidy green on each head. On #2242 the
  clang-tidy job's runner could not install its packages and was re-run.

## Still open

- `education/internal/blocksignificant_operations.cpp` does not compile (not filed yet).
- #2230 (Dragon/Grisu converter) and #2161 (POWER QEMU) are unchanged.
