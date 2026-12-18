# Development Session: QA Sweep #2257 -- Fixed-Point, Multi-Doubles and Follow-ups (issues #2258, #2259, #2260)

**Date:** 2026-12-16 to 2026-12-17
**Status:** Complete (PRs #2261, #2262, #2263 merged; #2258, #2259, #2260 closed)
**Focus:** Resolve the three tracking issues of the QA sweep of the fixed-point area: dd/qd and
the cascades, fixpnt and dfixpnt with the quire read-out, and the follow-ups across the error
trackers, the precision advisors, the dbns quire, areal and the mixed-type operators.
**PRs merged:** #2261 (c753caec), #2262 (a959d3d7), #2263 (aa0baf46)

## The sweep and its triage

The v5.19.0 release (#2256) was followed by a QA sweep, #2257 ("QA sweep 2026-12-16:
Fixed-point"), on 255dd8e5. Its deep pass covered `number/fixpnt`, `number/dfixpnt` and
`internal/blockdecimal`. It also reviewed the 37 code commits since the previous sweep. The build,
ctest (640/640) and the ASan/UBSan pass were clean, so every finding came from review and repro
programs.

The triage grouped the findings into three tracking issues, one PR each:

| Tracking issue | PR | Scope |
|---|---|---|
| #2259 dd, qd, cascades | #2261 | `__int128` operands, internal fill with showpos, float conversion, max_digits10 |
| #2258 fixpnt, dfixpnt | #2262 | float compares, NaN and subnormal input, % by zero, Modulo -maxneg, dfixpnt ++/-- and BID multiply, quire into a Modulo fixpnt |
| #2260 follow-ups | #2263 | dbns quire operands, areal throws, error trackers at underflow, analysis recommenders, test gaps of #2224 and #2235 |

## Decisions (user, 2026-12-17)

- **dd/qd max_digits10:** raise to the round-trip bound. It is `ceil((digits + 2 (N - 1)) log10 2) + 1`:
  34 for dd and dd_cascade, 51 for td_cascade, 67 for qd and qd_cascade. The 33/65 set by #2253
  counted only `digits` bits. A lower limb in its top binade, or one below it, is spaced more
  finely than that, and 33/65 lost up to 1724 dd values and 17039 qd values in 20000.
- **dfixpnt integer casts** follow the #2104 rule in both arithmetic modes: saturate to the
  integer's range, and convert a negative value to an unsigned type as 0.
- **fixpnt and dfixpnt exponents** follow the std convention: `min_exponent = 1 - rbits`, and
  dfixpnt `max_exponent = idigits`.
- **TrackedExact** stores its error in `std::common_type_t<T, double>`, option (a) of #2260.
- **dfixpnt Saturate floor/ceil** keep their current behaviour.

## #2259: dd, qd and the cascades (PR #2261)

- An integer wider than 64 bits (`__int128` under gnu++20) went through `long long` in the
  integer operators of #2240, so `dd(1) + 2^100` was 1. It now converts exactly, 64 bits at a
  time (`numerics/integer_split.hpp`).
- `std::internal` put the fill before the `+` of showpos.
- `float(x)` rounded twice through double: `float(1 + 2^-24 + 2^-80)` was 1.
  `numerics/round_to_float.hpp` now decides a tie from the sign of the exact rest.
- A follow-up commit classifies a non-finite double by comparison, so a constexpr float of an
  infinite dd_cascade compiles under clang. Another adds the nextafter-from-infinity cases that
  the checklist asked for.

## #2258: fixpnt, dfixpnt and the quire read-out (PR #2262)

- **fixpnt** compares with float, double and long double exactly. Before, `fixpnt<8,4>(1) == 1.03125`
  was true and NaN compared equal to 0; NaN is now unordered.
- **fixpnt** fmod and remainder are exact on the encodings. Before, `fmod(2^60 + 1, 3)` in
  `fixpnt<96,32>` was 1.
- **fixpnt** unary minus of maxneg wraps in Modulo, as `0 - maxneg` and `abs` do, and
  `isnormal(0)` is false.
- **fixpnt** exp, exp2 and exp10 are rounded onto the fixpnt grid below double's normal range and
  past double's range.
- **dfixpnt** ++/-- step without integer digits; before, they did nothing.
- **dfixpnt** integer casts follow #2104.
- **dfixpnt** operator* builds its product in BCD, so a BID dfixpnt with 10 to 19 digits compiles.
- **dfixpnt** long double converts from every significand bit; binary128 was checked on aarch64.
- **quire** `accumulator_value` into any fixpnt rounds once from the accumulator, and saturates in
  Modulo too (#2116).

## #2260: follow-ups (PR #2263)

- **quire += dbns:** a single operand needs only `3^MAX_B` to fit in 2^1023, not the product
  bound. `dbns<16,6>` fell back to `normalize()`, and `q += 243` held 242; 49795 of its encodings
  were added wrong.
- **areal:** a signalling-NaN operand of `+`, `-` and `*` throws `areal_operand_is_nan` under
  `AREAL_THROW_ARITHMETIC_EXCEPTION`, as `/` and cfloat do.
- **TrackedExact:**
  - A product whose residual underflows is no longer exact: `2^-600 * 2^-500` was 0 with error 0.
  - The error is held in `common_type<T, double>`: `TrackedExact<long double>(2^2000) / 3` had
    error inf.
  - An error carried into a later product that underflows stays at denorm_min.
- **TrackedAreal and TrackedShadow** measure their error from the encoding, or from the native
  float's gap, below the normal range.
- **TypeAdvisor** checks negative data and subnormal minimums. Half met both {-1e10, -1} and 1e-50.
- **recommendMixedPrecision** holds the compute type to 100x the requested accuracy.
- **Autotuner:** a NaN result counts as infinite error.
- **PGOOptimizer::recommend** compares the candidate's epsilon with the requirement. It reads the
  specific type names before the generic FLOAT: bfloat16 used to get binary32's epsilon.
- **Mixed-type operators**, found by the new seeded oracle: a compound assignment into a cfloat
  with one fraction bit rounded the right operand first, so `cfloat<8,6>(-24) -= cfloat<9,6>(56)`
  was -96 instead of -64. It now rounds once through the round-to-odd double route. That route is
  not taken for:
  - a modular result type: `fixpnt<32,4,Modulo>` wraps and keeps the sticky bit, which gave
    6291456.5 for a product whose correct result is 6291456;
  - infinite operands, which keep the left type's own operator, as on main.

  CodeRabbit found the modular and infinity cases during review.

New tests:

- every `dbns<16,6>` encoding as a quire operand;
- the TypeAdvisor table against constants computed independently;
- `cfloat<64,11>` fma against `std::fma` on uint8, uint32 and uint64 limbs;
- `rational<256>` to float and double through the overflow, subnormal and clamp branches;
- a seeded round-to-odd oracle for the mixed operators. It covers posit, cfloat and fixpnt pairs,
  uint8 limbs, 1 and 2 fraction bits, saturating cfloats with maxexp values, and a cfloat past
  double's range.

## Verification

- Every fix's test failed on main, or on the PR's previous commit for review fixes. Each was
  checked by copying the test into a detached worktree. The rational, fma and `pow(x, INT_MIN)`
  items covered code that was already correct, so those tests pass on main as well.
- CI_LITE ctest passed 643/643 on each push, under gcc. The changed tests also passed under gcc
  and clang.
- The tracker tests were cross-run on aarch64 and on ppc64le with IBM long double, under qemu.
  `test_tracked_shadow` on ppc64le passes when built for POWER8. The default-cpu build trips QEMU's
  `isfinite` on a float subnormal, the emulator issue tracked in #2161.

## Open

- TrackedBounded `pow(2, INT_MIN)` gives `[-denorm_min, 1/max]`. The interval encloses the true
  value, but its lower bound reaches below zero, because `1/[max, inf]` is widened outward past 0.
  Noted in PR #2263, not filed.
- Sweep #2257 remains open until it gets its closing map of tracking issues to PRs.
