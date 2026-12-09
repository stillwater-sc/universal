# Development Session: hfloat Wide-Exponent Arithmetic and the cfloat Exact-Reference Sanitizer Time

**Date:** 2026-12-09
**Status:** Complete -- 2 PRs merged, #2192 and #2185 closed
**Focus:** Fix hfloat's exponent arithmetic, which overflowed `int` once es >= 29 (#2192, filed
while testing erf in #2189). Then bring `cfloat_exact_reference` back under the sanitizer job's
600 s timeout (#2185).
**Issues closed:** #2192, #2185
**PRs merged:** #2195 (04df48b9), #2196 (edb521c4)

## Session Overview

| work | issue | PR | merge |
|---|---|---|---|
| hfloat products, quotients and pow formed in 64 bits; es capped at 29 | #2192 | #2195 | 04df48b9 |
| `cfloat_exact_reference` level 1 trimmed under the sanitizer timeout | #2185 | #2196 | edb521c4 |

## Key Decisions

- **es is capped at 29, not made unbounded.** hfloat stores value = 0.f * 16^e, so a value's
  binary scale is 4e - fbits. Up to es = 29 that scale stays within 2^30 of zero, and the math
  library keeps its scales in `int`. At es = 30 the scale reaches INT_MIN, and at es = 31 `1 << es`
  overflowed in the bias at compile time. A `static_assert(_es >= 1u && _es <= 29u)` now says so.
  Making the math library's scales 64-bit as well would be a much larger change, and no format
  needs an exponent field that wide.
- **Only the two-operand exponent is widened.** A product's or quotient's 4 (ae +/- be) can pass
  INT_MAX even at es = 29, so `floor_div4` takes a long long, and `normalize_chop` computes its
  exponent and shift in long long. It narrows them only after the range check has decided between
  saturating, flushing and a value in range. The conversion to double does its shift in long long
  and returns zero early below 2^-1076.
- **pow's exact power-of-two path had the same wrap, without UB.** Its range margin let
  minpos^2 = 2^-(2^31 + 8) through, and `static_cast<int>` wrapped it to maxpos. UBSan cannot see
  a narrowing cast. It turned up only when each math function's result class (zero, maxpos,
  finite, ...) at hfloat<6,29>'s extremes was compared with es = 28's. The path now checks the
  power against `4LL * emax` and `4LL * (emin - 1)`, as the general path does.
- **#2185: fewer level-1 cases, the reference unchanged.** A profile put 99% of the test's time
  in the exact reference: about 35 us per 8-bit operation at -O0. cfloat's own arithmetic took
  1%. Its `std::vector`-based big-integer core is shared with the posit and lns oracles and is
  simple on purpose, so it stays as it is. Level 1 now runs five of the ten exhaustive 8-bit
  sweeps. Together they cover every pair of the three cfloat flags (subnormals, max-exponent
  values, saturation), and es = 1, 3 and 4. The other five sweeps, and 10x the random trials for
  c48 and the c80/c128 round trips, run at level 2.
- **The trade-off.** CI runs level 1 only, so those five sweeps no longer run in CI. The
  alternative was a per-test TIMEOUT above the job's 600 s. That would have kept them, at the cost
  of a slower sanitizer shard.

## Implementation Details

#2195:
- `include/sw/universal/number/hfloat/hfloat_impl.hpp`: the `static_assert` on es,
  `floor_div4(long long)`, the 64-bit `normalize_chop`, and the 64-bit `convert_to_double` with its
  early zero.
- `include/sw/universal/number/hfloat/math/functions/pow.hpp`: `pow_exact` checks the range before
  it calls `chop`.
- `docs/number-systems/hfloat.md`: es is 1 to 29.

#2196:
- `static/float/cfloat/arithmetic/exact_reference.cpp`: level 1 sweeps `<8,1,t,t,f>`,
  `<8,3,f,f,f>`, `<8,3,t,f,t>`, `<8,3,f,t,t>` and `<8,4,t,t,t>`. Level 2 adds `<8,3,t,f,f>`,
  `<8,3,f,t,f>`, `<8,4,t,t,f>`, `<8,3,f,f,t>` and `<8,5,f,f,f>`.
- `.github/workflows/sanitizers.yml`: the timeout comment named er_math_hyperbolic (~197 s) as the
  slowest test. It now lists the current slowest tests.

## Technical Insights

- **The failures at es = 29 were wrong values, not crashes.** On main, hfloat<6,29>'s
  `minpos * minpos` and `minpos / maxpos` returned maxpos. hfloat<6,30>'s `minpos / maxpos`
  returned 1, and `double(minpos)` returned inf.
- **Comparing result classes across es finds silent narrowing.** UBSan flags signed overflow but
  not a narrowing `static_cast`. Running the same 38 math functions at es = 28 and es = 29 and
  comparing each result's class (781 of them) caught the pow wrap that the sanitizer missed.
- **A slow runner can hide a real speedup.** On #2196's CI run the trimmed test still took 366 s
  under UBSan. Two tests the PR did not touch also ran about 1.7x slower than on #2195's run
  (posit_fused_ops: 334 s, against 191 s). Allowing for that, the test took about 215 s, down from
  321 s, which matches the local -40%. ASan went from 171 s to 131 s.

## Testing & Validation

- **#2195:**
  - `VerifyWideExponent<es>` in `static/float/hfloat/arithmetic/exact_truncation.cpp` tests
    saturation and flush at es = 7, 28 and 29. Four of its cases fail on main at es = 29.
  - hfloat<6,29> pow cases in `static/float/hfloat/math/pow_hyperbolic.cpp`. Three fail on main.
  - All hfloat tests pass under gcc and clang. The 38 math functions are UBSan-clean at es = 29.
- **#2196:** under UBSan -O0, level 1 took 106 s, down from 176 s. All levels pass under gcc and
  clang: level 1 in 4.2 s (gcc) and 4.3 s (clang); all levels in 14.6 s and 14.9 s.

## Next Steps

- blockbinary's bit-by-bit cleanup in `operator>>=` (from the 2026-12-08 session): still not filed.

## References

- `include/sw/universal/number/hfloat/hfloat_impl.hpp`
- `static/float/cfloat/arithmetic/exact_reference.cpp`
- Previous session: `docs/sessions/2026-12-08_hfloat_stirling_coefficients.md`
