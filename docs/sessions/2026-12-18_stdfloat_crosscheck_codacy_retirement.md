# Development Session: C++23 `<stdfloat>` Cross-Check and Codacy Retirement (issues #2265, #2266, #2268)

**Date:** 2026-12-18
**Status:** Complete (PRs #2267, #2269 merged; #2265 and #2268 closed; #2266 open)
**Focus:** Add an API regression test that shows the C++23 `<stdfloat>` types next to their
Universal equivalents and cross-checks them bit for bit; decide how Universal should construct
from those types; retire Codacy from the workflow.
**PRs merged:** #2267 (8eb3aa5b), #2269 (a2134a62)

## Issues filed

| Issue | Scope | State |
|---|---|---|
| #2265 | API regression test in `static/native/float` for `std::float16_t`, `bfloat16_t`, `float32_t`, `float64_t`, `float128_t` | Closed by #2267 |
| #2266 | Construct and convert Universal types from and to the `<stdfloat>` types | Open |
| #2268 | Retire Codacy from the Universal workflow | Closed |

## Constructors or implicit conversion? (#2266)

A probe with g++ 15.2 at `-std=c++23` showed that implicit conversion does not work: `half h =
std::float16_t{...}` and the same for posit, bfloat16, lns and `cfloat<128,15>` are all
**ambiguous**. P1467's tie-break ranks floating-point conversions against each other
(`float16_t -> float` beats `-> double`). It does not rank them against floating-integral
conversions, so the `int`/`long`/`unsigned` constructors every type has make the call ambiguous.

The design filed in #2266, which is not implemented yet:

- **Into a Universal type:** a shared `stdfloat_traits.hpp` with a `std_extended_float` concept
  and an exact carrier (`float16_t`, `bfloat16_t`, `float32_t` -> `float`; `float64_t` ->
  `double`), and one constrained template constructor per type. The widening is exact, so the
  value is rounded once.
- **`float128_t`:** has no exact native carrier on x86, so it needs its own path.
- **Out of a Universal type:** go through the bit-identical Universal type (`std::float16_t` ==
  `cfloat<16,5,uint16_t,true,false,false>`, `std::bfloat16_t` == `bfloat16`) and `bit_cast`.
  Going through `float` and narrowing would round twice.

The new test carries `static_assert` tripwires (`!std::is_constructible_v<half,
std::float16_t>`) to flip when #2266 lands.

## #2265: the `<stdfloat>` cross-check (PR #2267)

`static/native/float/stdfloat.cpp`:

- **Showcase:** declarations and literal suffixes, and a `numeric_limits` table next to `half`,
  `bfloat16` and `cfloat<32,8>`/`<64,11>`/`<128,15>`.
- **Conversion rules (P1467) as `static_assert`s:** widening is implicit. Narrowing needs a
  `static_cast`; even direct-initialization is ill-formed, and the tree's `-Wno-narrowing`
  silences GCC's pedwarn. `float32_t` is a distinct type from `float`. `float16_t` and
  `bfloat16_t` are unordered, so `a + b` has no common type.
- **Bit-exact cross-checks** of `float16_t` vs `half` and `bfloat16_t` vs `bfloat16`:
  - all 65536 encodings round-trip;
  - every rounding tie, plus one float or double ulp either side of it, from float and from
    double, including the tie above maxpos;
  - `+ - * /` and `fma` on random encodings;
  - `sqrt` and `nextafter` on every encoding.
- **CMake:** only this target is raised to C++23 (when `cxx_std_23` is available). Each type is
  gated on `__has_include(<stdfloat>)` plus its `__STDCPP_*_T__` macro, and reports SKIP where it
  is missing: clang (even with libstdc++ 15), MSVC, and C++20 builds.
- **Mutation checks:** double rounding in the conversion gave 63488 and 65024 failures, and `/`
  computed as `a * (1/b)` gave 2050 and 1907.

### What the cross-check found

- **cfloat `nextafter`/`nexttoward`:** the step from `-minpos` toward +inf gave +0. It now keeps
  x's sign and returns -0, as IEEE-754 nextUp does.
- **bfloat16 `nextafter`:** it went through the saturating `++`/`--` (#2096/#2106), so it never
  stepped maxpos to inf or inf to maxpos, and it lost the sign on the step onto zero. It now steps
  the encoding. `nextafter(x, NaN)` stepped x instead of returning a quiet NaN.
- **Regression checks that run on every platform:** `static/float/cfloat/math/next.cpp` and
  `static/float/bfloat16/conversion/rounding_and_stepping.cpp`. Both fail on the old headers. The
  commit carries a `BEHAVIOUR-CHANGE` trailer.

### Toolchain findings (not Universal defects)

- **libstdc++'s 16-bit `std::fma` rounds twice** with GCC 15: it computes a wider fma and then
  converts. It misses the correctly rounded result for about 1 in 380 random `bfloat16_t` triples
  and 1 in 27000 `float16_t` triples. Universal was right and GCC wrong in every case checked
  against exact rationals. The test uses its own reference: TwoSum in double, with a midpoint
  fix-up. A GCC bug report is a candidate; none has been filed.
- **GCC 13.3 cannot link the 16-bit `std::nextafter` at `-O0`** (Ubuntu 24.04, the Coverage job):
  `nextafterf16` and `__builtin_nextafterf16b` are undefined references. GCC expands them inline
  only when optimizing, and the `gcc:13` image (13.5) and GCC 15 link fine. The test's reference
  is now the sorted line of every 16-bit value. Reproduced in `ubuntu:24.04` with its own g++.

### Review

- **Local CodeRabbit:** found that `lo + hi` overflowed float in bfloat16's top binade, so those
  ties were not being checked; fixed with `lo + gap/2`.
- **CodeRabbit on GitHub:** flagged that #2265 asked for `fma` and `nextafter`. Adding them is
  what exposed the defects above.

## Codacy retired (#2268, PR #2269)

**Decision (user, 2026-12-18):** remove Codacy from the workflow.

**Evidence:** 37 commits mention Codacy, and none of them fixed a correctness defect. The findings
acted on were dead stores, a pass-by-value and test struct reshapes. Two were rewrites of correct
code to satisfy a cppcheck misread (#1505, #1510). Of 1622 open C++ issues:

- 591 were `unreadVariable`, mostly the regression skeleton's `test_tag`;
- 337 were `knownConditionTrueFalse`, because cppcheck reads header-only templates without their
  instantiations;
- 355 were Lizard size and complexity limits.

The "0 new issues" gate on an advisory check kept PRs red. Universal's defects are numerical
semantics, which the exhaustive and oracle tests, the sanitizers and CodeRabbit catch. #2267 is an
example: Codacy reported an unused variable and a complexity count on the same PR whose cross-check
found three defects.

**Done:**

- **#2269:** dropped the README badge, `.codacy.yaml`, the `.gitignore` entry and the CLAUDE.md
  advisory-checks row, and the elreal comment no longer names Codacy.
- **Outside the repo:** the owner removed universal from Codacy, and the leftover repository
  webhook to `api.codacy.com` was deleted.
- **No change needed:** the pr-workflow plugin's Codacy mentions exclude it from the CI and merge
  signals, which stays correct for repositories still on Codacy. `.clang-tidy` already enables
  `clang-analyzer-*` (dead stores) and `performance-*` (`unnecessary-value-param`).

## Still open

- **#2266:** the `<stdfloat>` constructors and conversions. When it lands, flip the tripwire
  `static_assert`s in `stdfloat.cpp`.
- **Optional:** a GCC bug report for the double-rounded 16-bit `std::fma`.
