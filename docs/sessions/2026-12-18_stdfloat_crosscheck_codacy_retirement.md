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

## #2266: construction from and conversion to the `<stdfloat>` types (PR #2271)

**Problem:** `std::float16_t` and `std::bfloat16_t` could not construct any Universal type. P1467
ranks the conversion to float above the one to double, but not above the int, long and unsigned
constructors, so the call was ambiguous. No type converted back to a std type.

**Design:** `include/sw/universal/native/stdfloat.hpp` holds the shared concepts. Each of the 25
scalar types gains three constrained members next to its float constructor:

- **Into a Universal type:** a constructor and an assignment through the exact native carrier
  (float, or double for `float64_t`), so the value rounds once. The constructor is `explicit`
  where the type's float constructor is.
- **To `float32_t` and `float64_t`:** an explicit conversion through the type's own float and
  double conversions.
- **To the 16-bit types:** an explicit conversion through double, offered only where every value
  of the type is a double. A per-type `dyadic` argument rules out lns, dbns, lindex, rational,
  dfloat and dfixpnt, because `numeric_limits` cannot tell that 2^(1/256) or 1/3 is not a double.
  `numeric_limits` then rules out the rest: more than 53 digits, or a range wider than double's.

This differs from the issue's bit_cast plan. That plan needs a correct conversion from every type
to `half`, which nothing verifies. Going through double, gated on exactness, rounds once by
construction. `std::float128_t` has no exact carrier on every platform, so it is left out.

**Review fixes:**

- **Header availability:** GCC defines the `__STDCPP_*` macros in the compiler, so a standard
  library without `<stdfloat>` failed to compile every type. `UNIVERSAL_HAS_STDFLOAT` is now set
  only after the header has been included. Reproduced against a copy of libstdc++ with the header
  removed.
- **rational:** the base 8, 10 and 16 specializations were missing the members.
- **Multi-component values:** added dd and td_cascade values whose lower components break a float
  tie, which a route through double would get wrong.

**Tests:** `static/native/float/stdfloat_conversion.cpp` covers 32 instantiations:

- construction over all 65536 encodings of both 16-bit types;
- the out-conversions against Universal's `half` and `bfloat16` rounding, around every rounding
  midpoint;
- `static_assert`s on which conversions each type offers.

Mutations caught: cfloat construction through int (72798 failures), the 16-bit route through float
(71166), lns marked dyadic (a `static_assert`) and `float32_t` through double (3).

## Still open

- **Found in review:** the wide bposit and areal configurations' `operator float` rounded twice.
  Filed as #2273 and fixed on 2026-12-19 by #2274 (below), together with ereal.
- **Optional:** a GCC bug report for the double-rounded 16-bit `std::fma`.

## 2026-12-19: native conversions round once (#2273, PR #2274)

**Problem:** bposit, areal and ereal rounded more than once on the way to float, double and long
double, so a value just above a midpoint of the target rounded onto the midpoint and then to
even. bposit's `operator float` went through double, and its `to_native` applied the scale after a
rounding (a second rounding into the float subnormals). areal summed its fraction bit by bit in
the target type. ereal added its limbs in the target type. The probe also showed areal<64,11> wrong
for a value double holds exactly.

**Fix:**

- **`native/round_bits_to_native.hpp`** (new): rounds a significand, given bit by bit, in one
  step: nearest even, with the target's subnormal precision and overflow to infinity. bposit and
  areal use it.
- **ereal:** the limbs are summed exactly into a non-overlapping expansion. A candidate moves to a
  neighbour while the exact signs of v - c and 2|v - c| - ulp say the neighbour is nearer. One limb,
  zeros and non-finite values keep the plain sum.

**Tests:** `verification/native_rounding_midpoints.hpp` builds values at, just above and just
below midpoints: ties to even and to odd, binade carries, wide exponents, the float subnormals and
float max. Each value is used only if the type holds it exactly, and each test requires the exact
number of cases to be built. bposit<64,2,0> holds nothing below 2^-2, so its values are built from
encodings. There are new `native_rounding.cpp` tests for each of the three types, and the
`float32_t` tie test covers them. Against main's headers every new section fails except
bposit<64,6,5>'s float section, where the old route was exact; a mutation calling the old
`to_native` directly for float fails it 16 times.

**Review fixes:**

- **Local CodeRabbit:** ereal<5,float> converted to double near 2^128. The exact sum overflowed a
  float partial sum (now done on the value scaled by 2^-2), and a candidate at float's overflow
  threshold could not be split into float limbs (float max is now the piece).
- **GitHub CodeRabbit:** the conversions allocate, so ereal's conversion operators are no longer
  `noexcept`, as with its other allocating members. `static_assert`s guard this.

**Decision:** the merge commit carries a `BEHAVIOUR-CHANGE` footer, which git-cliff reads, because
results near a midpoint move by one ulp.

**Still open:** long double targets are covered only through the shared helper's design. The test
driver builds values from doubles, so it does not check a 64-bit or 113-bit long double target.
Filed as #2276 and closed the same day by #2278 (below).

## 2026-12-19: long double midpoint tests (#2276, PR #2278)

**Problem:** the midpoint driver built every test value from doubles, so it could not reach a
target wider than double. The conversions to long double were unchecked.

**Fix:** the driver builds each value in the type's own arithmetic, from r and h of the target and
powers of two: H = X(h) * 1/2, D = H * 2^-k, x = X(r) + H +/- D. A value is used only when X holds
r and h and every step was exact. One path now serves float, double and long double, including
the long double subnormals, where h/2 is no long double.

**New sections:**

- **areal<160,15>:** 144 significand bits with long double's exponent range. Anchors near 1, at
  2^+/-500, 2^+/-1000 and 2^+/-16000, the subnormals and max.
- **ereal<>:** double limbs. Anchors near 1 and at 2^+/-500, deltas to 2^-400.
- **bposit<64,4,13>:** a bposit has at most 62 significand bits, so every normal value is exact in
  long double. The section checks the subnormals and the overflow to infinity.

**Decision (user):** IBM double-double, the ppc64le default long double, is excluded with a clear
message. It has no fixed precision, so it has no single midpoint between neighbours to test. The
sections print a `SKIP:` line with the reason and suggest `-mabi=ieeelongdouble`. They skip the
same way where long double is double. The sections are function templates, because `if
constexpr` in `main` would still instantiate the driver, whose `static_assert` rejects a non-IEEE
target. The library itself is unchanged.

**Checks:**

- **Mutations:** against the headers from before #2274, areal's long double section fails 66 cases
  and ereal's 42. bposit's passes there, as it should: its old conversion to long double already
  rounded once. With the sticky bit removed from `round_bits_to_native` it fails 24 cases.
- **Cross builds under QEMU:** aarch64 (binary128) passes, and `-mabi=ibmlongdouble` on ppc64le
  prints the SKIP line. CI's 11 platforms all passed, POWER among them.
- **Review:** the local and GitHub CodeRabbit reviews found nothing.

**Toolchain traps (not Universal defects):**

- **The local ppc64le cross g++ 15** defaults to IEEE binary128 long double. Building with
  `-mabi=ibmlongdouble -Wno-psabi` gives double-double.
- **The local QEMU 10.2.1** gets ppc64le float arithmetic on subnormal operands wrong. Under it,
  main's own float midpoint tests fail, while CI's POWER job passes with its container's QEMU.

## Issues filed (2026-12-19)

- **#2277:** benchmark the mathlib functions by width class. The triad is width (bits),
  precision (0.5 ULP of the representation) and accuracy (closeness to the true value), measured
  with compute cost. There are 15 classes: 4, 8, 16, 32, 64, 128 and 256 bits, and the embedded
  widths 10, 12, 14, 20, 24, 28, 40 and 48. It builds on the #2164 benchmark, and the decisions it
  lists are open.
