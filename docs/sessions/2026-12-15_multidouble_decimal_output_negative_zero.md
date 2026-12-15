# Development Session: Multi-Double Decimal Output, Negative Zero, and the POWER Dockerfile Comment (issues #2226, #2246, #2212)

**Date:** 2026-12-15
**Status:** #2226 and #2246 complete (PRs #2245 and #2247 merged, #2244 closed with #2247); #2212 in PR #2248, open
**Focus:** Correctly rounded decimal output for dd, qd and the cascades, and a parse whose width
follows the string; the sign of negative zero in both directions; and a wrong comment in the
POWER cross image.
**PRs merged:** #2245 (0c3bfa78), #2247 (a563ff81)

## #2226: correctly rounded decimal output (PR #2245)

dd, qd and floatcascade (dd_cascade, td_cascade, qd_cascade) printed by scaling with a power of
ten and peeling off one digit at a time in their own arithmetic. Every step rounded, so the last
digits were wrong: at 34 significant digits, 1820 of 2000 dd values were not correctly rounded.
Print, parse, print changed the string at 31 to 33 digits.

- `utility/binary_to_decimal.hpp` computes the exact decimal expansion of the sum of the limbs
  and rounds it once, to nearest, ties to even. The limb sum is `M * 2^E = M * 5^-E * 10^E`, held
  in a small big integer. The three `to_digits` are one call to it.
- Fixed notation took its digit count from log10 truncated toward zero, so every |x| < 1 printed
  a decade off and was patched by moving the point (0.125 at precision 5 printed `.125000`). It
  is now rounded once at 10^-precision, as printf does.
- The sign and zero-ness come from the exact sum, not the leading limb: `{0, 1}` printed 0 and
  `{1, -2}` printed 1.
- Every limb decides inf and NaN. A raw `{1, inf}` printed as a finite value. Infinities of both
  signs mean NaN.
- A stream precision past `int` narrowed to -1 and wrote the terminator into the string.
  `digit_count` caps it at 65536.

The parse, `decimal_to_binary::parse_expansion`, converts at a width that follows the string. A
fixed `53 * N + 20` bits dropped a lower limb far below the leading one: `1 + 2^-200` printed
exactly, and its 201 digits read back as `dd(1, 0)`.

- Trailing fraction zeros are trimmed first. The width is capped at 4032 bits, and every limb of
  an N-double expansion lies within that.
- In `distill`, the guard and sticky tail breaks ties in later limbs too: `1 + 2^-1075 + 10^-1500`
  read as `{1, 0}`.
- A component past double's range saturates the whole value to a signed infinity. `5e330` in dd
  and `1e400` in qd gave limbs such as `{inf, -inf}`, which the new NaN rule printed as `nan`.

**What cannot hold.** The issue asked that every dd round-trip at `max_digits10`. No fixed digit
count does that: the limbs of a multi-double are not one fixed-width significand, and a value
with a small or zero last limb has neighbours closer than 2^-digits. What the PR guarantees, and
tests:

- print, parse, print is stable at every precision inside the finite range;
- every value reads back from its exact expansion;
- a value with every limb nonzero reads back at half an ulp of its last limb;
- a leading limb on a midpoint can read back as other limbs with the same sum. `dd(1, 2^-53)`
  at 38 digits reads back as `{1 + 2^-52, -2^-53}`.

The #2226 checklist was rewritten to these properties at the user's request.

Tests: `verification/multidouble_decimal_output.hpp` and a `conversion/decimal_output.cpp` for
each of the five types; dd `to_string.cpp` has its precision-32 round trips back. Against the old
headers dd failed 506 cases. The overflow strings, added with the distill saturation, failed 10
to 12 cases per type before it.

## #2246: negative zero (PR #2247)

Filed during #2226. `-0` printed without its sign, and `parse("-0")` gave +0, in all five types.

**Decisions** (user, 2026-12-14):

1. A zero value is negative when its leading limb has its sign bit set, as negation already treats
   `-0` (#2060). The other option, the sign of the IEEE sum of the limbs, was not taken.
2. An exact cancellation of nonzero limbs is +0, as IEEE addition gives. `{-1, 1}` and `{1, -1}`
   both print `0.0`; before, `{-1, 1}` printed `-0.0`. The leading limb's sign bit applies only
   when every limb is zero.

- `binary_to_decimal::zero_is_negative(v, n)` gives the sign of a zero sum. The three `to_string`
  implementations use it in place of `hi < 0`.
- `distill` writes `-0.0` into the leading limb for a negative zero, as `std::strtod` does.
- The verification header covers:
  - `-0` and `+0` in scientific, fixed and default notation;
  - a `-0` lower limb under a `+0` leading limb;
  - both orders of a cancelling sum;
  - parse of `"-0"`, `"-0.0e+00"`, `"-0.000"`, `"-0e-400"` and `"-1e-400"`;
  - print, parse, print.

  Against main's headers 10 cases failed per type. `"-1e-400"` already gave -0 on main, because
  it goes through the component loop.

## #2244: an orphaned education file (PR #2247)

`education/internal/blocksignificant_operations.cpp` was in no CMake list, and no longer compiled
against the current `blocksignificand` API. The user decided it should be removed rather than
fixed, and the deletion rode along in #2247.

## #2212: the POWER Dockerfile comment (PR #2248)

The `ppc64le` stage of `docker/ci-cross/Dockerfile` said "Ubuntu 24.04 targets POWER8". Its GCC
13.3 cross compiler defaults to `-mcpu=power9`, as 26.04's GCC 15 does. What differs is whether
the mis-emulated `xststdcsp` appears. GCC 13 does not use it for float classification, and glibc
2.39's libm contains none; GCC 15 emits it, and 26.04's libm uses it 134 times. The comment now
says so, matching `docs/cross-compilation.md` and the toolchain file (#2211).

Any change under `docker/ci-cross/` needs new tags for all three images, so `cmake.yml` moved to
`riscv64-5`, `ppc64le-6` and `mingw-5`. `CI images` built, smoke-tested and published all three
before the full tier started. The POWER and MinGW jobs passed on them; RISC-V was still running
when this log was written.

## Verification

- #2245 and #2247: the five `decimal_output` tests pass with gcc and clang at every commit.
  Across the 209 dependents of the changed headers, 208 pass with each compiler. The one failure,
  `tools/bisection/bisection.cpp`, fails to build the same way on main (a missing include
  directory).
- CI: the full tier, sanitizers, coverage and clang-tidy green on each merged head. CodeRabbit's
  last review of each was clean.
- On #2248 Coveralls reported a decrease. The PR changes only a comment and image tags, so the
  decrease is not one it caused; Coveralls is advisory.

## Process notes

- The PR watcher reported SETTLED on a draft whose full tier had been skipped, and once missed an
  outside-the-diff finding in a review body. Before handing over a merge command, check that every
  check has completed and read the head review's body.

## Still open

- #2248 (#2212) awaits its RISC-V job and the merge.
- dd and qd report `max_digits10` 31 and 63, dd_cascade and qd_cascade 33 and 65.
- With no float field set, the multi-double types print scientific, not `%g` as posit and cfloat
  do since #2231.
- #2230 (Dragon/Grisu converter) and #2161 (POWER QEMU) are unchanged.
