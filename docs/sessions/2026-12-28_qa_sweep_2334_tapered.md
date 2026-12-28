# Development Session: QA Sweep #2334 (bposit, takum, valid)

**Date:** 2026-12-27 to 2026-12-28
**Status:** sweep #2334 closed; #2335, #2336 and #2337 closed; #2342 filed
**Focus:** resolve the findings of the QA sweep of the tapered area (bposit, takum, takum_log,
valid), triaged into three tracking issues.
**PRs merged:** #2338 (0792e12b7), #2339 (b27f4fabb), #2341 (194eb3114)

## Triage

The sweep (swept commit bb2da7139) found 21 bugs, 26 regression gaps and 6 performance items.
They were grouped into three tracking issues, one PR each:

| Tracking issue | PR | Scope |
|---|---|---|
| #2335 takum, takum_log | #2338 | 64-bit rounding functions and long double conversion through double, takum_log fma, pow and constants, traits, istream |
| #2336 bposit, valid | #2339 | wide-range math through double, remainder, fma's stack quire, istream; valid contains, bounds, `<=`, triviality, `1 / [0, 1]` |
| #2337 follow-ups | #2341 | test gaps left by #2326, #2329 and #2332 |

## What was fixed

- **takum (#2338).** `trunc`, `floor`, `ceil`, `round`, `frac`, `fmod`, `remainder` and `hypot`
  went through double wherever the range fits one, dropping the bits past 53 at 58 to 64 bits:
  `trunc(2^40 - 2^-15)` was 2^40. They now take an exact path (`math/exact_rounding.hpp`).
  Long double conversion narrowed to double first, so values outside double's range became NaR,
  0 or minpos; it now decomposes the long double exactly and rounds once. takum_log `fma` is
  correctly rounded instead of `std::fma` in double, and its constant table is regenerated at
  2^-63, rounded to odd, and checked against a 400-bit efloat reference. The wide-path division
  and rsqrt use 128/64 divisions where `__int128` exists: `takum<32,3>` division from 199 ns to
  28 ns.
- **bposit (#2339).** A configuration past the quad-double engine, such as `bposit<32,6,8>`, was
  evaluated in double, whose range ends near 2^1024: `sqrt(2^1400)` was NaR. Those
  configurations now evaluate in efloat with Ziv's strategy (`math/efloat_engine.hpp`), and the
  double shim is gone. `remainder` is decided from the fields, and `fmod` and `remainder` reduce
  by modular exponentiation: `fmod(maxpos, 3 minpos)` at `<64,4,24>` from 25 ms to 1 us. `fma`
  no longer builds a 2 MB quire on the stack; it is an exact sum in a 256-bit window, rounded
  once. `quire::operator+=` works in place over the limbs the operand touches, with fdp results
  of posit, cfloat and bposit bit-identical to before.
- **valid (#2339).** `<=` and `>=` were `<` or `==`; they now mean certainly at or below.
  `contains` compared through long double, so `[0.5, 0.75].contains(0)` was true; it is exact
  for every arithmetic type. `lower<Real>()` and `upper<Real>()` round outward, `1 / [0, 1]` is
  `[1, inf)`, and the type is trivially constructible.
- **follow-up tests (#2341).** Tests for behaviour that is correct on main but that no test
  would have caught regressing: lns `pow` next to a half-integer, multi-double `pow` parity of a
  y past 2^53 carried in the lower limb, NaN and inf against a wide `__int128`, posit comparisons
  with a long double, and the limb-by-limb loop of the multi-double `sin_pi`. Each was checked
  against a mutation of the code it guards.

## CI findings

The full tier of #2339 found three platform problems that local gcc and clang runs could not:

- **MSVC.** `bposit::encode` came out one regime step low when the scale was an exact negative
  multiple of 2^es, with the floor division written as truncating `/` and `%` plus a fixup. That
  is correct C++, and only the test's call site was wrong; the library's own call gave the right
  value. A shift and a mask fixed it. The cause is open in #2342.
- **MSVC and macOS ARM64.** `long double` is `double` there, so the 64-bit tgamma and pow test's
  reference was wrong. That part is skipped where long double is not wider than the type.
- **MinGW.** `tgammal` overflows for large negative non-integers, so the tgamma part is skipped
  there.

## Decisions

- **bposit `epsilon()` keeps returning minpos** where 2^-fbits lies below the range, and the
  behaviour is documented (2026-12-27).
- **Wide bposit configurations evaluate in efloat**, replacing the double shim of #1666
  (2026-12-27).
- **valid `<=` and `>=` mean certainly at or below:** sup(lhs) <= inf(rhs), openness respected,
  NaR unordered (2026-12-27).

## Lessons

- A wide-range `atan2` whose ratio is an exact midpoint never converges in a Ziv loop: every
  attempt returns the midpoint. It needs an exact check, as `atan2_tiny` does for qd.
- A near-tie search must reproduce the implementation's own intermediates. The lns `pow` test
  first built z from `double(y)` instead of libm's `exp2(j / 2^rbits)`, and passed against the
  mutated code.
- Sample where the quantity of interest is dense. Over a wide range, z is quantized to ulps and
  the search found one case; near a binade edge it found 158 in 400000 samples.

## Still open

- #2342: the cause of the MSVC `encode` failure.
