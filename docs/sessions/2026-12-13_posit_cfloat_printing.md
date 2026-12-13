# Development Session: posit and cfloat Print as double Does (issue #2231)

**Date:** 2026-12-13
**Status:** Complete -- PR #2236 merged (b9321d5b); #2231 closed
**Focus:** Make posit and cfloat `operator<<` produce the same text as a double of the same value
in every float field: ties to even, fixed notation that rounds, defaultfloat as `%g`, and
showpoint.
**PRs merged:** #2236

## Background

#2231 was filed during #2206: posit `operator<<` rounded an exact tie up, truncated in fixed
notation (writing a trailing `.` at precision 0), and printed scientific where a double prints
`%g`. Its digits were right -- at precision 17 every posit<16,1> and posit<32,2> value reads back
exactly -- so the defect was in how the last digit was chosen and laid out.

## Decisions

- **defaultfloat follows `%g`, as a double prints** (user, 2026-12-12, posted on #2231):
  `max(precision, 1)` significant digits, fixed notation for decimal exponents in [-4, P),
  trailing zeros removed.
- **cfloat too** (user, 2026-12-13): posit and cfloat both print through
  `blocktriple::to_string`, and cfloat showed exactly the same deviations. The shared routine
  changed, and cfloat follows `%g` as well.

## What changed

| | before | after (= double) |
|---|---|---|
| `posit<16,1>(4.5)`, scientific, precision 0 | `5e+00` (tie rounded up) | `4e+00` |
| `-0.00721741`, fixed, precision 2 | `-0.00` (truncated) | `-0.01` |
| `-0.473389`, fixed, precision 0 | `-0.` | `-0` |
| `1.0`, defaultfloat | `1.000000e+00` | `1` |
| cfloat `-0` | `0` | `-0` |

- `blocktriple::to_string` keeps K significant digits of the exact decimal expansion with round to
  nearest, ties to even, at any position, including K <= 0 in fixed notation, where the value lies
  below the last printed place and rounds to 0 or to one unit of it.
- `showpoint`, which was ignored, is a new trailing parameter, forwarded by posit, cfloat and
  blocktriple's `operator<<`.
- cfloat's `normalize()` sets an unsigned zero. The sign is restored in `operator<<` and
  `info_print`, not in `normalize()`, which also feeds the arithmetic.

## Found on the way

- **CodeRabbit on the PR:** past a binary exponent of 100000 the digits are approximated from the
  significand and the exponent. When that mantissa rounded up to 10, the output carried two
  exponents (`1e+01e+30127`); it is now formatted in scientific notation and its exponent folded
  in. `info_print` of cfloat `-0` printed `0`.
- **CodeRabbit, local review of the next push:** the same path took the radix twice -- the
  significand's double is already scaled by 2^-radix -- so its magnitude was off by 2^radix
  (2^100084 printed 9.66e+30127, not 1.93e+30128). This predates #2231; it uses the scale now.
- **Host printf differences.** The test compares against the host's printing of the same double,
  and two hosts deviate from the C standard (C17 7.21.6.1) when rounding carries into a new power of
  ten:
  - glibc under `%#g`: `%#.2g` of 99.625 is `1.e+02`, the standard gives `1.0e+02`. showpoint is
    therefore checked against fixed strings, not the host.
  - Apple's libc under `%g`: `%.2g` of about -199.6 is `-2.0e+02`, the standard gives `-2e+02`.
    This failed both macOS jobs in the full tier. The test now applies the standard's
    trailing-zero rule to the host's `%g` string before comparing; our output is not normalized.

## Tests

`static/conversions/to_string.cpp`:

- `VerifyPrintAgainstDouble` (replacing the disabled `VerifyPositAgainstDouble`): posit<16,1>,
  posit<32,2>, cfloat<16,5> and cfloat<32,8>, random encodings and both zeros, precisions 0, 1, 2,
  3, 6, 12 and 17, in defaultfloat, scientific and fixed, with and without uppercase|showpos.
  Against the old headers: 6604 to 7636 mismatches per type.
- `VerifyShowpoint`: 8 cases against the standard's strings.
- `VerifyPrintEdgeCases`: the extreme-exponent carry and magnitude against mpmath values, and
  cfloat `info_print(-0)`.

`static/tapered/posit/api/ostream_formatting.cpp` expected `1.0` in the default output of 1.0;
it expects `1`.

A wider probe (posit<8,0>, cfloat<64,11>, showpoint included) matched double everywhere apart from
the glibc `%#g` carry cases. Of the 291 tests that print posit, cfloat or blocktriple values, 279
passed with gcc; 11 do not build as single files and are untouched by the change, and the twelfth
was `ostream_formatting.cpp`. The full CI tier passed on the merged head, MSVC and both macOS jobs
included.

## Still open

Nothing from #2231.
