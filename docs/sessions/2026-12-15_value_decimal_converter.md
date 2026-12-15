# Development Session: The value<> Decimal Converter (issue #2230)

**Date:** 2026-12-15
**Status:** Complete (PR #2250 merged, #2230 closed)
**Focus:** Exact, correctly rounded digits and `std::ostream` formatting in
`to_decimal_string(value<>)`, the Dragon/Grisu converter of `number/support/`.
**PRs merged:** #2250 (b562c01f)

## The defect

`to_decimal_string(const internal::value<fbits>&, flags, precision)` in
`number/support/decimal_converter.hpp` gave wrong digits for about half of all doubles. The default
Grisu path falls back to Dragon, so both paths gave the same output. `dragon4` did four things wrong:
- it generated the shortest digits and then **truncated** them to the precision, instead of
  rounding;
- it had no defaultfloat (`%g`) mode, so no flags meant scientific;
- it mapped a precision of 0 to 6;
- its digit loop lost digits for large decimal exponents (5.4e124 printed as `5e+124`).

No number type prints through this converter yet. Only `internal/conversion/dragon_test.cpp` uses
it, and its round-trip and `std::ostream` checks had been disabled since #2206 found the defect.

## The fix (PR #2250)

A binary value f * 2^e is a finite decimal: f * 2^e when e >= 0, and (f * 5^-e) * 10^e when e < 0.
`dragon::exact_digits` computes that one integer with `support::decimal`, so every digit is exact.
`dragon4` is replaced by this approach, which is Dragon4's fixed-format mode.

- `round_digits` rounds the exact digits once, half to even. Because the digits are exact, a tie
  is a true tie of the value.
- `format_decimal_string` follows printf's rules:
  - scientific is `%e`, with precision + 1 significant digits;
  - fixed is `%f`, with precision digits after the decimal point;
  - no flags is `%g`: precision 0 counts as 1, fixed is used for exponents in [-4, P), and
    trailing zeros are removed.
- `showpos`, `showpoint` and `uppercase` are honoured. hexfloat (`fixed | scientific`) is not
  supported and prints as scientific.
- Zero, inf and NaN print as `std::ostream` prints them.
- `multiply_by_power_of_2` and `multiply_by_power_of_5` multiply in chunks of 2^31 and 5^13. A
  subnormal double needs 5^1126, about 800 digits.

### NaN and showpos (the CodeRabbit finding)

CodeRabbit pointed out that `showpos` maps to printf's `+` flag, which signs a NaN too. The
obvious fix, reusing the sign logic of the inf branch, is wrong for `value<>`. `setnan()` and the
double constructor store every NaN with its sign set (the NaR convention), so
`value<52>(quiet_NaN())` would print `-nan`. The NaN branch therefore ignores the sign: `+nan`
with `showpos`, `nan` without it.

### A host difference

macOS's libc++ prints a NaN without the `+` that `showpos` asks for. glibc prints `+nan`, as the
C standard requires. The inf and NaN cases are now checked against literal strings instead of the
host's `std::ostream`. Every other comparison with `std::ostream` passed on all platforms,
including macOS and MSVC.

## Verification

`dragon_test.cpp` now runs five checks:
- the Dragon helpers;
- the cases of the issue, plus ties, carries into the exponent, the `%g` exponent bounds,
  showpoint, uppercase, denorm_min, max in fixed, and the inf and NaN literals;
- the round trip at scientific 17 through `strtod`, 10000 random encodings;
- against `std::ostream`: 1000 small integers times powers of two, three float fields, precisions
  0, 1, 3, 6, 10 and 17;
- against `std::ostream`: 1000 random encodings including subnormals, at precisions 0, 6, 16, 17
  and 25.

The results:
- All five checks pass with gcc and clang.
- Against main's headers the new checks fail 21 issue cases, 4992 round trips, and 15416 and 9132
  strings in the two `std::ostream` comparisons.
- The default Grisu path compiles and prints correctly with both compilers.
- CI: all 28 checks green on the merged head. CodeRabbit's summary covered the head, and its one
  finding (the NaN sign) was fixed.

## Process notes

- `fix(support):` failed the PR title check: `support` is not an allowed scope, so the PR was
  renamed to `fix(internal):`. The failed first run stayed in the check list after the rename, and
  the watcher kept reporting CI_FAILED on it until that run was rerun.

## Still open

- dd and qd report `max_digits10` 31 and 63; dd_cascade and qd_cascade report 33 and 65.
- With no float field set, the multi-double types print scientific, not `%g` as posit and cfloat
  do since #2231.
- #2161 (POWER QEMU `xststdcsp`) waits for Ubuntu's qemu-user.
