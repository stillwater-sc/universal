# Development Session: Multi-Double defaultfloat and max_digits10 (issues #2252, #2253)

**Date:** 2026-12-16
**Status:** Complete (PR #2254 merged, #2252 and #2253 closed)
**Focus:** `%g` output for dd, qd and the cascades under `std::defaultfloat`, with `showpoint`,
and the `max_digits10` of dd and qd.
**PRs merged:** #2254 (787f76bc)

## The defects

Both were noted during #2226 and left out of #2245 and #2247. They were filed on 2026-12-15.

- **#2252:** with no float field set, dd, qd, dd_cascade, td_cascade and qd_cascade printed
  scientific: `1` printed as `1.000000e+00`, `0.5` as `5.000000e-01`, `0` as `0.000000e+00`.
  `double` prints `%g`, and posit and cfloat have done so since #2231. `showpoint` was ignored in
  every field. Each `operator<<` passes `fixed` and `scientific` to `to_string()`, which took the
  scientific branch when neither was set.
- **#2253:** `numeric_limits<dd>::max_digits10` was 31 and `numeric_limits<qd>::max_digits10` was 63,
  because both were set to `digits10`. A 106-bit significand needs `ceil(106 * log10(2)) + 1` = 33,
  and 212 bits need 65, which is what dd_cascade and qd_cascade already report. Generic code that
  prints at `max_digits10` lost two digits on dd and qd.

## Decision

The #2231 decision (defaultfloat is `%g`) named posit and cfloat only, so #2252 carried a
decision item: (a) `%g` for all five multi-double types, or (b) keep scientific. The user asked for
both issues to be done in one PR, which took option (a). The `to_string()` member keeps its
scientific default, so code that calls it directly prints as before; only `operator<<` with no
float field changed.

## The fix (PR #2254)

- `utility/binary_to_decimal.hpp` gains `format(limbs, n, precision, float_format, showpoint,
  uppercase)`. It takes the exact decimal expansion of the limb sum (#2245), rounds it once, ties
  to even, and lays it out as printf's `%f`, `%e` or `%g`, with the `#` flag for `showpoint`:
  - `%g` takes precision significant digits (0 counts as 1), is fixed when the rounded decimal
    exponent X satisfies P > X >= -4 and scientific otherwise, and drops trailing zeros unless
    showpoint;
  - a zero sum prints as a zero in the chosen notation.
  It replaces `to_fixed()`. The rounding and layout helpers mirror those of `number/support/dragon.hpp`
  (#2250); the two stay separate headers, as `dragon.hpp` sits on `support::decimal` and I/O.
- The `to_string()` of dd, qd and floatcascade call `format()` for every finite value. A trailing
  `showpoint = false` parameter is new, and the five `operator<<` and the three cascade wrappers
  pass it. The private `append_exponent` helpers had no callers left and were removed.
- dd and qd compute `max_digits10 = ceil(digits * log10(2)) + 1` in integer arithmetic.

## Verification

`verification/multidouble_decimal_output.hpp`, run by the five
`static/highprecision/*/conversion/decimal_output.cpp`, gained:
- defaultfloat against `std::ostream` of `double` for the existing random and edge values at
  precisions 0 to 30, and with uppercase and showpos. The host string is normalized to C17 `%g`
  first, because Apple's libc keeps a trailing zero when rounding carries into a new power of ten
  (#2231);
- literal cases: the table of #2252, the exponent bounds, carries out of the fixed range
  (`9.9999996` at precision 7 is `10`, `999999.5` at 6 is `1e+06`), ties, digits below a double
  (`1 + 2^-100` at 40 significant digits), showpoint in `%#g`, `%#e` and `%#f`, uppercase, showpos,
  and the unchanged `to_string()` default;
- `max_digits10 == ceil(digits * log10(2)) + 1` and `max_digits10 > digits10`.

The results:
- The five tests pass with gcc and clang.
- Against main's headers they fail: 4416 cases for dd (2 of them `max_digits10`), 4414 for
  qd_cascade.
- CI_LITE gcc: static/highprecision/dd (42 tests), internal/floatcascade (11) and static/utility
  (20) pass. The qd and cascade conversion, api and arithmetic tests, compiled directly, pass.
- ucalc prints dd and qd at `max_digits10` with no float field. Its regression checks only lengths
  and numeric values for these types, so the change in format does not affect it.
- CI: every check green on the merged head, POWER included. CodeRabbit reviewed the head with no
  actionable comments; the local CodeRabbit review had 0 findings.

## Still open

- #2161 (POWER QEMU `xststdcsp`) waits for Ubuntu's qemu-user.
