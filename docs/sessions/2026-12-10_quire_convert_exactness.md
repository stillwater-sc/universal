# Development Session: Quire, Mixed-Type Conversion and Integer Comparison Exactness (QA sweep #2201)

**Date:** 2026-12-10
**Status:** #2208 merged; #2204 and #2203 next
**Focus:** Triage QA sweep #2201 (area 14: quire, convert, native, utility) into tracking issues, then
resolve the first of them, #2202: the quire, conversion and integer findings.
**Issues filed:** #2202, #2203, #2204 (tracking), #2205-#2207 (tests disabled with `MANUAL_TESTING 1`),
#2209 (follow-up: exact intermediate for mixed-type operations)
**PRs merged:** #2208 (327bba7c)

## Session Overview

| work | issue | PR | merge |
|---|---|---|---|
| triage of QA sweep #2201 into 3 tracking issues plus 3 test issues | #2201 | - | - |
| quire fixpnt placement, single rounding out, blocktriple bridge, exact mixed and integer comparisons | #2202 | #2208 | 327bba7c |

## What changed in #2208

- **quire**: fixpnt operands are placed with every bit (they kept only rbits + 1 significant bits);
  `to_blocktriple()` puts the leading bit at the REP hidden bit (every value read 8x too small); an
  overflowed sum resolves to +-maxpos through `convert_to<posit>`; `is_modulo` is false; the
  magnitude compares work limb by limb.
- **accumulator protocol**: `accumulator_value` rounds once to a narrow type and to an integral
  type; `accumulator_assign` is exact for a fixpnt that cannot hold 1, and for `fixpnt<64,64,Saturate>`;
  a quire converts to bool as `!iszero()`.
- **convert**: `universal_cast` and `universal_assign` between posit and cfloat go through an exact
  blocktriple bridge when a value lies past double's range. A cfloat target with one fraction bit is
  rounded to nearest even before the hand-over; a posit target with one fraction bit gets a
  two-bit window, so its encoder rounds at the regime and saturates.
- **mixed operators**: computed in double only when the result is provably exact there (a checked
  route: TwoSum, Dekker's product error and the division remainder, then round to odd), otherwise in
  `promote_t`. Mixed comparisons are exact: double when both types fit, the bridge for
  posit/cfloat pairs, else the promoted type with range-end checks.
- **integer**: comparison with a floating-point value is exact (range first, then the truncated part
  plus the fraction); NaN, and a NaturalNumber's NaNN, are unordered; an enum literal compares by its
  value, and a class wrapper of a negative value is below every WholeNumber.

## Key Decisions

- **An exponent beyond int32 in parsed text stays a parse failure** (user, #2201 triage).
- **areal's ubit is not an interval**: `error_tracking_traits` is to be fixed, with a new traits api
  demo, in #2203 (user, #2201 triage).
- **The POWER failure docs point at the QEMU bug** (#2204, user, #2201 triage).
- **Fix six, defer three** (user, on #2208's review): the contained CodeRabbit findings were fixed
  with tests. Three structural ones (`integer<wide> / fixpnt(0.5)`, a tiny operand in a narrow
  product, lns past double's range in a compare) need an exact intermediate for mixed-type
  operations and moved to #2209. Their threads stay open on #2208. The user merged #2208.

## Lessons

- A regression test must reach the path it claims to test: the first `Minimal` wrapper test used
  `cfloat<16,5>`, which took the direct double route and passed without the fix. `cfloat<16,12>`,
  past double's range, reaches the checked route. Every new test was compiled against the previous
  head in a detached worktree to confirm it fails there.
- CodeRabbit can answer on an outdated revision: one reply analysed 252a3247 after 8569c975 had
  changed the code. Re-run the case on the head before changing anything.
- The PR watcher reports `CR_REPLIED` for "thread resolved" acknowledgements: pass their ids with
  `--ack`.

## Still Open

- #2202: the PR used `Relates to`, so the issue is still open for the user to close.
- #2209: exact intermediate for mixed-type operations (the three deferred findings).
- #2204: hfloat/dfloat/dbns/lns/dd-qd follow-ups and the POWER docs (next).
- #2203: native/utility, areal `error_tracking_traits`, and a traits api demo.
- #2205-#2207: tests disabled with `MANUAL_TESTING 1`.
