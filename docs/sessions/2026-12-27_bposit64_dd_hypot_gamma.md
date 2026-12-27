# Development Session: bposit<64,6,5> Double-Double Stage for hypot, tgamma and lgamma (issue #2321)

**Date:** 2026-12-27
**Status:** #2321 closed
**Focus:** #2281, #2315 and #2316 gave `bposit<64,6,5>` a double-double stage before quad-double
for every math function except hypot, tgamma and lgamma. This session adds those three, so the
whole library now has the stage.
**PR merged:** #2332 (f363fd022)

## What was built

- **`hypot_dd`** (two and three arguments) repeats `hypot_qd` in dd: a power-of-two scaling, the
  squares, their sum of positive terms, and the root.
- **`lgamma_dd` and `tgamma_dd`** follow multidouble's forms, which the qd stage uses: Stirling
  from 30, the Taylor series at 1 and at 2 within 1/32, the shift
  lgamma(x + n) - log(x (x + 1) ... (x + n - 1)) elsewhere in (0, 30), and the reflection for x < 0.
  Two changes:
  - **The Stirling sum** is fixed at 12 terms in Horner form in 1/y^2. dd's own sum divides by
    y^(2k - 1) term by term. At y = 30 the 12th term is 2^-111 of the sum.
  - **The logarithms are dd's own**, with two Newton steps. `log_dd`, with one step, errs by about
    2^-105 l^2. That is 2^-93 at the l = 72 of the shift's product, where the result can be far
    smaller than l. The first measurement, with `log_dd`, came within 2^-94.9 of the budget.
- **A magnitude floor for lgamma.** In the shift and the reflection the error is absolute, about
  2^-98, because lgamma can be much smaller than the terms it is formed from. `lgamma_dd` reports a
  floor of 1 there (0 in the Taylor windows), and `from_dd` gained a `magnitude_floor` argument, as
  `from_qd` has.

## A shared defect found on the way

The first test run failed at small negative arguments, near -1e-17 to -1e-35. The cause was the
shared `multidouble::special_detail::sin_pi`, used by the reflection of dd, qd, dd_cascade,
td_cascade and qd_cascade:

- It took x - floor(x). For a small negative x that is 1 - |x|, which a dd can hold only if x has
  a single limb; the low limbs of x were rounded away.
- dd `tgamma(-(2^-110 + 2^-170))` was therefore good to about 2^-60. qd fails the same way once x
  needs all four limbs.
- `sin_pi` now takes the nearest integer off limb by limb. Each step is exact, and f = x - n has
  |f| <= 1/2.

The fix changes results for the multi-double types, so the commit carries a BEHAVIOUR-CHANGE
trailer. The worst agreement of their mpmath vectors is unchanged.

## Measurements

| bposit<64,6,5> | qd only | dd then qd | speedup |
|---|---|---|---|
| lgamma | 61 us | 7.2 us | 8.4x |
| tgamma | 51 us | 6.1 us | 8.5x |
| hypot(x, y) | 1.66 us | 0.45 us | 3.7x |
| hypot(x, y, z) | 1.70 us | 0.47 us | 3.6x |

The dd kernels against the qd ones: lgamma 2^-98.7 (in units of max(|lgamma|, floor)), tgamma
2^-98.2, hypot 2^-105.3, against the 2^-90 budget. Results are identical to the qd-only engine.

## Tests

- **`VerifyDdBudget`** covers the new kernels. Its probes are on both sides of each switch of form
  (|x - 1| and |x - 2| = 1/32, x = 30), at the negative zeros of lgamma, next to the poles, and at
  the ends of hypot's range.
- **The zeros of lgamma** are not only -2.457 and -2.747. |Gamma| is 1 twice between consecutive
  poles from -3 down, about -n +- 1/n!; a b-posit can lie that close to a pole for n up to about 18.
  The probes cover each of them.
- **Three-argument hypot** joins the correctly rounded binary checks against the ereal oracle.
- **The multi-double suite** checks tgamma and lgamma of -(2^-110 + 2^-170 + 2^-230 + 2^-290) for
  all five types. It fails for dd and qd before the `sin_pi` fix.
- **Mutations caught:** lgamma's floor dropped for x < 0 (1079 failures), Stirling cut to 7 terms
  (10030), hypot with a double square root (6831), and the old `sin_pi`. Stirling at 9 terms still
  meets the budget (its first omitted term is 2^-92.7 absolute), so 7 is the discriminating cut.

## Still open

Nothing from #2321.
