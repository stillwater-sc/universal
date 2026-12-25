# Development Session: bposit<64,6,5> Double-Double Stage for the Trigonometric Functions and pow (issue #2315)

**Date:** 2026-12-25
**Status:** #2315 closed
**Focus:** the dd stage of #2281 covered `sqrt`, `cbrt` and the `exp` and `log` families. This
session extends it to `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2` and `pow`, where
`bposit<64,6,5>` was still 30 to 140 times slower than the 48-bit class.
**PR merged:** #2317 (78e229ce)
**Filed:** #2316, the dd stage for the hyperbolic and error functions

## What was built

- **The trigonometric functions.**
  - **One reduction.** `evaluate_pio2` (`bposit/math/trigonometry.hpp`) reduces x modulo pi/2
    once, exactly, and hands the same quadrant and remainder to the dd stage and, if needed, the
    qd stage. `sincos_dd` evaluates dd's `sincos` on the remainder.
  - **The inverse functions.** `asin` and `acos` go through `atan2` on dd, with 1 - x and 1 + x
    formed exactly (`one_plus_dd`). `atan2` gets a binary `evaluate_dd`.
- **The reduction itself.** Profiling showed `reduce_pio2` took 1.5 of sin's 2.5 microseconds:
  it walked the 2/pi bits one at a time. It now works on words (masks, `countl_zero`, a 53-bit
  field extractor) and takes 215 ns, with output bit-identical to the old code over 3.7 million
  samples and an exhaustive `bposit<16,6,5>` run. That moved sin and cos from 2.3 to 5.0 times
  faster.
- **pow.**
  - The dd stage computes y log x in double-double and takes exp of it. The error bound scales
    by 1 + |y log x|, since an absolute error in the exponent is a relative error in the result.
  - The range screen of #2312 now uses that dd product instead of the qd one, so the common case
    never forms a qd logarithm. The qd stage still computes its own product.
- **The removed code.** The old qd-only `sin_kernel`, `cos_kernel`, `tan_kernel` and
  `sincos_kernel` were removed. Nothing used them any more.

## Measurements (width-class benchmark, `bposit<64,6,5>`)

| function | evaluations/s before | after | speedup | gap to the 48-bit class |
|---|---|---|---|---|
| sin | 2.32e5 | 1.15e6 | 5.0x | 7.6x |
| cos | 2.19e5 | 1.09e6 | 5.0x | 7.9x |
| tan | 1.93e5 | 8.85e5 | 4.6x | 9.3x |
| atan | 8.00e4 | 6.73e5 | 8.4x | 15x |
| pow | 5.38e4 | 4.16e5 | 7.7x | 8.9x |

- **Accuracy.** All five are still 0.50 ULP worst and 100% correctly rounded. The results are
  unchanged.
- **The dd kernels against qd.** The worst relative difference is 2^-104 for the trigonometric
  and inverse functions, and 2^-100 for pow after the 1 + |y log x| scaling. Both are well
  inside the 2^-90 budget.

## Tests (`static/tapered/bposit/math/correct_rounding.cpp`)

- **`VerifyTrigNearPio2`.** sin, cos and tan at the 7 encodings around each of 48 multiples of
  pi/2 (k up to 2^30), through all three engines.
- **`VerifyArcNearOne`.** asin and acos at encodings just inside +-1.
- **`VerifyDdBudget`.** Each dd kernel compared with its qd kernel against the 2^-90 bound, on
  sampled arguments, near k pi/2 and near +-1.
  - **Why it is needed.** A dd kernel with a 2^-78 error rarely changes a rounding, so the
    parity runs miss it. `asin` through 1 - x^2 passed them all, and only this test fails it.
- **The binary and pow checks** (`VerifyBinary`, `VerifyPowTies`, `VerifyPowNearOne`) gain
  dd-then-qd runs next to the qd-only ones.
- **Mutation checks that fail:**
  - the trigonometric remainder truncated to one double;
  - `acos` with an inexact 1 - x;
  - `pow` with a double logarithm;
  - `asin` through 1 - x^2 (`VerifyDdBudget`).

## CodeRabbit findings

- **Valid, fixed.** The test centres near k pi/2 were computed in double, which sits 3 to 6
  encodings from the nearest `bposit<64,6,5>` encoding, so the +-3 window missed it. The
  centres are now rounded from the exact value with `round_oracle`.
- **Rejected, withdrawn.** CodeRabbit read the 64-bit "dd then qd" runs as running libm first.
  libm runs only for types exact in double, which `bposit<64,6,5>` is not
  (`correctly_rounded.hpp:75`).

## Open

- #2316: the dd stage for the hyperbolic functions (tanh is 42 times slower than the 48-bit
  class) and erf and erfc (46 times). tgamma and lgamma stay out of scope.
