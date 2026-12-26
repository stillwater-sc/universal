# Development Session: bposit<64,6,5> Double-Double Stage for the Hyperbolic and Error Functions (issue #2316)

**Date:** 2026-12-25
**Status:** #2316 closed
**Focus:** #2281 and #2315 gave `bposit<64,6,5>` a double-double stage for sqrt, cbrt, the exp and
log families, the trigonometric functions and pow. This session adds `sinh`, `cosh`, `tanh`,
`asinh`, `acosh`, `atanh`, `erf` and `erfc`, where `bposit<64,6,5>` was still 42 to 46 times
slower than the 48-bit class.
**PR merged:** #2319 (d44e1cdb)

## What was built

- **The hyperbolic kernels** (`bposit/math/qd_kernels.hpp`) repeat the quad-double forms in dd:
  - `sinh` and `tanh` go through `expm1` near 0;
  - `asinh`, `acosh` and `atanh` take `log1p` of an argument that does not cancel, with 1 - x
    and x - 1 formed exactly (`one_plus_dd`);
  - huge arguments use the asymptotic forms.
- **erf and erfc** follow multidouble's forms, with three changes, all measured:
  - **The switch.** `erfc` takes the continued fraction from 2 instead of 3. 1 - erf(x) loses
    15 bits at 3, which put dd's own `erfc` at 2^-88.2 relative, past the 2^-90 budget. At 2 it
    loses 8.
  - **The depth.** The continued fraction uses 1000/x^2 + 30 terms. 640/x^2 + 14 already reach
    2^-100 (measured for x from 1 to 20), and the qd depth is 4 times longer.
  - **The division.** erf's series divides by the odd integers through `div_double`, a
    dd-by-double division with one correction step. It is 3 times faster than dd/dd.
- **`expm1_dd`.** dd's own `expm1` divides by n at every Taylor term and took 4.3 us. The new one:
  - halves the argument until it is below 2^-4;
  - sums the series with dd's table of 1/n!;
  - doubles back with e(2y) = e(y)(e(y) + 2).

  It takes 0.74 us, at the same accuracy (2^-103.8). dd's own functions are not changed.
- **Coverage.** Every bposit function except `hypot`, `tgamma` and `lgamma` now has a dd stage.

## Measurements

**The dd kernels against qd**, worst relative difference:

| kernel | worst |
|---|---|
| sinh / cosh / tanh | 2^-104.1 / 2^-105.5 / 2^-104.3 |
| asinh / acosh / atanh | 2^-99.6 / 2^-101.1 / 2^-99.5 |
| erf / erfc | 2^-102.9 / 2^-96.1 |

erfc's worst is at x near 23, where e^-x^2 multiplies the rounding of x^2. It is still well
inside the 2^-90 budget.

**The width-class benchmark**, evaluations per second:

| type | function | before | after | speedup | gap to the 48-bit class |
|---|---|---|---|---|---|
| `bposit<64,6,5>` | tanh | 2.22e5 | 1.28e6 | 5.7x | 7.5x |
| `bposit<64,6,5>` | erf | 7.85e4 | 6.00e5 | 7.6x | 14x |
| `bposit<48,6,5>` | erf | 3.63e6 | 8.24e6 | 2.3x | |

- **Why `bposit<48,6,5>` gains.** Its calls that are not exact in double skip libm and now stop
  at dd.
- **Accuracy.** All are still 0.49 to 0.50 ULP worst and 100% correctly rounded. The results
  are unchanged.

## Tests (`static/tapered/bposit/math/correct_rounding.cpp`)

- **`VerifyDdBudget`** checks every new kernel against its qd kernel. Its arguments:
  - samples, and next to +-1 and just above 1;
  - x from 1.9 to 3.2, the erfc tail, and huge arguments;
  - 64 encodings below each switch of form (0.5, 2, 3 and 6).

  The worst at level 1 is 2^-96.6.
- **The parity runs** (`engine::dd_then_qd` against `qd_only` and the oracle) already listed
  these functions: sampled at `bposit<64,6,5>`, exhaustive at `bposit<16,4,2>` and
  `bposit<16,6,5>`.
- **Mutation checks**, each fails the suite:
  - sinh and tanh without expm1;
  - atanh as the log of a ratio;
  - acosh with an inexact x - 1;
  - asinh without log1p;
  - expm1_dd's series cut at 2^-70;
  - div_double without its correction;
  - erfc's switch moved back to 3;
  - a short continued fraction.
- **The probes below each switch.** Moving erfc's switch back to 3 passed at first, at
  2^-90.02, because no argument sat just below 3. The 64-encoding probes below every switch
  were added for it, and it now fails at 2^-88.7.
- **Results.** Levels 1 to 3, gcc and clang: correct_rounding 44/44, mathlib 16/16 and complex
  9/9 pass.

## Reviews

- The local CodeRabbit review and CodeRabbit's review on GitHub found nothing.

## Open

- `hypot`, `tgamma` and `lgamma` have no dd stage. No issue is filed for them.
