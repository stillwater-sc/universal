# Numerically challenging problems


Here's a summary of what each demonstrates:

```text
  ┌───────────────────┬──────────────────────────────────────────────┬───────────────────────────────────────────────────────────────────────┐
  │      Example      │                IEEE Behavior                 │                            areal Behavior                             │
  ├───────────────────┼──────────────────────────────────────────────┼───────────────────────────────────────────────────────────────────────┤
  │ rump.cpp          │ All IEEE types give ~10²¹ (wrong)            │ td_cascade (159 bits) needed for correct -0.827; areal flags overflow │
  ├───────────────────┼──────────────────────────────────────────────┼───────────────────────────────────────────────────────────────────────┤
  │ muller.cpp        │ Converges to 100 (wrong - should be 6)       │ Flags [UNCERTAIN] at iteration 4, warning not to trust                │
  ├───────────────────┼──────────────────────────────────────────────┼───────────────────────────────────────────────────────────────────────┤
  │ chaotic_bank.cpp  │ Double goes negative at year 18 (impossible) │ Could warn of accumulating error                                      │
  ├───────────────────┼──────────────────────────────────────────────┼───────────────────────────────────────────────────────────────────────┤
  │ quadratic.cpp     │ Float loses discriminant precision silently  │ Flags [UNCERTAIN] when discriminant cancellation occurs               │
  ├───────────────────┼──────────────────────────────────────────────┼───────────────────────────────────────────────────────────────────────┤
  │ thin_triangle.cpp │ Float has 15% error in Heron's formula       │ Flags [UNCERTAIN] on (s-a) where cancellation occurs                  │
  ├───────────────────┼──────────────────────────────────────────────┼───────────────────────────────────────────────────────────────────────┤
  │ newton.cpp        │ Shows convergence without indication         │ Flags [UNCERTAIN] when rounding affects division                      │
  └───────────────────┴──────────────────────────────────────────────┴───────────────────────────────────────────────────────────────────────┘
```

The key insight from Muller's recurrence is particularly striking - IEEE confidently computes 100, but the correct limit is 6. The areal type starts
flagging [UNCERTAIN] at iteration 4, warning the programmer that something is wrong before the result becomes completely nonsensical.

The Rump polynomial now shows that:
  - IEEE float/double/long double: All wrong
  - dd_cascade (~106 bits): Still wrong
  - td_cascade (~159 bits): CORRECT
  - qd_cascade (~212 bits): CORRECT

This demonstrates the extreme precision requirements for this pathological example - roughly 140-150 bits are needed to get the correct answer.



## Flag or enclosure: the #1637 applications

A single ubit tile (`areal`, `poxel`) is a **flag**: it reports that a result is inexact, but the tile it returns need not contain the true value. A `tile_interval<Tile>` (`universal/utility/tile_interval.hpp`), a pair of tiles, is an **enclosure**: it always contains the true value, and it decides a sign only when it can prove it. Each application compares rounding formats, single tiles and tile intervals at equal storage (the ubit counts toward the width), and asserts the outcome.

| application | the question | rounding formats | tile interval |
|---|---|---|---|
| `rump_polynomial.cpp` | f(77617, 33096) = -0.8274 | float, double and posit<32,2> are wrong; posit even has the wrong sign | contains -0.8274; honestly undecidable at 32 and 64 bits, where more than 120 bits are needed |
| `muller_kahan.cpp` | the limit of x_{n+1} = 111 - (1130 - 3000/x_{n-1})/x_n, which is 6 | all settle on 100; so does the single poxel tile, though flagged | contains the exact iterate at every step, then widens instead of converging to 100 |
| `geometric_predicates.cpp` | the sign of det(M^k), positive for every k | double gets k = 1 right, then reports 0 from k = 5 (with fused multiply-add) or the wrong sign at k = 20 (without) | never asserts a wrong sign; 64-bit tiles prove det(M) > 0 |
| `bbp_tail.cpp` | is the BBP tail S = 9.1e-22 in (0, 1e-16)? | half flushes to 0; posit<16,2> rounds S up to minpos | areal<16,5> and poxel<16,2> prove S > 0 but cannot bound it below 1e-16 (smallest tiles end at 1.2e-7 and 2.2e-16); poxel<16,3>, the same 16 bits with more range, proves 0 < S < 1e-16 |
| `griewank_sign.cpp` | the sign of 1 - cos x cos y - (x^2+y^2)/4000 at x = y = 1e-8, which is +1e-16 | float, double and posit<32,2> round cos to 1 and report g < 0 | undecidable at 32 bits and in areal<64,11>; poxel<64,2>, with 58 fraction bits near 1, proves g > 0 |
| `quadratic_roots.cpp` (#1646) | bound both roots of 3x^2 + 100x + 2 by the quadratic formula, where a and b occur twice (the dependency problem) | r1 as written loses most of its digits to cancellation: 4% off in half and more than 100% in posit<16,2> (whose b^2 = 10000 rounds to 9984), 5.6e-6 in float and 2.3e-6 in posit<32,2> | every enclosure verified exactly; r1 as written is 1365+ tiles wide, against 3 for the rearranged 2c / (-b - sqrt(d)) and 1 for the tightest; at 32 and 64 bits ULP-wide operands widen it 4 to 7 times more |

The expected outcomes were checked against exact arithmetic before the applications were written (#1637).

## Watching the box: `ubox_trace.cpp` (#196)

`ubox_trace.cpp` records the tile interval of every intermediate step of r1 for 3x^2 + 100x + 2 = 0 (the same expressions as `quadratic_roots.cpp`) in areal and poxel tile intervals and in `valid` (the Type III unum interval) at 16 and 32 bits, for the formula as written and rearranged, with exact operands and with operands known only to within one tile. It writes a self-contained HTML page (`ubox_trace.html`, or the path given as its argument): a chart of each box's relative width per step, and a row per step that draws every type's box on one number line around the exact value. The page shows the box of `-b + sqrt(d)` jumping by three orders of magnitude in the formula as written (at 32 bits, from 1 tile for `sqrt(d)` to 2047 and 4095 tiles), and the rearranged form keeping it to 3 tiles.

The recorder and the page writer are `universal/utility/ubox_trace.hpp`. Any enclosure type with `lower<Real>()`, `upper<Real>()`, `lower_open()`, `upper_open()`, `isnan()` and `isexact()` can be recorded; `tile_interval<Tile>` and `valid` also report their width in tiles (`lo_key()`, `hi_key()`). `valid<n,es>` is a pair of `poxel<n+1,es>` tiles (#2001) with the same outward rounding as `tile_interval<poxel<n+1,es>>`, and the program asserts that `valid<15,2>` and `valid<31,2>` give the same box as `poxel<16,2>` and `poxel<32,2>` at every step (#1690). The traced `valid<16,2>` and `valid<32,2>` are one bit finer than those poxels.

The experiment is written up, with its why, what, how and history, in [Tracing uncertainty through a computation](../../../docs/experiments/ubox-trace-quadratic.md). The documentation site publishes a generated copy of the page, `docs/demos/ubox_trace.html`, and the write-up shows two of its charts, `docs/img/experiments/ubox-trace-as-written.png` and `ubox-trace-rearranged.png`. Regenerate the page from the repository root whenever this program or `ubox_trace.hpp` changes the trace, then update the charts and the numbers in the write-up, and commit the result:

```bash
cmake --build build --target ubit_ubox_trace
./build/applications/precision/ubit/ubit_ubox_trace docs/demos/ubox_trace.html
```

The program checks its own assertions and prints `PASS`, and its output is the same with gcc and clang.
