# Tracing uncertainty through a computation: the quadratic formula

**[Open the interactive trace](../demos/ubox_trace.html)**: every step of the computation,
every type, with the interval and its width in tiles on hover.

This experiment follows the uncertainty of every intermediate result in a computation. It
measures that uncertainty, draws it, and uses it to compare two ways of organizing the same
mathematics. The test case is the smaller root of 3x^2 + 100x + 2 = 0. The formula as
written and an algebraically equal rearrangement give answers that differ in accuracy by more
than two orders of magnitude, and the trace shows the exact step where that happens.

Each step is evaluated in three uncertainty-carrying number systems: `areal` and `poxel` tile
intervals, and `valid`. Each type uses the uncertainty bit together with full interval
machinery, so every intermediate value is a guaranteed enclosure of the exact value, not an
estimate of it.

## Why

A floating-point result carries no record of how much of it is true. When an answer is
inaccurate, the usual tools say little about where the accuracy was lost:
- **Forward error analysis** bounds the final error. It usually does so loosely, and only
  after someone has done the algebra by hand.
- **Comparing against a higher-precision run** says *that* the answer is off, not *which
  step* lost the digits.
- **Condition numbers** describe the problem, not the algorithm that solves it.

The questions a numerical analyst and an algorithm designer actually need answered are local:
- Which operation destroyed the information?
- How much did it destroy?
- Does a different organization of the same computation avoid the loss?

An enclosure type answers those questions mechanically. If every intermediate value is an
interval that is guaranteed to contain the exact value, then the width of that interval *is*
the uncertainty of the step. That uncertainty includes rounding, the uncertainty of the
inputs, and everything inherited from earlier steps.

Recording that width at every step turns the computation into a time series of uncertainty.
In that series:
- **Error propagation** becomes visible: a step that widens the box is where accuracy is
  lost, and a step that keeps it narrow is where it is preserved.
- **Two algorithms** for the same quantity can be compared step by step, not only by their
  final answers.

This is a way to study the computational dynamics of an algorithm: how uncertainty enters,
moves and grows through it. The same idea drives the interval and unum literature. Universal
makes it an executable, measured experiment that works across number systems.

## What

### The computation

The smaller-magnitude root of 3x^2 + 100x + 2 = 0 is r1 = -0.0200120144216... Gustafson uses
this example in *The End of Error* (pp. 181-184). Two organizations of r1 are traced:

| form | expression | what happens at the critical step |
|---|---|---|
| as written | r1 = (-b + sqrt(b^2 - 4ac)) / (2a) | `-b + sqrt(d)` subtracts two numbers near 100 to get about -0.12 |
| rearranged | r1 = 2c / (-b - sqrt(b^2 - 4ac)) | `-b - sqrt(d)` adds two numbers of the same sign to get about -200 |

The two are algebraically equal. They differ only in floating-point behaviour, which is the
whole point of the experiment.

### The number systems

| series | lattice | enclosure |
|---|---|---|
| `tile_interval<areal<16,5>>`, `tile_interval<areal<32,8>>` | floating-point, with an uncertainty bit | a pair of tiles, rounded outward |
| `tile_interval<poxel<16,2>>`, `tile_interval<poxel<32,2>>` | posit (tapered), with an uncertainty bit | a pair of tiles, rounded outward |
| `valid<16,2>`, `valid<32,2>` | posit, as the Type III unum interval | two posit<16,2> or posit<32,2> ends, each with its ubit |

`valid<n,es>` has `posit<n,es>` ends, each with its ubit: a pair of `poxel<n+1,es>` tiles
([#2001](https://github.com/stillwater-sc/universal/issues/2001)). Its lattice is therefore one
bit finer than that of the poxel of the same width, and it has twice as many tiles.

The uncertainty bit makes each tile either an exact lattice point or the open interval between
two of them. A pair of tiles encloses the true value, with open or closed ends, so no result
is ever silently rounded. The tutorial [A real with an uncertainty bit](../tutorials/a-real-with-uncertainty.md)
introduces tiles, the ubit and the difference between a flag and an enclosure.

### The four traces

Each form is traced with two kinds of operands:
- **Exact operands:** a = 3, b = 100 and c = 2 are exact. Every bit of uncertainty comes from
  the computation itself.
- **Operands within one tile:** each of a, b and c is known only to within one tile on
  either side, (prev(v), next(v)). This models measured or previously rounded inputs. a and b
  occur twice, and interval arithmetic treats each occurrence as independent (the
  *dependency problem*), so these boxes can grow beyond the true range of r1.

### The measures

- **Width in tiles:** how many lattice points and open gaps the box spans. It is the natural
  unit for a tiled number system: 1 tile is the best a type can say, either an exact value
  or the gap between two neighbours.
- **Relative width,** (hi - lo) / max(|lo|, |hi|): about 10^-d means d decimal digits are
  known. The chart plots this on a log scale. A rising line means the box is expanding, and
  a falling one means it is contracting.

## How

### Results

At 32 bits with exact operands, the formula as written loses its accuracy in one step:

| step | areal<32,8> | poxel<32,2> |
|---|---|---|
| `sqrt(d)` | (99.8799133, 99.8799286), 1 tile | (99.8799267, 99.8799286), 1 tile |
| `-b + sqrt(d)` | (-0.12008667, -0.120071411), **2047 tiles** | (-0.120073318, -0.120071411), **4095 tiles** |
| r1 as written | (-0.0200144462, -0.0200119019), 1365 tiles | (-0.0200122199, -0.0200119019), 1365 tiles |
| r1 rearranged | (-0.0200120173, -0.0200120099), **3 tiles** | (-0.020012015, -0.0200120141), **3 tiles** |

- **The cancellation.** Subtracting from 100 keeps the absolute width of the box of `sqrt(d)`,
  about 1.5e-5 in areal, but the value drops from about 100 to about 0.12. The relative
  width grows by the ratio of those magnitudes, more than 800 times. The division by 2a that
  follows scales the box but cannot narrow it.
- **The rearranged form.** It adds instead, so the box of `-b - sqrt(d)` keeps the relative
  width of `sqrt(d)`, and the root ends 3 tiles wide.
- **In digits:** areal<32,8> knows about 4 digits of r1 as written and about 6 of r1
  rearranged. poxel<32,2> knows about 5 and 7.

![Relative width of the box at every step of r1 as written, exact operands: the lines jump at -b + sqrt(d)](../img/experiments/ubox-trace-as-written.png)

![Relative width of the box at every step of r1 rearranged, exact operands: no jump](../img/experiments/ubox-trace-rearranged.png)

valid's line lies just below poxel's: its lattice is one bit finer. At 16 bits the formula as
written is worse than inaccurate:
- **poxel<16,2>:** the box of r1 is (-0.083374, 0.041687). It contains 0, so not even the sign
  of the root is decided.
- **valid<16,2>:** the box is (-0.041687, 0.0208435), half as wide, and it still contains 0.
- **areal<16,5>:** the box is (-0.041687, 0), with an open upper end. It proves that r1 < 0
  but bounds its magnitude only to within a factor of two.
- **The rearranged form at 16 bits** ends at 3 tiles in areal and 7 in poxel and valid. valid's
  7 tiles are on its finer lattice: (-0.0200348, -0.0199738) against poxel's (-0.0200806,
  -0.0199585).

At 32 bits valid<32,2> ends r1 as written in 1365 tiles, as areal and poxel do, but in the box
(-0.0200120609, -0.0200119019). The rearranged r1 is a single open tile,
(-0.0200120145, -0.0200120143).

With operands known only to within one tile, every box starts wider and stays at least as
wide at every step (interval arithmetic is inclusion monotone). The gap between the two
forms survives: at 32 bits, r1 as written ends 8195 tiles wide in areal and 17753 in poxel and
valid, and r1 rearranged ends 9 tiles wide in areal and 15 in poxel and valid.

### What the experiment checks

The program asserts the claims above every time it runs, and fails if any does not hold:
- every box at every step contains the exact value of that step;
- operands one tile wide give a box at least as wide, at every step, as exact operands;
- the rearranged r1 ends in fewer tiles than r1 as written, for every type and both kinds of
  operands;
- the relative width of `-b + sqrt(d)` is more than 100 times that of `sqrt(d)`;
- at 32 bits, r1 as written spans at least 1365 tiles and r1 rearranged at most 3, the same
  counts as the [`quadratic_roots.cpp`](https://github.com/stillwater-sc/universal/blob/main/applications/precision/ubit/quadratic_roots.cpp)
  application;
- `valid<n,es>` and `tile_interval<poxel<n+1,es>>` give the same box at every step, as they
  must, since `valid` is a pair of poxel tiles with the same outward rounding. The traced
  `valid<16,2>` and `valid<32,2>` are one bit finer than the traced poxels, so the program runs
  this check off the page, with `valid<15,2>` and `valid<31,2>`.

### Running it

The experiment is [`applications/precision/ubit/ubox_trace.cpp`](https://github.com/stillwater-sc/universal/blob/main/applications/precision/ubit/ubox_trace.cpp):

```bash
cmake -DUNIVERSAL_BUILD_APPLICATIONS=ON ..
make ubit_ubox_trace
./applications/precision/ubit/ubit_ubox_trace ubox_trace.html
```

It prints the final box of every series and its assertions, then writes the page. The page is
self-contained: inline SVG, no scripts and no external files, with light and dark themes. Each
trace on it has:
- **a chart** of the relative width of every type's box per step, on a log scale, with lanes
  for exact and unbounded boxes;
- **a row per step** that draws every type's box on one number line around the exact value:
  solid caps for closed ends, dashed caps for open ends and arrows for infinite ends.
  Hovering shows the interval and its width in tiles.

### Tracing your own computation

The recorder and the page writer are `universal/utility/ubox_trace.hpp`. Declare the steps
with their exact values, then record the box of each step, once per type:

```cpp
#include <universal/utility/ubox_trace.hpp>

sw::universal::ubox_trace t("r1 as written", "(-b + sqrt(b^2 - 4ac)) / (2a)");
t.step("b^2", 10000.0);                   // the steps, with their exact values
t.step("sqrt(d)", std::sqrt(9976.0L));
auto& s = t.series("areal<32,8>");        // one series per type, in step order
auto bb = s.record(b * b);                // record() returns its argument
auto sd = s.record(sqrt(bb - fac));
std::ofstream f("trace.html");
sw::universal::write_html(f, "page title", "intro text", { t });
```

Any enclosure type can be recorded if it provides `lower<Real>()`, `upper<Real>()`,
`lower_open()`, `upper_open()`, `isnan()` and `isexact()`. When the type also has integral
`lo_key()` and `hi_key()`, the trace reports widths in tiles. A type that cannot provide these
accessors can record a `ubox_box` directly.

Good candidates for tracing:
- **Algorithms with a known stable rewrite:** summation, variance, `log1p`, `expm1`.
- **Iterations:** to watch whether the box converges or diverges, such as Newton's method or
  the Muller-Kahan recurrence.
- **Any kernel** where two organizations compete.

## History

- **2015:** John Gustafson's *The End of Error* introduces the unum, the uncertainty bit and
  the *ubox*, a box of unums that encloses a result. The quadratic formula is one of its
  worked examples (pp. 181-184).
- **December 2020:** issue [#196](https://github.com/stillwater-sc/universal/issues/196) asks
  to visualize the expansion and contraction of the ubox during a computation, using a
  generated HTML page. It proposes the quadratic formula, as written against the rewrite, as
  the test case that drives and demonstrates the visualization.
- **2026, ubit number systems:**
  - **March:** the unum Type I roadmap adds ubox and interval operations
    ([#570](https://github.com/stillwater-sc/universal/issues/570)).
  - **October:** poxel, a posit with an uncertainty bit
    ([#1631](https://github.com/stillwater-sc/universal/issues/1631)), joins areal.
    `tile_interval` gets an enclosing `sqrt`, and six applications measure the flag and the
    enclosure on classic problems ([#1637](https://github.com/stillwater-sc/universal/issues/1637)).
    One of them bounds the roots of this quadratic
    ([#1646](https://github.com/stillwater-sc/universal/issues/1646)).
  - **October:** the `ucalc` calculator gains a `ubox` command that reports a computation's
    tightest box and how decidable it is
    ([#1654](https://github.com/stillwater-sc/universal/issues/1654)).
- **October 2026:** PR [#1691](https://github.com/stillwater-sc/universal/pull/1691)
  implements #196 with `ubox_trace.hpp` and `ubox_trace.cpp`, for the two types that had a
  sound enclosure with `sqrt` at the time: areal and poxel tile intervals. unum Type I's
  `ubound` was left out, because its ends were rounded to nearest, not outward. That was
  tracked in [#1689](https://github.com/stillwater-sc/universal/issues/1689), and `ubound`
  has since been fixed to round outward and given a `sqrt`.
- **November 2026:** after `valid` was rebuilt on poxel tiles
  ([#1686](https://github.com/stillwater-sc/universal/issues/1686)), PR
  [#1997](https://github.com/stillwater-sc/universal/pull/1997) gives it `sqrt`, checked
  against an exact oracle, and adds it to the trace
  ([#1690](https://github.com/stillwater-sc/universal/issues/1690)).
- **December 2026:** the trace is published as this experiment.
- **December 2026:** `valid<n,es>` gets `posit<n,es>` ends, a pair of `poxel<n+1,es>`, and the
  projective circle ([#2001](https://github.com/stillwater-sc/universal/issues/2001)). The
  valid series of the trace are retaken: each is one bit finer than before, and no longer
  coincides with the poxel of its width.

### Next steps

- **unum Type I** (`ubound`) now meets the trace's requirements and is the natural next series.
- **A dependency-aware form:** the dependency problem widens the boxes for operands that occur
  twice. A form that evaluates each operand once, or that subdivides the input box, would
  separate the uncertainty the algorithm creates from the overestimation the interval
  arithmetic adds. `ucalc`'s `ubox` already computes the tightest box for comparison.
- **More computations:** the recorder works with any enclosure type and any sequence of
  steps.
