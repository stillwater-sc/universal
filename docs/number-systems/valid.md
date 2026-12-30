# Valid: Sets of Reals on the Projective Circle

## Why

Floating-point computation gives you a single number as the answer, but the true mathematical result almost always lies *between* representable values. How far off is the answer? Standard floating-point doesn't tell you. You need to run the computation a second time in higher precision, or perform a separate error analysis, to have any idea of the accuracy.

A `valid` is John Gustafson's answer from the posit work (*Posit Arithmetic*, "Posits4", section 3.6): a pair of posits, each with an uncertainty bit, that together name a contiguous set of reals. Every operation returns the tightest such set around its exact result. Unlike ordinary interval arithmetic, the set lives on the projective circle, where -inf and +inf are one point. So `1 / [-1, 1]` is a single set, `[1, -1]` through infinity, rather than "everything", and `0 / 0` and `sqrt(-1)` are sets too (the whole circle and the empty set), not errors.

## What

`valid<nbits, es>` stores a set as a pair of tiles:

| Parameter | Type | Description |
|-----------|------|-------------|
| `nbits` | `unsigned` | Bits of each posit end, without its ubit |
| `es` | `unsigned` | Exponent bits of the `posit<nbits, es>` ends |

### Internal Structure

- **Lower tile** (`lb`) and **upper tile** (`ub`): each a `poxel<nbits + 1, es>`, a `posit<nbits, es>` with one trailing uncertainty bit (ubit).
- A tile with ubit 0 is a posit value; a tile with ubit 1 is the open gap from that posit to the next one.
- Total storage: 2 x (nbits + 1) bits.

So `valid<32, 2>` has two `posit<32, 2>` ends. Before #2001, `valid<n, es>` held two `poxel<n, es>`, whose ends were `posit<n-1, es>`; each valid is now one bit finer than before.

### The projective circle

Read as signed integers, the tile patterns go once around the projective circle, alternating exact values and open gaps:

```text
  (-inf, -maxpos)  -maxpos  ...  -minpos  (-minpos, 0)  0  (0, minpos)  minpos  ...  maxpos  (maxpos, inf)  inf
```

and from `inf`, the one point at infinity, back to `(-inf, -maxpos)`. A valid is the run of tiles from its lower tile, going up, to its upper tile. When the upper tile comes before the lower one, the run wraps through `inf`:

| valid | the set |
|-------|---------|
| `[1, 2]` | 1 <= x <= 2 |
| `(1, 2]` | 1 < x <= 2, an open lower end |
| `[2, -2]` | x >= 2 or x <= -2, and inf: \|x\| >= 2 |
| `[1, inf]` | x >= 1, and inf |
| `inf` | the point at infinity alone |

### Reserved encodings

A pair whose upper tile is the one just before its lower tile runs around the whole circle. There are many such pairs, so three of them are reserved, for the whole circle, the empty set and NaR. The whole real line is listed with them, but it is an ordinary run, one tile short of the circle:

| set | lower tile | upper tile | test |
|-----|------------|------------|------|
| the whole circle (all reals and inf) | inf | (maxpos, inf) | `isfull()`, `valid::full()` |
| the empty set | 0 | (-minpos, 0) | `isempty()`, `valid::empty()` |
| NaR | (-inf, -maxpos) | inf | `isnar()`, `valid::nar()` |
| the whole real line, without inf (an ordinary run) | (-inf, -maxpos) | (maxpos, inf) | `isentire()`, `valid::entire()` |

Every other whole-circle pair is normalized to the whole circle. The point at infinity, `valid::infinity()`, is an ordinary set, an exact tile: `isinf()` and `isexact()` are both true for it.

## How It Works

### Arithmetic

Every operation returns the **tightest valid around the exact set image** of its operands: every value `x op y` for `x` in the first operand and `y` in the second, rounded outward to the tiles that hold them. When that image would be disconnected, the result is the shorter of the two runs around it. The rules at infinity and zero are those of the projective reals, and every exceptional case is a set:

| expression | result |
|------------|--------|
| `x / 0`, for x not 0 | `inf` |
| `0 / 0`, `inf / inf`, `inf + inf`, `inf * 0` | the whole circle |
| `inf + x`, `inf * x` (x not 0), `inf / x` | `inf` |
| `x / inf` | 0 |
| `sqrt` of a negative set | the empty set |
| `sqrt(inf)` | `inf` |
| anything with the empty set | the empty set |

So `1 / [-1, 1]` is `[1, -1]`, `1 / [0, 1]` is `[1, inf]`, `1 / [2, -2]` is `[-1/2, 1/2]` and `[1, 2] / [-1, 1]` is `[1, -1]` again. Exact operands keep exact results where they are attainable: `valid(2) + valid(3)` is the point 5. An inexact result is the open tile that holds it: `valid(1) / valid(3)` is one open gap of the lattice.

The open tiles at the ends of the line, `(maxpos, inf)` and `(-inf, -maxpos)`, hold finite values only. A sum of them is the real line, `(maxpos, inf) + (-inf, -maxpos)`, not the whole circle, and their quotient is `(0, inf)`.

NaR is not produced by arithmetic on sets. It comes only from an input that is not a number, a NaN or a posit or poxel NaR, and every operation with it returns NaR.

### Set operations

- `intersect(a, b)` is the tightest valid around the common tiles. Two runs can share two pieces (`[1, -1]` and `[-1, 1]` share both ends), in which case it is the shorter run around both. Disjoint sets give the empty set, and a NaR operand gives NaR, in either order (#2360).
- `hull(a, b)` is the tightest valid around both. An empty operand is ignored, and a NaR operand gives NaR, as in the arithmetic operators (#2360). The lattice is denser near 0 than near infinity, so `hull(4, -4)` is `[4, -4]` through infinity, while `hull(1/4, -1/4)` is `[-1/4, 1/4]`.
- `contains(v)` is exact for every arithmetic type: the tile that holds `v` must be in the run. An infinity is a member of a set that holds `inf`; a NaN never is. `contains_zero()` and `contains_infinity()` test those two tiles.
- `tiles()` counts the tiles of the set: 0 for the empty set and NaR, 2^(nbits+1) for the whole circle.
- `-v` mirrors the run; the reserved encodings stay what they are.
- `square(v)` is `{x^2 : x in v}`, never negative; `cos` of a set that holds `inf` is `[-1, 1]`.

### Comparisons

The orderings are the certain ones. `x < y` holds when every member of `x` is below every member of `y`, and `x <= y` when every member is at or below, `sup(x) <= inf(y)`, with open ends respected. So `valid(1) <= [1, 2]` and `[1, 2] <= [2, 3]` hold, but `[1, 2] <= [1, 2]` does not: an interval of nonzero width is not certainly at or below itself, and `x <= y` is not `x < y || x == y`. NaR, the empty set, a set that holds `inf`, and an unbounded end that matters are unordered. `==` compares the encodings.

`sign()` reports positive or negative only when the whole set lies on one side of zero and does not hold `inf`.

### Bounds and conversions

`lower<Real>()` and `upper<Real>()` round outward into `Real`, so `lower<float>()` is at or below the set and `upper<float>()` at or above it. An integral `Real` gets the floor and the ceiling, and an unbounded end the type's extreme (`INT_MAX` for `int`, `inf` for `double`). The point at infinity reads as `-inf` at the lower end of a set and `+inf` at its upper end, so `[1, inf]` is 1 to `+inf`. A set that passes through infinity has both ends unbounded. NaR and the empty set give a quiet NaN.

`to_interval<Real>(v)` gives the ordered `interval<Real>` with those bounds. A set that wraps through infinity has no ordered equivalent, so it becomes the whole line `(-inf, inf)`, which still encloses it. NaR and the empty set become the NaN interval, which is `interval`'s empty set. `Real` must therefore have a quiet NaN: `to_interval<int>` does not compile.

### Construction

| construction | the set |
|--------------|---------|
| `valid<n, es>(v)` | the tile that holds `v`; `inf` for an infinity, NaR for a NaN |
| `valid<n, es>(lo, hi)` | the run from the tile of `lo` to the tile of `hi`; `lo > hi` wraps through `inf` |
| `valid(posit lo, posit hi, loOpen, hiOpen)` | the same with posit ends, either end excluded on request |
| `valid(poxel lo, poxel hi)` | the run between two tiles; a NaR tile gives NaR |
| `valid::from_keys(lo, hi)` | the run between two tile keys |

Two reversed ends in one tile go all the way around: `valid(0.101, 0.1)` is the whole circle when 0.1 and 0.101 share a tile. So does `valid(-inf, inf)`. Excluding the only point of a set leaves the empty set: `valid(posit(1), posit(1), true, false)` is empty.

A valid is trivially constructible, like `posit` and `cfloat`: `valid<32, 2> v;` holds no value until it is assigned, while `valid<32, 2>{}` and `valid<32, 2>(0)` are exact zero. `std::numeric_limits<valid>::round_style` is `round_indeterminate`, since every operation rounds its ends outward rather than to nearest, and `has_infinity` is true: `infinity()` is the point at infinity.

### Printing

A valid of one tile prints as that tile. A run prints as its two tiles with brackets for the open and closed ends; a run that wraps prints with the upper end below the lower one, `[2, -2]`. The point at infinity prints as `inf`, and the reserved encodings as `[full]`, `[empty]` and `[nar]`.

## Design decisions

The design questions of [#2001](https://github.com/stillwater-sc/universal/issues/2001), answered by the user on 2026-12-28:

- **Tile semantics at the upper end:** the bounds end at the tile. An open upper tile `(q, next(q))` ends just below `next(q)`, as the poxel model assumes.
- **Canonical encodings:** the empty set, the whole circle and NaR have the reserved encodings in the table above, and every other whole-circle pattern normalizes to the whole circle.
- **Size convention:** `valid<n, es>` is two n-bit posits and two ubits, that is two `poxel<n+1, es>`.
- **Arithmetic:** the result is the tightest valid around the exact set image. A disconnected image is enclosed by the shorter run. There is no "too wide" threshold.
- **NaR:** valid arithmetic has no NaR of its own: every exceptional case is a set. NaR only marks an input that is not a number, and it propagates.
- **Conversion to `interval<>`:** a set that wraps through infinity becomes the whole line.
- **Authoritative definition:** there is no later source than Posits4, section 3.6.

## How to Use It

The tutorial [What a valid can prove](../tutorials/what-a-valid-can-prove.md) runs nine classic computations in double and in valid, and reads what each enclosure says about the accuracy of the answer.

### Include

```cpp
#include <universal/number/valid/valid.hpp>
using namespace sw::universal;
```

### Verified Computation

```cpp
valid<32, 2> a(1.0);    // [1.0, 1.0] - exact
valid<32, 2> b(3.0);    // [3.0, 3.0] - exact
valid<32, 2> c = a / b; // the open tile that holds 1/3

std::cout << "1/3 is contained in " << c << std::endl;
std::cout << "Bounds: " << c.lower<double>() << ", " << c.upper<double>() << std::endl;
```

### Division through zero

```cpp
using V = valid<16, 1>;
V r = V(1) / V(-1.0, 1.0);   // [1, -1]: |x| >= 1 and inf
r.contains(1e6);             // true
r.contains(0.5);             // false
(V(1) / V(0)).isinf();       // true: 1/0 is the point at infinity
sqrt(V(-4)).isempty();       // true
```

`to_valid(poxel)` turns one `poxel<n+1, es>` into a `valid<n, es>`. Use `add_valid`, `sub_valid`, `mul_valid`, and `div_valid` to perform enclosing arithmetic on two poxels. Ordinary poxel operators retain their single-poxel sticky-flag behavior.

### Uncertainty Propagation

```cpp
// Measurement with known uncertainty
valid<32, 2> measurement(9.81, 9.83);  // gravity: 9.81-9.83 m/s^2
valid<32, 2> mass(1.0, 1.01);          // mass: 1.00-1.01 kg
valid<32, 2> force = mass * measurement;
// force is a guaranteed interval containing the true force
```

## Problems It Solves

| Problem | How valid Solves It |
|---------|-----------------------|
| No way to know accuracy of floating-point result | Interval width directly measures uncertainty |
| Need mathematical proof that result is correct | Guaranteed containment: true value always within bounds |
| Division by an interval that contains zero | The result is one set through infinity, not "everything" |
| Exceptional cases such as 0/0 and sqrt(-1) | They are sets (the whole circle, the empty set), not errors |
| Measurement uncertainty propagation | Input intervals propagate through all operations |
| Detecting ill-conditioned computations | Wide output interval = numerically unstable problem |
| Verifying that an iterative solver has converged | Interval width below threshold = convergence proven |
