# Development Session: valid on the Projective Circle (issue #2001)

**Date:** 2026-12-28
**Status:** #2001 closed -- PR #2344 merged (4ec362cdc); #2348 closed -- PR #2349 merged (10fc1391e); #2345 filed
**Focus:** finish Gustafson's valid (Posits4, section 3.6) on the poxel tile ring: wrap-around
through +-inf, the empty set and the whole circle as sets, and the size convention.
**PRs merged:** #2344 (4ec362cdc), #2349 (10fc1391e)

## Decisions

The design questions of #2001 were answered by the user in an issue comment, and the remaining
choices in a follow-up the same day. They are recorded in `docs/number-systems/valid.md`:

| question | decision |
|---|---|
| tile semantics at the upper end | the bounds end at the tile, as poxel assumes |
| size convention | `valid<n, es>` is two n-bit posits and two ubits: two `poxel<n + 1, es>` |
| arithmetic | the tightest valid around the exact set image; a disconnected image gets the shorter run |
| exceptional cases | every one is a set; NaR only marks an input that is not a number, and propagates |
| canonical encodings | whole circle `[inf, (maxpos, inf)]`, empty `[0, (-minpos, 0)]`, NaR `[(-inf, -maxpos), inf]`; every other whole-circle pattern normalizes to the whole circle |
| conversion to `interval<>` | a wrapped set is the whole line `(-inf, inf)`; NaR and empty are the NaN interval |
| authoritative source | none later than Posits4, section 3.6 |
| the ubox trace experiment | retaken in the same PR |

## What was done

- **The model.** A valid is the run of tiles from its lower tile up to its upper tile on the
  ring of poxel keys, where the key after `(maxpos, inf)` is the point at +-inf and the one
  after that is `(-inf, -maxpos)`. Reversed bounds wrap: `[2, -2]` is |x| >= 2 and inf. They
  were NaR.
- **Arithmetic.** Each operand is split into its real spans and the point at inf, and each span
  by sign. Monotone point operations on the poxel ends give each piece, and the result is the
  circle minus the widest gap between the pieces. So `1 / [-1, 1]` is `[1, -1]`, `1/0` is inf,
  `0/0` the whole circle, and `sqrt` of a negative the empty set.
- **Size.** `valid<n, es>` now holds two `poxel<n + 1, es>`, one bit finer than before. The
  existing tests moved each `valid<n>` to `valid<n - 1>` so that they keep their lattices, and
  their checks of the old model now state the new one.
- **New API.** `to_interval<Real>()`, `tiles()`, the reserved encodings with their factories,
  `contains_infinity()`, and `numeric_limits::has_infinity`.
- **The exact reference.** `static/tapered/valid/arithmetic/projective.cpp` forms the exact set
  image of every pair of runs of valid<4,0> from rational arithmetic on the tiles. Against it
  the test checks `+ - * /`, intersect, hull and negation: sampled for valid<4,1> and valid<5,0>
  at level 1, and exhaustively at levels 2 and 3. Eight mutations of the ring arithmetic each fail
  it: widest gap, x/0, the inf split, strict ends, intersection pieces, full normalization,
  inf*0 and division toward 0.
- **The ubox trace experiment.** valid<16,2> and valid<32,2> no longer coincide with the poxel
  of their width. At 16 bits, r1 as written is (-0.041687, 0.0208435), half as wide as poxel's
  box but still around 0. At 32 bits, r1 rearranged is a single open tile. The demo page, both
  figures and the write-up are regenerated. The identity check now pairs valid<15,2> with
  poxel<16,2> and valid<31,2> with poxel<32,2>.

## Review findings

The local CodeRabbit review and the GitHub one found six defects, all fixed with a test that fails
without its fix:

- `valid(lower, upper)` compared an integer bound and a float bound through long double, which
  is double on MSVC: a reversed pair in one tile became that tile. It is exact now.
- `ubox_trace` used a type's own `tiles()` only when it returned a native integer. A wide valid
  returns `integer<>`, so its empty set recorded the largest count.
- A posit or poxel NaR has the key of the point at +-inf, so `contains()` reported it a member
  of any set holding inf.
- `to_interval<int>` turned NaR and the empty set into `[0, 0]`; it now requires a quiet NaN.
- The projective test compared the full circle's tile count with itself.
- `valid.md` said four whole-circle encodings are reserved; three are.

## CI

UBSan (2/2) failed once: `bpst_correct_rounding`, which this PR does not touch, reached the
600 s timeout at `-j 4`. It took 301 s and 314 s earlier the same day, 489 s on this PR's first
push, and 355 s alone in the rerun step. The rerun passed. This is #2345, which also notes that
the "Rerun failed tests" step cannot turn the job green.

A CMake gotcha: passing a different `CMAKE_CXX_COMPILER` to an existing build directory wipes
its cache and silently drops the `-D` options given with it.

## Follow-up: a showcase for the community (#2348)

No existing test told the accuracy story in a form that could be shared: `tutorial.cpp` checks six traps but prints only failures, and `projective.cpp` is exhaustive but not readable. PR #2349 adds `static/tapered/valid/api/showcase.cpp` (target `valid_showcase`) and the tutorial `docs/tutorials/what-a-valid-can-prove.md`, which is published on the docs site and linked from the valid page.

The showcase runs nine computations in double and in valid. For each it prints the box, the digits it knows, its sign and its width in tiles:

| computation | double | valid |
|---|---|---|
| Rump's polynomial | -1.18e21 | sign undecided at 64 and 128 bits, negative in 3 tiles at 160 bits |
| Muller-Kahan | converges to 100 | holds the exact iterate, excludes double's at n = 15, whole circle by n = 20 |
| quadratic, as written and rearranged | float loses 3 digits | the rearranged form is narrower at 16, 32 and 64 bits |
| (1e16 + 1) - 1e16 | 0 | proven positive |
| near-singular determinant | wrong 5th digit | excluded at 64 bits; 32 bits cannot tell singular |
| Griewank | -5e-20, the wrong sign | proven positive |
| 1 / (1 / [-1, 1]) | interval<double> gives the whole line | gives back [-1, 1] |
| x * x against square(x) | | [-2, 4] against [0, 4] |
| BBP remainder after 15 terms | pi - sum is 0 | 16 bits bound the infinite remainder, positive |

Every printed claim is asserted, so the showcase is a regression test, and three mutations of the arithmetic each fail it. Two CI lessons from the PR:

- **The double side rounds each operation through a volatile store.** GCC contracts `a * b + c` into a fused multiply-add by default, and clang does on ARM. That changes double's answers, and Griewank's wrong sign would become right. With the store, the output is identical with gcc, clang and `-ffp-contract=fast`.
- **long double is double on macOS ARM64 and MSVC.** A claim measured in long double ("19 digits", `contains(long double)` on a 64-bit box) failed there. The claims now use tiles, or check only where long double resolves the box. Compiling a copy with every `long double` replaced by `double` reproduces the platform locally.

CodeRabbit asked for direct includes, and for the BBP tail that #2348 listed but the first version left out.

## Open

- #2345: `bpst_correct_rounding` under UBSan -- closed by PR #2351 (2026-12-29).
- #2342: the MSVC bposit encode miscompile, from the #2334 sweep.
