# Development Session: unum2 numeric_limits, and the ubox Trace as an Experiment

**Date:** 2026-12-04 to 2026-12-05
**Status:** Complete -- 2 PRs merged, #2075 closed, a new Experiments section on the docs site
**Focus:** Give unum2 a `std::numeric_limits` specialization, and publish the uncertainty box trace of
the quadratic formula as a documented experiment.
**Issues closed:** #2075
**PRs merged:** #2160, #2162 (and the wrap-up of the previous session, #2159)

## Session Overview

Two pieces of work followed the logarithmic sweeps of the previous session:

| work | issue | PR | merge |
|---|---|---|---|
| unum2 `std::numeric_limits` | #2075 | #2160 | 07a8f7a3 |
| the ubox trace as an experiment on the docs site | (#196, #1690) | #2162 | a01a66c5 |

#2160 went through a local CodeRabbit review before its push and a clean GitHub review of its head
commit. #2162 is documentation and carried `@coderabbitai ignore`. The user admin-merged both.

## Key Decisions

- **unum2 follows the sorn convention (#1986).** A unum2 is a SORN over a lattice of exacts, so its
  limits are the lattice's analogues of the IEEE quantities, as sorn's are.
- **The ubox trace is an experiment, not a tutorial footnote (user).** The tutorial "A real with an
  uncertainty bit" stays the introduction to the ubox idea. The trace gets its own write-up, with
  why, what, how and history, in a new Experiments section.

## Implementation Details

### #2075 unum2 numeric_limits (#2160)

`include/sw/universal/number/unum2/numeric_limits.hpp`, included from `core.hpp`:
- `min()`, `max()` and `lowest()` are 1/e_k, e_k and -e_k, all exact lattice points.
- `epsilon()` is the SORN holding e_2 - 1, the gap from 1 to the next exact. It is `infinity()` for
  `lattice<1>`, which has nothing finite above 1. `round_error()` holds half the gap.
- `quiet_NaN()` and `signaling_NaN()` are the empty SORN, and `infinity()` is the projective infinity.
- `digits` is the largest d with e_2 - 1 <= 2^(1-d). `max_digits10` is floor(log10(e_k)) + 2: enough
  digits to tell every two exacts apart.
- The exponents come from 1/e_k and e_k. `round_style` is `round_indeterminate`, because a
  conversion encloses a value instead of rounding it.
- The functions are not `constexpr`, because the lattice is a function-local static.

The issue asked for a test on a lattice without 1. The lattice constructor requires 1 as the first
exact, so such a lattice cannot exist, and `lattice<1>` covers the closest case. The new test
`static/tapered/unum2/numeric_limits.cpp` checks every member on six lattices, among them the
non-uniform `lattice<1,2,100,101>`.

The local CodeRabbit review caught `max_digits10` taken from the gap near 1, which is too small for a
non-uniform lattice: 2 digits cannot tell 100 from 101. It now comes from the largest exact.

### The ubox trace experiment (#2162)

`applications/precision/ubit/ubox_trace.cpp` (#196, PR #1691; valid joined in #1997) writes a
self-contained HTML page that draws the uncertainty box of every step of the quadratic formula. The
page had never been published. A copy sat untracked in the repository root since 2026-11-16, when a
sweep during PR #2114 ran every unum-related program from there.

- **The write-up**, `docs/experiments/ubox-trace-quadratic.md`:
  - why tracing enclosures locates the step that loses accuracy;
  - what is traced: two forms of r1, three number systems at 16 and 32 bits, exact operands and
    operands within one tile;
  - how: the results, with two charts; the assertions the program checks; running it; tracing
    another computation with `ubox_trace.hpp`;
  - history: from *The End of Error* and #196 (2020) to #1997, with next steps.
- **The result:** at 32 bits, the box of `-b + sqrt(d)` jumps from 1 tile to 2047 in areal and
  4095 in poxel. r1 as written ends 1365 tiles wide, and the rearranged form 3 tiles wide.
- **The site:**
  - a new Experiments section: landing page, sidebar group and file map;
  - `sync-content.mjs` copies `docs/demos/` to `/universal/demos/` and rewrites `demos/` links;
  - the charts are screenshots of the page, in `docs/img/experiments/`.
- **The ubit README** says how and when to regenerate the page, the charts and the numbers.

## Lessons

- **Generated artifacts need a home.** A program that writes to its working directory leaves its
  output wherever a sweep runs it. The ubox page waited three weeks as an untracked file because
  nothing published it.
- **Check executable names against `compile_all`.** It prefixes targets with the folder name, so the
  target is `ubit_ubox_trace`, not `ubox_trace`. The first README note had the wrong name.
- **`gh pr edit` can fail on the classic-projects deprecation.** The REST call
  `gh api -X PATCH repos/<repo>/pulls/<n>` edits the title and body instead.

## Next Steps

- **unum Type I in the trace:** #1689 gave `ubound` outward rounding and `sqrt`, so it is the natural
  next series.
- **More experiments:** the recorder works with any enclosure type and any sequence of steps.
  Algorithms with a known stable rewrite and iterations are candidates.
