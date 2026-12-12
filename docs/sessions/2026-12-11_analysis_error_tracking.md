# Development Session: Analysis and Error-Tracking Utilities (QA sweep #2201, tracking issue #2203)

**Date:** 2026-12-11
**Status:** Complete -- 8 PRs merged; #2203 left open for the user to close
**Focus:** Resolve #2203, the area-14 utility findings of QA sweep #2201, split into seven PRs so
that each carries one subsystem through CI and CodeRabbit on its own.
**PRs merged:** #2214, #2215, #2216, #2217, #2218, #2219, #2220, #2221

## Session Overview

| part | subsystem | PR | merge |
|---|---|---|---|
| A | native long double fields, parameters and renderers; one scale() convention | #2214 | 505ead10 |
| B | distill rounding of subnormal components; exact decimal exponent range | #2215 | eb8f84d5 (two commits) |
| C | error_tracking_traits and TrackedShadow: areal is not an interval; shadow selection and conversions | #2216 | 4c32d17e (eight commits) |
| D1 | range_analyzer, TypeAdvisor, PrecisionConfigGenerator, precision_profile | #2217 | 6914dca8 (six commits) |
| D2 | PGOOptimizer, ParetoExplorer, AlgorithmProfiler, Autotuner | #2218 | 1f5c148b |
| E | TrackedBounded and TrackedExact | #2219 | 4f8a0694 |
| F | TrackedAreal, TrackedInterval, TrackedLNS, TrackedStatistical, ubox_trace | #2220 | c1e1476c |
| fix | the uncertain-zero check in test_tracked after C and F met on main | #2221 | 7b131f24 |

## What changed

- **native (A)**: long double fields, parameters and renderers on every format; `scale()` of 0,
  inf and NaN follows float and double; `to_base2_scientific` prints zero, subnormals, inf and
  NaN in their own forms.
- **utility digits (B)**: dd, qd and floatcascade parse decimal strings in double's subnormal
  range correctly rounded (2.4703282292062328e-324 was 0); the decimal exponent range is exact
  past INT_MAX.
- **error tracking traits (C)**: areal's ubit is a flag, not an enclosure (user decision, #1970),
  so `Tracked<areal>` is shadow-tracked and `TrackedAreal` is what `ErrorStrategy::Inherent`
  selects. The shadow type is chosen by significand width and is always wider than T; it keeps
  T's exponent range, subnormals and max-exponent values included. Conversions into the shadow are exact: integers through two 32-bit halves, cfloats
  without subnormals through a carrier cfloat that has them. A new `static/traits` area carries
  an api demo of the traits.
- **recommenders (D1)**: subnormal-aware cfloat suggestions; a recommendation covers the
  format's finite maximum (half reaches 65504, not 65535); unmet accuracy or energy requirements
  are reported, and the compute and input roles keep a 100x accuracy guard under a tight budget;
  relative spacing below double's range.
- **profilers (D2)**: Autotuner measures FP64 against a dd reference and forms relative and ulp
  errors in the reference type; a nonzero result against a zero reference has an infinite
  relative error; Pareto plots ignore infinite energies when scaling; sub-byte profiles count
  packed bytes.
- **TrackedBounded and TrackedExact (E)**: division recovers its exact residual on scaled
  operands and propagates errors with exponent scaling; nonzero errors below double's range are
  kept as denorm_min; long double uses fma except on MinGW, whose `fmal` is untrusted, where an
  exponent-scaled Dekker split is used; overflow is an infinite error, and `pow(x, -1)` is `1 / x`.
- **trackers and ubox_trace (F)**: zero values and zero-straddling intervals with an error have
  an infinite relative error; `interval<int>` directed rounding no longer collapses widths;
  `ubox_trace::all_series()` returns a `std::deque`, so earlier references stay valid.

## Key Decisions

- **Split #2203 into seven PRs** (user): one subsystem per PR, so a CodeRabbit finding or CI
  failure in one does not hold back the others.
- **areal's ubit is not an interval** (user, carried from the #2201 triage): `Tracked<areal>`
  defaults to the shadow tracker; the ubit is available through `ErrorStrategy::Inherent`.
- **Paid CodeRabbit reviews within the $2 budget**: the included allowance ran out repeatedly,
  so several heads were reviewed on demand.

## Lessons

- **Seven PRs that each pass can fail together.** #2216 made `Tracked<areal>` shadow-tracked;
  #2220, written before that, added a check against `Tracked<areal>` expecting `TrackedAreal`.
  Both PRs touched `tracked.hpp` and `test_tracked.cpp`, merged cleanly, and broke
  `test_tracked` on main. A PR that shares files with one merged ahead of it needs main merged in
  and its tests re-run before it merges; #2221 repairs the check.
- **A merge that does not squash drops the PR link from the release notes.** #2215, #2216 and
  #2217 merged as their individual commits, so their subjects carry no `(#NNN)`. Their
  `BEHAVIOUR-CHANGE` trailers still reach the release notes, one per commit.
- **An empty-bodied CodeRabbit review object is a thread reply, not a review.** The reliable
  sign of a review is the summary's `coveredCommitId` matching the head. Watchers missed several
  reviews and refusals; checking `coveredCommitId` and the unreplied findings directly found them.
- **`Install Clang` failures on the runner are not the change.** Two CI runs failed at that step
  in 28 s; rerunning only the failed job (after the run finished) passed.
- **Cross-compiled tests need the toolchain file's flags.** MinGW's `test_tracked_bounded`
  failed without `-mfma` and passed with `cmake/toolchains/x86_64-w64-mingw32.cmake`'s flags.

## Still open

- #2203 stays open for the user to close.
- #2212: the ci-cross Dockerfile comment, deferred to the next image bump.
