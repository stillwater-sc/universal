# Development Session: bpst_correct_rounding under the UBSan Timeout (issue #2345)

**Date:** 2026-12-29
**Status:** #2345 closed -- PR #2351 merged (9f1de1953)
**Focus:** bring `bpst_correct_rounding`'s sanitizer time back under the 600 s cap without dropping the inputs that set its form switches.
**PRs merged:** #2351 (9f1de1953)

## The problem

On PR #2344, which does not touch bposit, `bpst_correct_rounding` timed out at 600 s in UBSan (2/2). Earlier runs at `ctest -j 4` took 301-489 s, and it took 355 s alone in the "Rerun failed tests" step.

## Profile

Each level-1 check was timed under clang UBSan -O0, run alone on this machine (CI's runner is about 2.4x slower):

| check | before | after |
|---|---|---|
| `VerifyTrigNearPio2<bposit64>` | 45.0 s | 22.6 s |
| `VerifyTrigNearPio2<bposit32>` | 44.3 s | 22.3 s |
| `VerifyGammaHypotDefault<bposit64>` | 39.2 s | 31.0 s |
| the other 21 checks | 18.1 s | 17.9 s |
| **level 1** | **147 s** | **94 s (-36%)** |

- **Trig near k pi/2:** 99.9% of the time is the ereal oracle, not the library. ereal's `tan` is `sin(x) / cos(x)`, so the oracle computed sin and cos twice. It now forms tan from the sin and cos it already has. A scratch check compared all 672 values with `tan()`: identical as ereal values and after rounding. The inputs and expected values are unchanged.
- **tgamma, lgamma and hypot on the default engine:** the 40 random samples took 16 s, the arguments next to the lgamma zeros and the switches of form about 22 s, and pow, atan2 and hypot 1.5 s. The random samples drop to 20 at level 1, with a new level-2 run of 100. Every argument next to a zero or a switch of form stays at level 1.

## On CI

The PR's UBSan (2/2) job ran the test in 390 s at -j 4, and ASan in 80 s. The other slow tests in that job ran 25-35% faster than in the run that timed out, so the tests sharing the runner at -j 4 still make up much of this test's time on CI. One run cannot separate the two. The test now has about a third of the cap to spare. Trimming further would drop inputs: fewer large k in the trig check, or fewer neighbours of each lgamma zero.

## The "Rerun failed tests" step

The step has run `ctest --rerun-failed --output-on-failure` since the workflow's first version (#495), as in `cmake.yml`. It is diagnostic: it prints the failing tests' output. A pass there does not make the job pass, because the Test step has already failed. Its comment now says so. Making it absorb a flaky timeout would be a policy change, and none was made.

## Lessons

- **Profile the oracle, not only the library.** In a correct-rounding test, the reference can cost far more than the code under test. Here a redundant oracle call was half the time of the two slowest checks.
- **A sanitizer timing taken alone does not predict the -j 4 time.** The neighbours on the runner change it by more than the trim did.

## Open

- #2342: the MSVC bposit encode miscompile -- cause found the same day, PR #2355 (see 2026-12-29_msvc_floor_division_2342.md).
