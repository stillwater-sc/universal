# Development Session: The MSVC Floor-Division Miscompile behind bposit encode (issue #2342)

**Date:** 2026-12-29
**Status:** cause found, an MSVC optimizer bug -- PR #2355 merged (5bf40cc06); the report to Microsoft is pending
**Focus:** find why MSVC gave `bposit::encode` a regime one step low at exact negative multiples of 2^es, which PR #2339 had only worked around.
**PRs merged:** #2355 (5bf40cc06)

## How it was found

No MSVC on the development machine, so the draft PR carried a temporary workflow (`.github/workflows/msvc-probe-2342.yml`, removed before the merge) on `windows-latest`. It built a probe with CI's Release flags and in Debug, against two trees:

- **a2d996957:** PR #2339's last commit before the workaround, whose MSVC job had failed. The parent of the squash, b27f4fabb^, has no `wide_range.cpp`; the commit was fetched from `pull/2339/head`.
- **the branch:** main's headers, plus the change under test.

Two runs, on MSVC 19.52.37032 (VS 2026, image windows-2025-vs2026):

| what | Release (/O2 ...) | Debug (/Od) |
|---|---|---|
| bposit `encode` sweep, old tree, six configurations | regime one low at every exact negative multiple | correct |
| the old `wide_range` test | fails with #2342's five values | passes |
| standalone floor division, inlined, constant 2^es | wrong for es >= 2, both trees | correct |
| the same `noinline`, `/` only, or with a runtime divisor | correct | correct |
| poxel's old `encode` (same form) | correct in the probe's context | correct |

The standalone check fails against main's headers too, because it does not use them. The compiler bug is still present; bposit is correct on main only because of the shift and mask.

## The minimal repro

| flags | result |
|---|---|
| `/O2`, `/Ox`, `/O2 /Oi- /Ot` | 16 of 129 wrong: every exact negative multiple from -64 to -4, `q` one low, `r` = 0 |
| `/Od`, `/O1`, `/O2 /Ob0`, `/O2 /Ob1` | correct |
| one `x` from the command line, no loop, `/O2` | correct |
| `/std:c++14`, `c++17`, `c++20` at `/O2` | wrong in all three |

gcc and clang compile it correctly at every level. The remainder is computed right, and the fixup's `--q` runs anyway: the inlined loop body appears to test the sign of `x` where the source tests the sign of `r`.

```cpp
// repro.cpp: minimal candidate repro of the MSVC floor-division miscompile (#2342; temporary)
//
// q = x / 4, r = x % 4, then the floor fixup if r < 0. For x = -8 the quotient is -2 and the
// remainder 0, so the fixup must not run. Build with cl /O2 and compare with /Od.
//   VARIANT 1: a function template, inlined into a loop over x
//   VARIANT 2: the same with the literal 4, no template
//   VARIANT 3: one x from the command line, no loop
#include <cstdio>
#include <cstdlib>

#ifndef VARIANT
#define VARIANT 1
#endif

volatile int vsink = 0;

template<int es>
void floordiv_t(int x, int& q, int& r) {
	constexpr int d = 1 << es;
	q = x / d;
	r = x % d;
	if (r < 0) { r += d; --q; }
}

void floordiv_4(int x, int& q, int& r) {
	q = x / 4;
	r = x % 4;
	if (r < 0) { r += 4; --q; }
}

int main(int argc, char** argv) {
	int bad = 0;
#if VARIANT == 3
	const int x = (argc > 1) ? std::atoi(argv[1]) : -8;
	int q = 0, r = 0;
	floordiv_4(x, q, r);
	std::printf("x = %d: q = %d, r = %d (want %d, %d)\n", x, q, r, x >> 2, x & 3);
	bad = (q != (x >> 2) || r != (x & 3));
#else
	(void)argc; (void)argv;
	for (int i = -64; i <= 64; ++i) {
		vsink = i;
		const int x = vsink;
		int q = 0, r = 0;
#if VARIANT == 1
		floordiv_t<2>(x, q, r);
#else
		floordiv_4(x, q, r);
#endif
		if (q != (x >> 2) || r != (x & 3)) {
			if (bad++ < 4) std::printf("x = %d: q = %d, r = %d (want %d, %d)\n", x, q, r, x >> 2, x & 3);
		}
	}
#endif
	std::printf("variant %d: %d wrong\n", VARIANT, bad);
	return 0;
}
```

Build with `cl /nologo /std:c++20 /EHsc /O2 /DVARIANT=2 repro.cpp` and run it. Expected: `variant 2: 0 wrong`. MSVC 19.52.37032 prints `x = -64: q = -17, r = 0 (want -16, 0)` and three more lines, then `variant 2: 16 wrong`.

## What changed

- `poxel_impl.hpp`: `encode` floors with `scale >> es` and `scale & (2^es - 1)`, defined for a negative scale in C++20. MSVC compiled the old form correctly in the probe, but whether it does depends on its inlining.
- `bposit_impl.hpp`: the comment on the shift and mask names the cause.
- `bpst_conversion`: `VerifyEncodeScales` encodes 2^s, and a sampled 62-bit significand with the sticky bit, at every multiple of 2^es and its two neighbours on each side, for es = 0, 1, 2, 5, 6, 8 and 20. The scale goes through a volatile. It ran and passed on MSVC in the full tier.
- `pxl_conversion`: 2^s at every scale of poxel<17,2>, <33,3> and <33,5>, against the exact tile of its posit. MSVC's lite build does not compile the poxel tests.
- An `encode` mutated to run the fixup at a zero remainder fails all eight bposit and all three poxel configurations.

## Lessons

- **A temporary workflow on the PR branch reaches a compiler the machine lacks.** A `pull_request` trigger with a `paths` filter runs it from the branch alone, with no change to main. It must be removed before the merge.
- **`git worktree add` of a PR's intermediate commit** needs `git fetch origin pull/<n>/head` first: a squash merge keeps only the final tree.
- **A probe that checks a round trip needs the type's own exceptions**: 2^minscale encodes to minpos, and a rounded significand can carry into the next binade. Both looked like failures at first.

## Open

- **Report to Microsoft** (Developer Community, needs the user's account): the repro above, cl 19.52.37032 x64, /O2. Then #2342 can be closed.
