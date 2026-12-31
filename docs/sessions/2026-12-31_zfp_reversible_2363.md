# Development Session: zfpblock Reversible Mode through ZFP's Lossless Pipeline

**Date:** 2026-12-31
**Status:** #2363 closed -- PR #2366 merged (c97808787)
**Focus:** replace reversible mode's lossy-pipeline-plus-raw-fallback with ZFP's reversible integer pipeline, so smooth fields compress losslessly.
**PRs merged:** #2366 (c97808787)

## Background

QA sweep #2357 found that reversible mode ran the lossy pipeline at full precision and stored raw
every block that pipeline did not reproduce bit for bit. It was exact, but smooth data almost never
compressed: 0 of 200 float 3D blocks came out below raw. PR #2364 documented this, and the
lossless pipeline was filed as #2363.

## The decisions

The user made both before the work started:

| question | decision | why |
|---|---|---|
| bit compatibility with LLNL zfp | follow ZFP's reversible algorithm, in Universal's own block format | compatibility would mean rewriting the shared bit-plane coder and changing every mode's bits; the lossy stream is not ZFP's either |
| blocks with inf or NaN | through the reversible pipeline | a bit reinterpretation is exact, so specials need no raw path; raw stays only as the fallback when coding does not make the block smaller |

## The pipeline (`zfp_codec.hpp`)

1. **To integers:** the block-float cast is used when it reproduces every bit pattern, as for
   low-precision or narrow-range data. Otherwise the bit patterns are taken as integers, with a
   negative pattern's magnitude bits flipped so they order like the values (`rev_monotone`).
2. **Lifting:** a Lorenzo (finite-difference) transform in wrapping unsigned arithmetic
   (`rev_fwd_lift` / `rev_inv_lift`), applied along x, y, z and undone in reverse order.
3. **Planes:** reorder, negabinary, and the bit planes from the top down to the lowest set bit.
   The plane count is stored in 5 bits (float) or 6 (double).
4. **Block code:** 2 bits: all zero, block-float, bit patterns, raw. Raw is used only when the
   coded block is not smaller than 2 + N*W bits.

Every step is a bijection, so every block round-trips bit for bit. Over about 54,000 random blocks
(every Dim, float and double, with inf, NaN payloads, -0 and subnormals) there were 0 mismatches.

## Results

Lossless ratio (uncompressed / compressed bits) on 16^3 samples:

| field | float | double | before |
|---|---|---|---|
| `sin(0.1x) cos(0.1y) cos(0.1z)` | 1.73 | 1.43 | every block raw |
| `1 + 0.1 sin cos cos` | 2.45 | 1.69 | every block raw |
| `300 + 5 sin(0.05x + 0.03y) + 0.01z` | 2.77 | 5.09 | every block raw |
| `exp(-0.01 r^2)` | 1.70 | 1.35 | every block raw |

`{0.1f, 0.2f, 0.3f, 0.4f}` takes 102 bits, was 111.

**The sweep's own example still does not compress.** `sin(0.1 i + t)` along a 3D block's linear
index is a 1D signal folded into 3D: it steps 1.6 rad along z and changes sign inside nearly every
block. That is not smooth in 3D, so the tests use real 3D fields and the docs explain the
difference. Uniform random floats stay within a few bits of raw.

## Tests

Each new test fails on main or on a mutation of the new code:

| test | checks | caught |
|---|---|---|
| `VerifyReversibleSteps` | lifting exhaustive on [-8,7]^4 and random with wraparound; `rev_monotone` an involution that orders finite values | wrong inverse order (165280 failures); no flip (about 25000) |
| `VerifyReversibleCompresses` | the four fields: every block below raw, bit-exact, above a ratio floor | main (3 of 4 fields); plane count one short (4 of 4) |
| `VerifyReversibleSpecials` | a smooth block with a NaN payload and -inf compresses and comes back | main (stored raw) |
| `api/constexpr.cpp` | a reversible round trip at compile time | -- |

Local runs: the zfpblock suite passed 16 of 16 with gcc and clang. The modes test was clean under
UBSan, ASan and float-cast-overflow. The local CodeRabbit review and the GitHub review had no
findings.

## Lessons

- **A specials test needs room to compress.** A 1D float block with a NaN and an inf has only two
  ordinary values left, so it cannot come out below raw. The specials test uses 2D float and 3D double.
- **-0 next to positive values lands on the raw fallback.** As a monotone pattern, -0 sits just
  below +0, but on the bit-pattern path it is 2^30 away from 0.1f. The first constexpr test
  asserted that `{-0, 0.1f, 0.2f, 0.3f}` compresses, and failed: that block is exact but takes
  130 bits. The test now expects it to be stored raw.
- **A clean CodeRabbit review posts no review object**, so the merge hook blocked the merge and the
  user merged #2366 by hand.

## Still open

- #2342: open until the MSVC floor-division miscompile is reported to Microsoft.
