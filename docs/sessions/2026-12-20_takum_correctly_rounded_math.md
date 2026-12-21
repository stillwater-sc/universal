# Development Session: takum and takum_log exp, log and pow Correctly Rounded (issues #2280, #2286)

**Date:** 2026-12-20
**Status:** Complete (PR #2287 merged as c7dd4ec0; #2280 closed; takum_log moved to #2286)
**Focus:** takum evaluated its exp, log and pow families in double and converted the result.
`takum<64,3>` carries 60 bits near 1, 7 more than a double, and the width-class benchmark
(#2277) measured its `exp` at 64 ULPs and its `log` at 1.5e60 ULPs.
**PRs merged:** #2287 (c7dd4ec0); docs #2285 (d5518496), the width-class write-up's digits prose

## Decisions (user)

- **The engine:** double first, then efloat: the efloat engine of the posit math library
  (#1855), with Ziv's test on the takum side, for the takums whose precision exceeds a double's.
- **The narrow widths:** a Ziv test on the double result as well. The first plan kept the plain
  double path through `takum<48,3>`, on the strength of the benchmark, which tests only sqrt, exp
  and log. A correct-rounding check over all nine functions found `takum<48,3>` `log2` off in 2
  of 400 samples and `takum<49,3>` `pow` in 1, so the double result is now accepted only when an
  interval of 2 x 4 + 1 double ulps around it rounds to one takum.
- **takum_log** is a separate issue (#2286): its values e^(l/2) are not dyadic, and it rounds in
  the log domain, so it needs a log-domain engine.

## What was built

- `include/sw/universal/number/takum/math/efloat_engine.hpp`:
  - the exact takum to efloat conversion;
  - the efloat to takum rounding, through the wide encoder the arithmetic uses (`assign_wide`);
  - the efloat Ziv loop (W from p + 30 bits, doubling);
  - the checked libm fast path, wherever a double holds the argument (`takum<57,3>` and
    narrower).
- **The takum overloads** of exp, exp2, exp10, expm1, log, log2, log10, log1p and pow go through
  it. The wide-range paths (#1626) still go first.
- `static/tapered/takum/math/correctly_rounded.cpp` checks that no neighbour of each result is
  closer to a 600-bit efloat reference. It covers `takum<16,3>` to `takum<64,3>`, the arguments
  next to 1 and 0, and the saturation, zeros and poles at every width.

## Checks

- **Mutations:**
  - the old double path fails 527 cases;
  - accepting libm's result unchecked fails 11 (`takum<48,3>` and `takum<56,3>`).
- **Platforms:** gcc and clang pass all 29 takum and takum_log tests, and CI's 11 platforms
  passed.
- **The width-class benchmark, retaken on main:**
  - only `takum<64>` `exp` and `log` changed in accuracy: now 0.50 ULP, 100% correctly rounded,
    17.8 digits against the posit's 17.5;
  - `takum<64>` runs at about half the posit's rate;
  - the narrow takums pay 1.2 to 2x for the checking conversion.
- **Reviews:**
  - local CodeRabbit: clean;
  - GitHub CodeRabbit: two nitpicks, both fixed, namely the saturation checks now run at the
    fast-path widths too, and the efloat limb comment was corrected (its parameter counts 32-bit
    words).

## Issues filed

- **#2286:** takum_log exp, log and pow through double. It needs a log-domain engine and an exact
  log-domain reference.

## takum_log in the log domain (issue #2286, PR #2290)

takum_log stores |v| = sqrt(e)^l, and rounds a value to the encoding whose l is nearest
L = 2 ln|v|. Its exp, log and pow families went through double. takum_log<64,3> carries 59 fraction
bits in l, 6 more than a double, and even narrower widths rounded the double result blind.

- **Engine** (`takum/math/takum_log_engine.hpp`): each function computes the result's log value L
  and rounds it once.
  - Where every l is exact in a double (takum_log<48,3> and narrower), libm computes L first. It is
    accepted when L +- 2^-44 max(1, |L|) encode alike.
  - Otherwise efloat computes L from the exact l, at 30 bits past the fraction, doubling.
  - The codec does the one rounding: `encode_rounded` for a double L, `encode_fraction` with 63
    bits and a sticky bit for an efloat L.
- **Per function:**
  - exp's L is 2v, and exp2 and exp10 scale that by ln2 and ln10;
  - log's value l/2 is exact;
  - log1p uses -expm1(l/2) next to -1, where 1 + v cancels;
  - `pow(x, double)` is exact (y l) and rounds once;
  - `pow(negative, takum_log y)` is NaR unless y is +-1, the only nonzero integer takum_log values.
- **Test** (`static/tapered/takum_log/math/correctly_rounded.cpp`): no neighbour of a result has an
  l closer to a 600-bit efloat reference, and exact midpoints round to even. It covers 16 to 64 bits,
  arguments next to 1, 0 and -1, and the special cases.
- **Checks:**
  - main's code fails the test 598 times, at takum_log<56,3> and <64,3>;
  - rounding every tie up fails it 155 times;
  - all 30 takum and takum_log tests pass under gcc and clang;
  - local and GitHub CodeRabbit reviews were clean, after one local finding (the tie check) was fixed.
- **Found on the way:**
  - My first tie check, `!(d - noise < dn)`, could never fire; only the mutation run showed it.
  - A shortcut that saturated a far out-of-range double L broke log next to 1 at 64 bits. There l
    rounds to 0 in a double and its log becomes -inf, so the shortcut now runs only where l is exact
    in a double.
  - Encoding the double L through a 63-bit split cost 25 ns; `encode_rounded` costs 5 ns. Keeping
    the efloat retry loop out of line also stopped its temporaries from slowing every fast-path call.
- **Cost** (width benchmark, takum_log<8> to <32>, still 100% correctly rounded):
  - log is unchanged, at 2.8e7 evaluations per second;
  - exp drops from 6.8e7 to 2.9e7. The fast path encodes L twice, once at each end of its error
    margin. A direct distance-to-boundary test would save one encode, but it needs codec internals.
  - At 40 to 48 bits the double has few bits to spare past p, so most calls take efloat.

## Still open

- #2281 (bposit<64> slowdown) and #2282 (width classes phase 2), both in Backlog.
- #2282 can now take takum_log past 32 bits in the width benchmark, once its reference no longer
  goes through double.
