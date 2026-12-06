# Math library accuracy and throughput across number systems: sqrt, exp and log

This experiment measures one function, on every number system Universal has, on one pair of
axes: how fast it runs and how many of its digits are correct. `sqrt`, `exp` and `log` are
evaluated in 56 types: the natives, five fixed-point formats, the IEEE-754 `cfloat`s up to 256
bits, standard posits up to 256 bits, linear and logarithmic takums, five logarithmic number
systems, `efloat` up to 2048 bits, double-double and quad-double and their cascades, `ereal`,
the IEEE-754 decimals and the IBM hexadecimal formats.

Accuracy is reported in decimal digits, so an 8-bit posit, an IEEE double and a 2048-bit
`efloat` sit on one axis. Throughput is reported in evaluations per second. The result is a
picture of the whole design space: what each additional digit costs, which formats deliver the
precision they carry, and which do not.

![sqrt: accuracy against throughput](../img/experiments/mathlib-sqrt.png)

## Why

A number system is a contract about the values it can hold. Its math library decides how much
of that contract a computation actually gets. A 34-digit decimal format whose `exp` goes through
`double` is a 16-digit format for every computation that calls `exp`. A tapered format with
correctly rounded functions keeps every bit it has. That difference does not show in the
type's parameters or in its arithmetic tests. It shows only when the functions are measured.

Comparing number systems needs a common scale. Bits do not work: a posit's precision depends on
the magnitude, a decimal digit is not a bit, and an `lns` value has no fraction field at all.
Units in the last place do not work either: an ulp means something different in each format.
Decimal digits of relative accuracy, -log10(|y - y_ref| / |y_ref|), mean the same thing in
every format. That is the scale this experiment uses.

Throughput needs the same treatment. A wide format that is accurate but runs at a thousand
evaluations per second is a different engineering choice from one that runs at a million. Only
the two numbers together say what a format costs.

## What

### The measures

For each type and each function:

| column | meaning |
|---|---|
| evals/s | evaluations per second over the input set: the median of 5 repeats, each long enough to be timed reliably |
| worst | the fewest correct digits over the input set |
| median, mean | the median and mean correct digits |
| cap | the digits a result exact to the last bit scores, (precision + 1) * log10(2). A result exact to the reference scores the cap, so the cap bounds the scale |
| CR | the fraction of results that are correctly rounded: no neighbouring encoding is closer to the exact value. `-` where the type defines no correct rounding |

Special values are reported separately and are not timed or scored: what `sqrt(-1)`,
`exp(maxpos)`, `log(0)` and the NaN and infinity cases produce. A wrong special value is a
defect for the type's issue tracker, not a benchmark number.

### The types

The parameters follow the decisions recorded on #2164:

| family | types | parameters |
|---|---|---|
| native | `float`, `double`, `long double` | the platform's libm |
| fixed-point | `fixpnt<8,4>` .. `fixpnt<32,16>` | half the bits are fraction bits, saturating arithmetic |
| IEEE-754 | `fp8` .. `fp256` | `cfloat` with subnormals, as the IEEE formats |
| posit | `posit8` .. `posit256` | the 2022 standard: es = 2 at every width |
| takum | `takum8` .. `takum32`, `takum_log8` .. `takum_log32` | linear and logarithmic, the default rbits = 3 |
| logarithmic | `lns8`, `lns12`, `lns16`, `lns24`, `lns32` | 3/4 of the bits are fraction bits: `lns<8,6>`, `lns<12,9>`, `lns<16,12>`, `lns<24,18>`, `lns<32,24>` |
| adaptive float | `efloat<2>` .. `efloat<64>` | full precision: N 32-bit limbs, 64 to 2048 bits |
| multi-component | `dd`, `qd`, `dd_cascade`, `td_cascade`, `qd_cascade` | |
| adaptive real | `ereal<2, double>` .. `ereal<16, double>` | full precision |
| decimal | `decimal32`, `decimal64`, `decimal128`, each in BID and DPD | |
| hexadecimal | `hfp32`, `hfp64`, `hfp128` | |

`ereal<32, double>` was on the original list. It is not a valid configuration: an `ereal` with
double limbs holds at most 19 limbs (`max_safe_limbs`), because more push the last limb below
the smallest normal double, where the expansion arithmetic loses bits. The report lists it as
skipped.

### The inputs

Each function requests 320 inputs per type, inside that type's own dynamic range:
- **256 uniform in exponent** over the domain: `sqrt` and `log` on the type's positive normal
  range, `exp` on the arguments whose result is finite and normal;
- **64 near the hard case**: `exp` near 0, where exp(x) = 1 + x + ...; `log` near 1, where the
  result cancels; `sqrt` at powers of the radix, where even powers have exact results.

A `log` whose result would fall below the type's normal range is an underflow, not a rounding,
and is left out, as is log(1) = 0. The domain and what the type can represent can leave fewer
than 320: `fp8`'s smallest normal is 1, so most `log` results near 1 underflow, and `lns8` holds
nothing below 0.505, so it has no `exp` arguments near 0. The report says when a row has fewer
inputs than requested. The seed is fixed, so a run is reproducible.

### The reference

Every input and every result is converted to `efloat`, exactly for every format except the
logarithmic ones (see below), and the reference function is
`efloat`'s own, evaluated at the type's precision plus at least 128 bits: 256, 512, 1024 or 2560
bits. `efloat`'s `sqrt`, `exp` and `log` are checked bit for bit against MPFR in all four
rounding modes (`benchmark/accuracy/efloat/mpfr_check.cpp`). That makes the reference
independent of the function under test. It also covers the posit library, which uses `efloat`
as its engine at the posit's own precision.

## How

### Converting a value to the reference

Binary, hexadecimal, multi-component and decimal values reach the reference without rounding.
Logarithmic values cannot:
- **Binary formats** (and hex, and the multi-component types) are peeled into doubles:
  h = double(r), r = r - T(h), repeated until r is 0. T(h) is exact, because h carries at most
  53 bits, and when T carries fewer at that magnitude, h == r. Between steps r is scaled by
  powers of 2, which are exact, so the residual never falls out of double's range. That
  matters for a 2048-bit `efloat` near 2^-700. A wide type with a narrow exponent range is also
  lifted by a power of 16 near the bottom of its range, so the residual does not flush to zero:
  hfp128 keeps 112 bits down to 2^-260, and an `exp` result near 2^-226 had been read with 53
  of them (#2167). A conversion that does not end with r == 0 is
  counted and reported. The baseline has none.
- **Decimal formats** go through their own significand digits and decimal exponent, which
  `efloat` parses.
- **Logarithmic formats** (`lns`, `takum_log`) hold 2^(fixed point): `lns<8,6>` holds 2^(1/64),
  which no finite binary expansion holds. They go through double. That conversion is not exact,
  but it is within 2^-53 relative, far below the precision of any logarithmic type on the list
  (2^-25 for `lns32`).

### Correct rounding

A result is correctly rounded when no neighbouring encoding is closer to the exact value.
The neighbours are `std::nextafter` for the natives and `++`/`--` for the Universal types that
step their encoding. "Closer" depends on the format:
- linear formats (`cfloat`, `fixpnt`, `dfloat`, natives): nearer in value;
- logarithmic formats: nearer in log2, because they round the exponent. A `sqrt` that halves an
  odd exponent lands exactly on the midpoint, and a tie counts as correctly rounded;
- tapered formats (posit, takum): nearer in value where the encoding still has fraction bits.
  Where it has run out of them and cuts exponent or regime bits, rounding the bit string puts
  the midpoint at the geometric mean of the two neighbours. A result nearest either way counts.

The multi-component types, `efloat`, `ereal` and `hfloat` report `-`:
- the multi-component types and `ereal` have no single next encoding;
- `efloat` has no encoding step;
- `hfloat` truncates, as System/360 does, so it has no round-to-nearest to check.

### Running it

```bash
cmake -DUNIVERSAL_BUILD_BENCHMARK_MATHLIB=ON -DCMAKE_BUILD_TYPE=Release ..
cmake --build . --target accuracy_mathlib
./benchmark/accuracy/mathlib/accuracy_mathlib --csv mathlib.csv --specials
python3 ../benchmark/accuracy/mathlib/plot.py mathlib.csv .
```

The whole run takes under a minute. `--type`, `--family` and `--fn` select rows, and
`--samples`, `--hard` and `--reps` size the run.

Adding a number system is one `add<T, Kind, Step>()` line in its family's file
(`benchmark/accuracy/mathlib/*.cpp`). Adding a function touches the harness and the driver:
- `Fn` and `fn_name()` in `mathlib_benchmark.hpp`: the new value and its name;
- `apply()` and `apply_oracle()`: the call on T and on the `efloat` reference;
- `make_inputs()`: the domain (what `inside()` accepts) and the hard cases;
- `specials()`: its special values;
- `mathlib.cpp`: the `--fn` option and the default list of functions;
- `plot.py`: the list of functions it draws.

## Results

Measured with gcc 15.2 at `-O3` on an Intel Core i7-12700K. The full table, the special values
and the CSV are committed with the benchmark: `benchmark/accuracy/mathlib/baseline.txt` and
`baseline.csv`.

![exp: accuracy against throughput](../img/experiments/mathlib-exp.png)

![log: accuracy against throughput](../img/experiments/mathlib-log.png)

A selection, median digits and evaluations per second:

| type | sqrt | | exp | | log | |
|---|---|---|---|---|---|---|
| double | 16.26 | 8.4e8 | 16.26 | 3.6e8 | 16.26 | 3.7e8 |
| fp64 (cfloat) | 16.26 | 8.9e7 | 16.26 | 6.7e7 | 16.26 | 8.5e7 |
| fp128 | 34.32 | 1.6e5 | 34.32 | 8.3e5 | 34.32 | 7.8e5 |
| fp256 | 71.65 | 6.4e4 | 71.65 | 5.1e5 | 71.65 | 5.1e5 |
| posit32 | 7.84 | 3.6e7 | 8.73 | 1.7e6 | 8.56 | 1.9e6 |
| posit256 | 61.36 | 5.4e6 | 76.16 | 9.7e5 | 75.78 | 9.7e5 |
| takum32 | 7.43 | 7.2e6 | 8.71 | 6.1e7 | 8.25 | 7.6e7 |
| lns32 | 7.83 | 3.8e7 | 7.83 | 7.9e5 | 7.83 | 9.8e6 |
| dd | 32.21 | 1.2e7 | 32.21 | 1.1e6 | 32.21 | 4.6e5 |
| qd | 64.12 | 9.5e5 | 64.12 | 2.6e5 | 64.12 | 8.0e4 |
| efloat<4> (128 bits) | 38.83 | 5.3e7 | 38.83 | 1.8e6 | 38.83 | 1.6e6 |
| efloat<64> (2048 bits) | 616.81 | 1.6e6 | 616.81 | 1.3e5 | 616.81 | 1.7e5 |
| ereal<16, double> | 255.57 | 5.3e3 | 255.57 | 3.2e2 | 255.57 | 2.0e2 |
| decimal128 | 34.32 | 1.8e5 | 34.22 | 5.6e4 | 34.22 | 5.5e4 |
| hfp128 | 33.65 | 1.8e7 | 33.56 | 1.6e5 | 33.61 | 1.9e5 |

What the measurements show:
- **The IEEE `cfloat`s are correctly rounded throughout**, from `fp8` to `fp256`: every result in
  every function. `fp128` is software arithmetic and runs two to three orders of magnitude slower than `fp64`.
- **The posits are correctly rounded throughout**, and their median sits below the cap because
  the precision tapers. A posit256 carries 252 bits near 1 and far fewer near its range limits.
  The inputs are uniform in exponent, so many land where the posit has fewer bits. The worst
  `exp` digits for every posit are near zero for the same reason: results near maxpos or minpos
  have no fraction bits left. The posit `exp` and `log` run at about 1e6 evaluations per second
  at every width, because they share one `efloat` engine.
- **`efloat` reaches its cap at every precision**, up to 616 digits at 2048 bits, at 1e5 to 1e6
  evaluations per second. `efloat<4>` is both more accurate and faster than `dd` on all three
  functions.
- **`ereal`'s medians reach its cap** (one `exp` input of `ereal<8, double>` scores 127.66 of
  127.94), but at 2e2 to 9e4 evaluations per second it is about
  three orders of magnitude slower than `efloat` of comparable precision.
- **The `lns` and `takum_log` formats are correctly rounded, in log2**, and their `sqrt` is the
  fastest of any non-native type (3e8 to 5e8 evaluations per second for the narrow ones), since
  it halves an exponent.
- **`fixpnt`'s worst cases are near the bottom of its range**, where a fixed absolute step is a
  large relative error. Its median is set by the same effect.
- **The platform's `long double` `expl`/`logl` are correctly rounded 89-91% of the time**, and
  glibc 2.43's `logf` 99%. Its hardest cases sit a fraction of an ulp past a rounding midpoint.

- **Every decimal result passes the correct-rounding check** since #2166, in BID and DPD alike.
  Their `exp` and `log` are decimal-native: integer arithmetic on a decimal fixed point with a
  counted error bound, rounded once after a Ziv test, at 2e5 (decimal32) to 5e4 (decimal128)
  evaluations per second. The check covers the benchmark's inputs; the regression test
  `static/float/dfloat/math/exp_log.cpp` checks a further table against mpmath.
- **hfloat reaches its truncation floor** since #2167: every result is the exact value truncated
  to ndigits hex digits, as System/360 truncates, so its worst case is one unit of a leading hex
  digit of 1, 2^-(fbits - 4) relative: 32.5 digits for hfp128 (it was 16) and 15.7 for hfp64. Its
  `sqrt` is an exact integer root of the hex significand; `exp` and `log` are hex-native, integer
  arithmetic on a binary fixed point truncated once after a Ziv test, at 4.8e5 (hfp32) to 1.6e5
  (hfp128) evaluations per second. That is two orders of magnitude slower than the double shim
  it replaced at hfp32, whose 24 bits double happened to cover; hfp64's and hfp128's were wrong.
  The regression test `static/float/hfloat/math/exp_log.cpp` checks a further table against
  mpmath.
- **The multi-component types reach their caps** since #2168: worst 32.05 digits of dd's 32.21
  in `log` and 31.93 in `exp`, and qd, `td_cascade` and `qd_cascade` at their caps in all three.
  `log` near 1 is the atanh series of log1p on the exact difference a - 1, and `exp` forms its
  reduction x - m ln 2 exactly, from a five-double ln 2.

The benchmark found three defects, each filed:
- **#2166: dfloat's math library went through double** (fixed). decimal128's `exp` kept 16 of
  its 34 digits, and its `log` was inf for every argument above 1e308, which is most of its
  range. decimal64's `exp` and `log` were correctly rounded only 55-60% of the time.
- **#2167: hfloat's math library went through double** (fixed), `sqrt` included. hfp128 kept 16
  of its 34 digits, and hfp64's `log` near 1 lost the bits double cannot hold.
- **#2168: dd, qd and the cascades lost digits in `log` near 1, and a few in `exp`** (fixed).
  The Newton step x + a * exp(-x) - 1 cancels near 1: `log(1 + 2^-60)` kept 18 of dd's 32
  digits, and dd's worst `log` was 16.72. `exp` reduced x - m ln 2 with a multi-double ln 2 whose
  rounding error, times m, cost dd up to 2.4 digits (worst 29.81).

### Special values

The special-value report shows each type's conventions side by side:
- the IEEE formats, `efloat`, `ereal`, `dd`/`qd` and `dfloat` return NaN and infinities;
- posits and takums return NaR, and their `exp` saturates to maxpos and minpos;
- `lns` returns NaN for `sqrt(-1)` and saturates `log(0)` to -maxpos;
- `fixpnt` and `hfloat` have no NaN, so `sqrt(-1)` and `log(-1)` are 0, and `log(0)` saturates
  to the most negative value.

## History

- **#1040** built the first accuracy-against-time characterization: `elreal` and `ereal` at a
  sweep of precisions, on fixed arguments, against long reference constants
  (`benchmark/accuracy/adaptive/characterize.cpp`). Its digits-of-accuracy measure is the one
  used here.
- **#1782** checked `efloat` against MPFR bit for bit, which is what lets `efloat` serve as the
  reference.
- **#1855** made `efloat` the engine of the posit math library, and fixed the posit-to-`efloat`
  conversion that the posit bridge uses.
- **#2164** asked for the comparison across all number systems: sqrt, exp and log first,
  evaluations per second and decimal digits, every type on one chart. This experiment is its
  first result.

## Next steps

- More functions: `sin`, `cos`, `atan` and `pow` have hard cases of their own (argument
  reduction near multiples of pi/2, `pow` near 1).
- A second machine and a second compiler. The throughput numbers depend on both, and so do the
  accuracy numbers of the native types, which come from the platform's libm. The Universal
  types' accuracy should not change, and a second platform would check that.
- #2166, #2167 and #2168 are done: the decimal, hexadecimal and multi-component rows of the
  baseline are from their reruns.
