# Width, precision and accuracy: sqrt, exp and log at equal width

The [mathlib benchmark](mathlib-benchmark.md) puts 56 number systems of every width on one
chart to provide a researcher/developer with an overview of options with specific precision and/or
computational cost. The experiment in this document answers a different question: 
**what do the different number systems do with the same number of bits?** 
This experiment groups the arithmetic types into 15 classes of a fixed width and compares 
the types on precision, accuracy, and cost.

Mixed-precision algorithm design and optimization has to choose along three axes at once:

| axis | meaning | measured as |
|---|---|---|
| **width** | the number of bits of the encoding | the class |
| **precision** | how finely the encoding resolves the values around v: 0.5 ULP, relative to v | digits of v / (0.5 ulp(v)) across the range |
| **accuracy** | how close a function's result gets to the true value | digits of -log10 of the relative error, and the error in ULPs of the type |

A fourth axis, **cost**, is measured alongside, in evaluations per second. Since all types in 
Universal are software emulations, this predicts the practical applications that can be
attempted. For example, if a DNN training run would require 10ExaOPS to complete, a type that
runs at a throughput of 10MOPS would take 10^12 seconds or roughly three hundred thousand years.

![32-bit class](../img/experiments/mathlib-width-32.png)

## Why

At a fixed width, precision and dynamic range trade off against each other. A floating-point
format with a wider exponent field reaches further and resolves less. A tapered format (posit,
b-posit, takum) uses special encoding techniques to enhance precision near 1 while simultaneously 
extending range far from 1. A fixed-point format has a fixed band with constant absolute resolution. 
A logarithmic format rounds the exponent instead of the significand. The question for an embedded design, 
or a mixed-precision algorithm, is which of these gives the most correct digits on the values a computation
actually sees, at the width a memory system or a datapath can afford.

Comparing types of different widths answers a different question: what each additional bit
buys. 

The embedded widths (10, 12, 14, 20, 24, 28, 40 and 48 bits) are where most custom datapaths
live, and where no IEEE format exists to compare against.

## What

### The classes

- **Standard widths:** 4, 8, 16, 32, 64, 128 and 256 bits.
- **Embedded widths:** 10, 12, 14, 20, 24, 28, 40 and 48 bits.

### The types and their parameter rules

The rules were decided on #2277, and the type decisions of #2164 carry over:

| family | type at width n | rule |
|---|---|---|
| IEEE-754 | `cfloat<n, es>` | with subnormals. es is IEEE's at the standard widths: 16 -> 5, 32 -> 8, 64 -> 11, 128 -> 15, 256 -> 19; at 8 bits es = 4, the e4m3 split. At an embedded width es is that of the nearest IEEE width at or above it: 10, 12, 14 -> 5; 20, 24, 28 -> 8; 40, 48 -> 11. The type keeps that format's range and gives up precision. At 4 bits the library's `fp4`. |
| posit | `posit<n, 2>` | the 2022 posit standard, es = 2 at every width |
| b-posit | `bposit<n, 6, 5>` | the bounded posit's standard rs = 6, es = 5; it needs n > 12 and stops at 64 |
| takum | `takum<n, 3>`, `takum_log<n, 3>` | linear and logarithmic takums, rbits = 3. They need more than 5 bits; takum stops at 64, takum_log at 32 (see below) |
| logarithmic | `lns<n, 3n/4>` | 3/4 of the bits are fraction bits; to 32 bits (see below) |
| fixed-point | `fixpnt<n, n/2>` | half the bits are fraction bits, saturating arithmetic |
| fixed formats | `bfloat16` (16), `float` (32), `double` (64), `dd` and `dd_cascade` (128), `qd` and `qd_cascade` (256) | at their own width |

Not measured, and listed as skipped by the benchmark with the reason:
- `areal`, `dbns` and the microfloats (`e2m1`, `e4m3`, `e5m2`) have no `sqrt`, `exp` or `log`;
- `takum_log` past 32 bits and `lns` past 32 bits. Both reach the reference through `double`
  (as in #2164), which rounds an input to 2^-53 relative. Near 1 that becomes an absolute error
  of 2^-53 in log(x), whose value is small: for `takum_log<48>` it reached 130 ULPs of the
  result, for `lns<40,30>` 261 ULPs, both at inputs next to 1. That is an error of the
  reference, not of the type, so the two families stop where #2164 validated them;
- elastic types (`efloat`, `ereal`) have no fixed width; `efloat` is the reference.

### The domain of a class

Every type of a class is sampled on one domain, so the curves of a class describe the same
inputs. The domain is the magnitudes every floating-point type of the class holds: the
intersection of their ranges, min() to max(). `lns` and `fixpnt` hold a fixed band of
magnitudes (`lns<8,6>` spans 0.6 decades, `fixpnt<16,8>` 4.5), so they do not narrow the domain.
Each is sampled on the part of the domain it holds, and its curves cover only that part.

| class | domain | decades | set by |
|---|---|---|---|
| 8 | 2^-6 .. 2^7.9 | 4.2 | `cfloat<8,4>` |
| 10, 12, 14, 16 | 2^-14 .. 2^16 | 9.0 | `cfloat<n,5>` |
| 20 | 2^-72 .. 2^72 | 43.3 | `posit<20,2>` |
| 24 | 2^-88 .. 2^88 | 53.0 | `posit<24,2>` |
| 28 | 2^-104 .. 2^104 | 62.6 | `posit<28,2>` |
| 32 | 2^-120 .. 2^120 | 72.2 | `posit<32,2>` |
| 40 | 2^-152 .. 2^152 | 91.5 | `posit<40,2>` |
| 48 | 2^-184 .. 2^184 | 110.8 | `posit<48,2>` |
| 64 | 2^-192 .. 2^192 | 115.6 | `bposit<64,6,5>` |
| 128 | 2^-504 .. 2^504 | 303.4 | `posit<128,2>` |
| 256 | 2^-863 .. 2^1016 | 565.6 | `qd` below, `posit<256,2>` above |

The 4-bit class is tabulated instead: every encoding of every type, and every result.

### The measures

For each type and function, on the class domain:

| measure | meaning |
|---|---|
| worst, median, mean digits | -log10 of the relative error against the reference, as in #2164 |
| worst, median, mean ULPs | the error over the gap from the result to its neighbour on the side of the exact value. A correctly rounded result is within 0.5 ULP. This is accuracy *relative to precision*: a type accurate for what it can represent scores 0.5 at worst, however few digits that is |
| CR | the fraction of results no neighbouring encoding beats, as in #2164 |
| range | decades from min() to max() |
| evals/s | evaluations per second, the median of 5 timed repeats |

The digits in the tables and the curves in the figures come from one score per sample: the
result y of the type against the reference value ref,

    digits = -log10(|y - ref| / |ref|),  clamped to [0, cap],  cap = (precision bits + 1) * log10(2)

The cap is what a result exact to the last bit scores, so an exact result does not count as
infinitely accurate. The tables summarize these scores per function, over all 320 samples:
*worst* is the minimum, set by a single bad input; *median* is the typical result, unmoved by
the hard-case tail; *mean* falls below the median when the errors are concentrated in a few
inputs. The figures sort the same samples into 24 bins across the class domain (on log2 |x| for
`sqrt` and `log`, on x for `exp`) and plot the minimum score in each bin. A curve is therefore
the table's worst digits spread across the inputs: its lowest point is exactly the table's
worst (it is, for all 264 rows of the baseline), and its shape shows where a type loses
digits, such as near 1 in `log`, at large |x| in `exp` or at the edges of a tapered type's
range. The median appears in the figures only in the cost panel, against evaluations per
second; the mean of each bin is in `curves.csv`.

And for each type, across its own range:

| measure | meaning |
|---|---|
| precision | digits of v / (0.5 ulp(v)) at the powers of 2 of its range, where the gap above v is widest relative to v within the binade |

## How

The harness is #2164's (`benchmark/accuracy/mathlib/mathlib_benchmark.hpp`): the same
inputs (256 uniform in exponent and 64 near the hard cases), the same exact conversion to an
`efloat` reference at the type's precision plus at least 128 bits, the same correct-rounding
check. The width-class benchmark adds:
- **a class domain:** the inputs are drawn from the class domain intersected with the type's
  own range. With the seed fixed, the uniform inputs of a class are the same draws for every
  type, each rounded into the type;
- **the error in ULPs:** the error over the gap to the neighbour toward the exact value. The
  multi-component types, which have no single next encoding, use epsilon() relative to the
  exact value;
- **the precision curve:** the gap above v at the powers of 2 across the range;
- **the curves:** each scored result is kept with its input, and the driver reports the worst
  and mean digits in 24 bins over the class domain: on log2 |x| for `sqrt` and `log`, on x for
  `exp`;
- **the exhaustive table:** at 4 bits every encoding is evaluated, and a result counts as
  correctly rounded when no other finite encoding is closer, with "closer" as #2164 defines it
  for the type. For a type with an infinity, inf is correct when the exact value is at least
  maxpos + ulp(maxpos)/2. Below minpos a logarithmic type has no midpoint to 0 in log2, so 0
  and minpos both count there.

### Running it

```bash
cmake -DUNIVERSAL_BUILD_BENCHMARK_MATHLIB=ON -DCMAKE_BUILD_TYPE=Release ..
cmake --build . --target accuracy_mathlib_width
cd benchmark/accuracy/mathlib/width
./accuracy_mathlib_width --csv baseline.csv --curves curves.csv --precision precision.csv --table table4.md
python3 ../../../../../benchmark/accuracy/mathlib/width/plot.py . ../../../../../docs/img/experiments
```

The whole run takes about 20 seconds. `--width`, `--type`, `--family` and `--fn` select what
runs; `--list` shows every class with its types, and the types skipped with the reason.
Adding a type to every class is one line in `width/register_class.hpp`; a fixed format goes in
the file of its class (`width/class_*.cpp`), with `add_width<T, Kind, Step>(width, family, name)`.

## Results

Measured with gcc 15.2 at `-O3` on an Intel Core i7-12700K. The baseline (the report, the
summary CSV, the curves, the precision curves and the 4-bit tables) is committed with the
benchmark in `benchmark/accuracy/mathlib/width/`.

### Digits at equal width

The median digits of accuracy, averaged over `sqrt`, `exp` and `log`, on the class domain.
`lns` and `fixpnt` are scored on the part of the domain they hold, which is narrower, so their
numbers are not comparable with the rest of the row at the small widths: there `lns` holds only
values near 1.

| width | cfloat | posit | bposit | takum | takum_log | lns | fixpnt | fixed formats |
|---|---|---|---|---|---|---|---|---|
| 8 | 1.5 | 1.5 | | 1.5 | 1.5 | 2.4 | 2.0 | |
| 10 | 1.8 | 2.1 | | 2.0 | 2.0 | 2.7 | 2.4 | |
| 12 | 2.4 | 2.7 | | 2.6 | 2.6 | 3.3 | 2.8 | |
| 14 | 3.0 | 3.3 | 2.4 | 3.2 | 3.2 | 3.6 | 3.1 | |
| 16 | 3.6 | 3.9 | 3.0 | 3.8 | 3.9 | 4.2 | 3.5 | bfloat16 2.7 |
| 20 | 3.9 | 5.0 | 4.2 | 4.7 | 5.0 | 5.1 | 4.0 | |
| 24 | 5.1 | 6.2 | 5.4 | 5.9 | 6.2 | 6.0 | 4.6 | |
| 28 | 6.3 | 7.2 | 6.6 | 7.1 | 7.4 | 6.9 | 5.2 | |
| 32 | 7.5 | 8.4 | 7.8 | 8.3 | 8.6 | 7.8 | 5.9 | float 7.5 |
| 40 | 9.0 | 10.6 | 10.2 | 10.7 | | | 7.1 | |
| 48 | 11.4 | 12.9 | 12.6 | 13.0 | | | 8.3 | |
| 64 | 16.3 | 17.5 | 17.5 | 17.8 | | | 10.9 | double 16.3 |
| 128 | 34.3 | 35.3 | | | | | 17.7 | dd 32.2, dd_cascade 32.2 |
| 256 | 71.6 | 71.1 | | | | | 25.2 | qd 64.1, qd_cascade 64.1 |

What the classes show:
- **8 bits.** On the 4.2 decades `cfloat<8,4>` holds, cfloat, posit and takum all deliver the
  1.5 digits that 4 significand bits allow. At this width the tapered formats have no precision
  to spare: their gain is range, outside the domain.
- **10 to 16 bits.** On binary16's 9 decades the posit gains 0.3 digits over `cfloat<n,5>`, and
  the takums 0.2 to 0.3. `bposit<n,6,5>` loses 0.6 digits: its 6-bit regime and 5-bit exponent
  buy 115 decades of range at 14 and 16 bits, which this domain does not use. `bfloat16` trails
  `half` by 0.9 digits for the same reason: it pays for 76 decades.
- **20 to 48 bits.** The domain is now the posit's range, tens of decades wide. posit, takum and
  `takum_log` deliver 0.8 to 1.7 digits more than `cfloat`, whose `es = 8` (20 to 32 bits) or
  `es = 11` (40 and 48 bits) holds more range than the domain needs. b-posit closes in on the
  posit as the width grows: 0.8 digits behind at 20 bits, 0.3 at 48.
- **64 bits.** `takum<64>` delivers 17.8 digits, posit and b-posit 17.5, `double` and
  `cfloat<64,11>` 16.3. The first baseline measured `takum<64>` at 16.6, below the posit: its
  `exp` and `log` went through `double`, which carries 7 bits fewer. They are correctly rounded
  since #2287 (#2280).
- **128 and 256 bits.** The domain is several hundred decades, and the posit's precision falls
  off across it: its median stays ahead of `cfloat<128,15>` (35.3 against 34.3) and falls behind
  `cfloat<256,19>` (71.1 against 71.6), whose precision is flat across the whole domain.
  `dd` and `qd` deliver 2.1 and 7.5 digits fewer than the same-width `cfloat`.
- **fixed-point** has constant absolute resolution, so its relative accuracy is lowest on a
  wide domain. Its `exp` and `log` go through `double` (the #2015 decision): past 64 bits their
  medians stop near 16.3 digits.

![8-bit class](../img/experiments/mathlib-width-8.png)

![16-bit class](../img/experiments/mathlib-width-16.png)

![64-bit class](../img/experiments/mathlib-width-64.png)

The figure of every class, in bits: [8](../img/experiments/mathlib-width-8.png), [10](../img/experiments/mathlib-width-10.png), [12](../img/experiments/mathlib-width-12.png), [14](../img/experiments/mathlib-width-14.png), [16](../img/experiments/mathlib-width-16.png), [20](../img/experiments/mathlib-width-20.png), [24](../img/experiments/mathlib-width-24.png), [28](../img/experiments/mathlib-width-28.png), [32](../img/experiments/mathlib-width-32.png), [40](../img/experiments/mathlib-width-40.png), [48](../img/experiments/mathlib-width-48.png), [64](../img/experiments/mathlib-width-64.png), [128](../img/experiments/mathlib-width-128.png), [256](../img/experiments/mathlib-width-256.png). Each has five panels: the precision of each
type across the class domain (shaded) and half its width on either side, the worst digits of
`sqrt`, `exp` and `log` in each bin of the domain, and the median digits against evaluations
per second.

### Accuracy relative to precision

Almost every type delivers what its precision allows: on every sampled input of every class,
the results of `cfloat`, posit, b-posit, `lns`, `fixpnt` (to 48 bits), `takum`, `takum_log`, `bfloat16` and the multi-component types are correctly rounded, or within 0.5 ULP
where the type defines no correct rounding. The exceptions:

| type | function | worst ULPs | correctly rounded | cause |
|---|---|---|---|---|
| `float` | log | 0.62 | 98.4% | the platform's libm (glibc `logf`) is not correctly rounded |
| `cfloat<40,11>`, `cfloat<48,11>` | log | 0.50 | 99.1% | results next to a midpoint, rounded to the farther neighbour |
| `fixpnt<64,32>` | exp | 93 | 97.5% | evaluated in `double` (#2015) |
| `fixpnt<128,64>`, `fixpnt<256,128>` | exp, log | up to 3.8e56 | 0% to 8% | evaluated in `double` (#2015) |
| `dd` | sqrt | 0.61 | - | `dd` defines no correct rounding |

Two rows go past 0.5 ULP and still count as correctly rounded: `takum_log<8>` and
`takum_log<10>` `sqrt` (0.53 ULP) and `posit<24,2>` `exp` (0.64 ULP). The ULP measure is linear,
and these types round in log2: at a logarithmic or regime midpoint the nearest encoding in log2
is not always the nearest in value.

### Cost

The evaluations per second, the geometric mean over `sqrt`, `exp` and `log` (the full table is
in `baseline.txt`), on one core of the i7-12700K:

| family | 8 to 16 bits | 20 to 32 bits | 40 and 48 bits | 64 bits | 128 bits | 256 bits |
|---|---|---|---|---|---|---|
| native, `bfloat16` | `bfloat16` 3.0e8 | `float` 9.0e8 | | `double` 5.2e8 | | |
| `cfloat` | 6.4e7 to 7.0e7 | 6.4e7 to 6.7e7 | 3.7e7 to 3.9e7 | 7.9e7 | 5.3e5 | 2.9e5 |
| `takum` | 5.3e7 | 2.0e7 to 5.6e7 | 1.7e7 to 2.1e7 | 2.5e6 | | |
| `takum_log` | 8.4e7 to 9.7e7 | 8.7e7 | | | | |
| `fixpnt` | 6.5e7 to 7.4e7 | 2.3e7 to 4.5e7 | 1.3e7 to 2.0e7 | 7.1e6 | 2.8e6 | 1.6e6 |
| `lns` | 2.8e7 to 4.6e7 | 7.0e6 to 1.1e7 | | | | |
| `bposit` | 2.5e7 to 3.0e7 | 1.4e7 to 2.0e7 | 6.5e6 to 7.6e6 | 2.3e5 | | |
| posit | 5.0e6 to 6.5e6 | 5.0e6 to 5.6e6 | 4.6e6 | 4.6e6 | 2.6e6 | 1.7e6 |
| multi-component | | | | | `dd` 1.9e6, `dd_cascade` 9.0e5 | `qd` 2.8e5, `qd_cascade` 1.6e5 |

- The natives and `bfloat16` run in hardware or close to it: 3.6 to 10 times faster than the
  fastest emulated type of their width.
- The posit buys its extra digits with its engine: its math library evaluates in `efloat` at
  the posit's precision (#1855), which costs it a factor of 8 to 17 against `cfloat`, and up to
  18 against `takum_log`, at every width to 64 bits. Past 64 bits the balance turns:
  `posit<128,2>` and `posit<256,2>` are 5 to 6 times faster than the `cfloat` of their width,
  which also delivers fewer digits at 128 bits.
- `takum_log` is the fastest emulated type to 32 bits. `takum` pays for its correct rounding
  (#2287): its libm result is checked by a second conversion at every width, and `takum<64>`,
  whose significand a `double` cannot hold, evaluates in `efloat`, at about half the posit's
  rate for 0.3 digits more.
- `bposit<64,6,5>` is 28 times slower than `bposit<48,6,5>`. Its correctly rounded engine takes
  a libm fast path only when the significand fits a `double` (at most 52 fraction bits); with 56
  it evaluates every call in quad-double (#2281).
- At 128 bits `dd` is 3.6 times faster than `cfloat<128,15>`, for 2.1 digits fewer. At 256 bits
  `qd` runs at the speed of `cfloat<256,19>` (2.8e5 against 2.9e5) and delivers 7.5 digits fewer.

### The 4-bit class

Four types have 16 encodings each: `fp4` (the library's 4-bit IEEE-style format with
subnormals; unlike OCP's e2m1, whose largest value is 6, its all-ones exponent holds only inf
and NaN, so its largest value is 3), `posit<4,2>`, `lns<4,3>` and
`fixpnt<4,2>`. Each cell is the result, starred when another encoding is closer, and the exact
value in parentheses. Every result of every type is correctly rounded. What the tables show is
range and coverage:
- `fp4` holds 0, 0.5, 1, 1.5, 2 and 3: `exp` overflows to inf from 1.5 up;
- `posit<4,2>` holds 1/256 to 256, so `exp(4)` = 54.6 is held as 16, and `exp(256)` saturates at
  256;
- `lns<4,3>` has no integer bits: it holds 0 and the magnitudes 0.77 to 1.30, so `exp` of a
  positive value saturates and of a negative one flushes to 0;
- `fixpnt<4,2>` holds -2 to 1.75 in steps of 0.25.

#### `fp4`

correctly rounded: sqrt 7 of 7, exp 12 of 12, log 5 of 5

| encoding | value | sqrt | exp | log |
|---|---|---|---|---|
| `0000` | 0 | 0 (0) | 1 (1) |  |
| `0001` | 0.5 | 0.5 (0.707107) | 1.5 (1.64872) | -0.5 (-0.693147) |
| `0010` | 1 | 1 (1) | 3 (2.71828) | 0 (0) |
| `0011` | 1.5 | 1 (1.22474) | inf (4.48169) | 0.5 (0.405465) |
| `0100` | 2 | 1.5 (1.41421) | inf (7.38906) | 0.5 (0.693147) |
| `0101` | 3 | 1.5 (1.73205) | inf (20.0855) | 1 (1.09861) |
| `0110` | inf |  |  |  |
| `0111` | nan |  |  |  |
| `1000` | -0 | -0 (0) | 1 (1) |  |
| `1001` | -0.5 |  | 0.5 (0.606531) |  |
| `1010` | -1 |  | 0.5 (0.367879) |  |
| `1011` | -1.5 |  | 0 (0.22313) |  |
| `1100` | -2 |  | 0 (0.135335) |  |
| `1101` | -3 |  | 0 (0.0497871) |  |
| `1110` | -inf |  |  |  |
| `1111` | nan |  |  |  |

#### `posit<4,2>`

correctly rounded: sqrt 8 of 8, exp 15 of 15, log 7 of 7

| encoding | value | sqrt | exp | log |
|---|---|---|---|---|
| `0000` | 0 | 0 (0) | 1 (1) |  |
| `0001` | 0.00390625 | 0.0625 (0.0625) | 1 (1.00391) | -4 (-5.54518) |
| `0010` | 0.0625 | 0.25 (0.25) | 1 (1.06449) | -4 (-2.77259) |
| `0011` | 0.25 | 1 (0.5) | 1 (1.28403) | -1 (-1.38629) |
| `0100` | 1 | 1 (1) | 4 (2.71828) | 0 (0) |
| `0101` | 4 | 1 (2) | 16 (54.5982) | 1 (1.38629) |
| `0110` | 16 | 4 (4) | 256 (8.88611e+06) | 4 (2.77259) |
| `0111` | 256 | 16 (16) | 256 (1.51143e+111) | 4 (5.54518) |
| `1000` | NaR |  |  |  |
| `1001` | -256 |  | 0.00390625 (6.61626e-112) |  |
| `1010` | -16 |  | 0.00390625 (1.12535e-07) |  |
| `1011` | -4 |  | 0.0625 (0.0183156) |  |
| `1100` | -1 |  | 0.25 (0.367879) |  |
| `1101` | -0.25 |  | 1 (0.778801) |  |
| `1110` | -0.0625 |  | 1 (0.939413) |  |
| `1111` | -0.00390625 |  | 1 (0.996101) |  |

#### `lns<4,3>`

correctly rounded: sqrt 8 of 8, exp 15 of 15, log 7 of 7

| encoding | value | sqrt | exp | log |
|---|---|---|---|---|
| `0000` | 1 | 1 (1) | 1.29684 (2.71828) | 0 (0) |
| `0001` | 1.09051 | 1 (1.04427) | 1.29684 (2.97578) | 0 (0.0866434) |
| `0010` | 1.18921 | 1.09051 (1.09051) | 1.29684 (3.28448) | 0 (0.173287) |
| `0011` | 1.29684 | 1.18921 (1.13879) | 1.29684 (3.65772) | 0 (0.25993) |
| `0100` | 0 | 0 (0) | 1 (1) |  |
| `0101` | 0.771105 | 0.840896 (0.878126) | 1.29684 (2.16216) | 0 (-0.25993) |
| `0110` | 0.840896 | 0.917004 (0.917004) | 1.29684 (2.31844) | 0 (-0.173287) |
| `0111` | 0.917004 | 1 (0.957603) | 1.29684 (2.50178) | 0 (-0.0866434) |
| `1000` | -1 |  | 0 (0.367879) |  |
| `1001` | -1.09051 |  | 0 (0.336046) |  |
| `1010` | -1.18921 |  | 0 (0.304463) |  |
| `1011` | -1.29684 |  | 0 (0.273394) |  |
| `1100` | nan |  |  |  |
| `1101` | -0.771105 |  | 0 (0.462502) |  |
| `1110` | -0.840896 |  | 0 (0.431324) |  |
| `1111` | -0.917004 |  | 0 (0.399715) |  |

#### `fixpnt<4,2>`

correctly rounded: sqrt 8 of 8, exp 16 of 16, log 7 of 7

| encoding | value | sqrt | exp | log |
|---|---|---|---|---|
| `0000` | 0 | 0 (0) | 1 (1) |  |
| `0001` | 0.25 | 0.5 (0.5) | 1.25 (1.28403) | -1.5 (-1.38629) |
| `0010` | 0.5 | 0.75 (0.707107) | 1.75 (1.64872) | -0.75 (-0.693147) |
| `0011` | 0.75 | 0.75 (0.866025) | 1.75 (2.117) | -0.25 (-0.287682) |
| `0100` | 1 | 1 (1) | 1.75 (2.71828) | 0 (0) |
| `0101` | 1.25 | 1 (1.11803) | 1.75 (3.49034) | 0.25 (0.223144) |
| `0110` | 1.5 | 1.25 (1.22474) | 1.75 (4.48169) | 0.5 (0.405465) |
| `0111` | 1.75 | 1.25 (1.32288) | 1.75 (5.7546) | 0.5 (0.559616) |
| `1000` | -2 |  | 0.25 (0.135335) |  |
| `1001` | -1.75 |  | 0.25 (0.173774) |  |
| `1010` | -1.5 |  | 0.25 (0.22313) |  |
| `1011` | -1.25 |  | 0.25 (0.286505) |  |
| `1100` | -1 |  | 0.25 (0.367879) |  |
| `1101` | -0.75 |  | 0.5 (0.472367) |  |
| `1110` | -0.5 |  | 0.5 (0.606531) |  |
| `1111` | -0.25 |  | 0.75 (0.778801) |  |

## History

- **#2164** measured `sqrt`, `exp` and `log` across 56 number systems on one chart, and
  decided the type parameters this experiment carries over.
- **#2277** asked for the comparison at equal width: the community feedback on #2164 was that
  graphs of fewer types, all spending the same bits, are easier to read, and that the embedded
  widths matter most. This experiment is its first phase. The decisions, 2026-12-19: the
  `cfloat` exponent rule, `fixpnt` at n/2 fraction bits, a shared class domain set by the
  floating-point types, `bposit<n,6,5>`, and the 4-bit class as a table.
- **#2280** and **#2281** were found by this experiment: `takum` evaluates `exp` and `log` in
  `double`, and `bposit<64,6,5>` evaluates every call in quad-double.
- **#2287**, 2026-12-20, fixed #2280: takum's `exp`, `log` and `pow` families are correctly
  rounded at every width, with a checked libm fast path and efloat behind it. The baseline was
  retaken on main after it; only `takum<64>` `exp` and `log` changed in accuracy (now 0.50 ULP,
  100% correctly rounded, 17.8 digits). The machine was quieter than for the first baseline, so
  every type's evaluations per second rose; the cost table is from the new run. `takum_log` is
  next (#2286).

## Next steps

- Phase 2 (#2282): more functions (`exp2`, `log2`, `pow`, `sin`, `cos`, `tan`, `atan`, `tanh`, `erf`).
- An exact reference for the logarithmic types, which would let `lns` and `takum_log` join the
  classes past 32 bits: their value is 2^l or sqrt(e)^l with l a fixed-point number, which an
  `efloat` `exp` at the reference precision computes without going through `double`.
- `areal` and `dbns` math libraries, so that the classes include them.
- A faster path for `bposit<64,6,5>` past 53 bits of significand (#2281).
