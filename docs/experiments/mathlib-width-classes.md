# Width, precision and accuracy: the elementary functions at equal width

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
| takum | `takum<n, 3>`, `takum_log<n, 3>` | linear and logarithmic takums, rbits = 3. They need more than 5 bits, and both stop at 64 |
| logarithmic | `lns<n, 3n/4>` | 3/4 of the bits are fraction bits; to 64 bits (see below) |
| fixed-point | `fixpnt<n, n/2>` | half the bits are fraction bits, saturating arithmetic |
| fixed formats | `bfloat16` (16), `float` (32), `double` (64), `dd` and `dd_cascade` (128), `qd` and `qd_cascade` (256) | at their own width |

Not measured, and listed as skipped by the benchmark with the reason:
- `areal`, `dbns` and the microfloats (`e2m1`, `e4m3`, `e5m2`) have no `sqrt`, `exp` or `log`;
- `lns` past 64 bits: lns needs rbits < 64, because its scaling factor 2^rbits is a 64-bit
  integer, and 3n/4 is 96 at 128 bits;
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
| 48, 64 | 2^-183.9 .. 2^183.9 | 110.7 | `takum_log<n,3>` |
| 128 | 2^-504 .. 2^504 | 303.4 | `posit<128,2>` |
| 256 | 2^-863 .. 2^1016 | 565.6 | `qd` below, `posit<256,2>` above |

The 4-bit class is tabulated instead: every encoding of every type, and every result.

The 48- and 64-bit domains were 2^-184 .. 2^184 (`posit<48,2>`) and 2^-192 .. 2^192
(`bposit<64,6,5>`) until `takum_log` joined those classes (#2282). Its range, 2^+-183.9, is a
little narrower, so the inputs of every type of the two classes moved with it.

### The functions

`sqrt`, `exp` and `log` (#2277), and `exp2`, `log2`, `atan`, `tanh`, `erf`, `sin`, `cos`, `tan`
and `pow` (#2282). Each has a domain of one of six shapes, and inputs near its hard cases:

| shape | functions | inputs | hard cases |
|---|---|---|---|
| root | `sqrt` | x > 0 on the class domain | the powers of the radix, where the result is exact at even powers |
| exponential | `exp`, `exp2` | x of either sign, as far as the result stays in the class domain | near 0; for `exp2` also the integers, where the result is exact |
| logarithmic | `log`, `log2` | x > 0, with the result in the class domain | next to 1, where the result is small |
| saturating | `atan`, `tanh`, `erf` | x of either sign, up to the magnitude where the result is its limit to the class width (below) | near 0, and the transition from 1/4 to 16, where neither asymptote holds |
| periodic | `sin`, `cos`, `tan` | x of either sign over the whole class domain, with the result in the type's range | near 0, and the encoding nearest k pi/2 for k up to 2^(p - 3), where the result is next to 0 or a pole and the argument reduction cancels the most |
| power | `pow` | x > 0 uniform in exponent, with y each of 0.5, 2.5, -1.75 and 1/3; x, \|y\| and x^y in the class domain | x next to 1 and \|y\| large, with \|y log2 x\| up to the domain's edge, where the result carries the error of log x times \|y log x\| |

A saturating function is +-1 (`tanh`, `erf`) or +-pi/2 (`atan`) to the last bit past some
magnitude, and the class domain, hundreds of decades wide, would be almost all limit. Its
inputs stop one binade past that magnitude at the precision of the class width, which bounds
every member's precision. At width n the limit is reached at 2^(n + 1) for `atan`,
(n + 2) ln2 / 2 for `tanh` and sqrt((n + 1) ln2) for `erf`, so 2^(n + 2), (n + 2) ln2 and
2 sqrt((n + 1) ln2) are ceilings on |x|. The class domain, or the part of it a type holds, still
applies, and the inputs stop at the smaller bound: at 8 bits `atan`'s ceiling is 2^10, and the
class domain stops at 2^7.9. As for `log`, an input whose result falls out of range is a special
value and is not scored.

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
infinitely accurate. The tables summarize these scores per function, over all its samples (320; 576 for `exp` and `exp2`, before the domain excludes any):
*worst* is the minimum, set by a single bad input; *median* is the typical result, unmoved by
the hard-case tail; *mean* falls below the median when the errors are concentrated in a few
inputs. The figures sort the same samples into 24 bins across the class domain (on x for `exp`
and `exp2`, on log2 |x| for the others) and plot the minimum score in each bin. A curve is therefore
the table's worst digits spread across the inputs: its lowest point is exactly the table's
worst (it is, for every row of the baseline), and its shape shows where a type loses
digits, such as near 1 in `log`, at large |x| in `exp` or at the edges of a tapered type's
range. The median appears in the figures only in the cost panel, against evaluations per
second; the mean of each bin is in `curves.csv`.

And for each type, across its own range:

| measure | meaning |
|---|---|
| precision | digits of v / (0.5 ulp(v)) at the powers of 2 of its range, where the gap above v is widest relative to v within the binade |

## How

The harness is #2164's (`benchmark/accuracy/mathlib/mathlib_benchmark.hpp`): the same
inputs (256 uniform in exponent and 64 near the hard cases; `exp` and `exp2` add 256 uniform in x, below), the same exact conversion to an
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
  and mean digits in 24 bins over the class domain: on x for `exp` and `exp2`, on log2 |x| for
  the others. Draws uniform in exponent crowd `exp` and `exp2`'s inputs next to 0 and leave a
  bin of large |x| one or two, whose worst is then only where those few landed (`takum_log<32>`
  scored 8.3 digits on one input at x = -38, against 7.2 on either side). So these two also
  draw 256 inputs uniform in x (`--linear`), which are scored with the rest; a bin of fewer than
  5 samples is drawn faint, off the line;
- **an exact reference for the logarithmic types (#2282):** a value of `lns` is 2^l and of
  `takum_log` sqrt(e)^l, with l a fixed-point number that no finite binary expansion of the
  value holds. l is read exactly from the encoding, and the value computed by `efloat`'s `exp2`
  or `exp` at the reference precision. #2164 converted them through `double`, which rounds to
  2^-53 relative: next to 1 that reached the last bits of a `log` result past 32 bits
  (`takum_log<48>`: 130 ULPs, `lns<40,30>`: 261 ULPs), an error of the reference, so the two
  families stopped at 32 bits until then. With the exact reference, nearest in log for these
  types is also decided at the reference precision;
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

The whole run takes about a minute. `--width`, `--type`, `--family` and `--fn` select what
runs; `--list` shows every class with its types, and the types skipped with the reason.
Adding a type to every class is one line in `width/register_class.hpp`; a fixed format goes in
the file of its class (`width/class_*.cpp`), with `add_width<T, Kind, Step>(width, family, name)`.

## Results

Measured with gcc 15.2 at `-O3` on an Intel Core i7-12700K. The baseline (the report, the
summary CSV, the curves, the precision curves and the 4-bit tables) is committed with the
benchmark in `benchmark/accuracy/mathlib/width/`.

### Digits at equal width

The median digits of accuracy, averaged over `sqrt`, `exp` and `log`, on the class domain. The
functions of #2282 are in their own sections: [`exp2` to `erf`](#the-functions-of-phase-2),
[`sin`, `cos` and `tan`](#sin-cos-and-tan) and [`pow`](#pow).
`lns` and `fixpnt` are scored on the part of the domain they hold, which is narrower, so their
numbers are not comparable with the rest of the row at the small widths: there `lns` holds only
values near 1.

| width | cfloat | posit | bposit | takum | takum_log | lns | fixpnt | fixed formats |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 1.5 | 1.5 | | 1.5 | 1.5 | 2.4 | 2.0 | |
| 10 | 1.8 | 2.1 | | 2.0 | 2.0 | 2.7 | 2.3 | |
| 12 | 2.4 | 2.7 | | 2.6 | 2.6 | 3.3 | 2.7 | |
| 14 | 3.0 | 3.3 | 2.4 | 3.2 | 3.2 | 3.6 | 3.0 | |
| 16 | 3.6 | 3.9 | 3.0 | 3.8 | 3.9 | 4.2 | 3.4 | bfloat16 2.7 |
| 20 | 3.9 | 4.9 | 4.2 | 4.6 | 4.9 | 5.1 | 4.0 | |
| 24 | 5.1 | 6.1 | 5.4 | 5.8 | 6.0 | 6.0 | 4.6 | |
| 28 | 6.3 | 7.1 | 6.6 | 6.9 | 7.2 | 6.9 | 5.2 | |
| 32 | 7.5 | 8.2 | 7.8 | 8.1 | 8.4 | 7.8 | 5.9 | float 7.5 |
| 40 | 9.0 | 10.4 | 10.2 | 10.5 | 10.8 | 9.6 | 7.0 | |
| 48 | 11.4 | 12.5 | 12.6 | 12.8 | 13.2 | 11.4 | 8.3 | |
| 64 | 16.3 | 17.2 | 17.4 | 17.5 | 17.9 | 15.1 | 10.9 | double 16.3 |
| 128 | 34.3 | 34.4 | |  | |  | 17.7 | dd 32.2, dd_cascade 32.2 |
| 256 | 71.6 | 69.4 | |  | |  | 25.2 | qd 64.1, qd_cascade 64.1 |

What the classes show:
- **8 bits.** On the 4.2 decades `cfloat<8,4>` holds, cfloat, posit and takum all deliver the
  1.5 digits that 4 significand bits allow. At this width the tapered formats have no precision
  to spare: their gain is range, outside the domain.
- **10 to 16 bits.** On binary16's 9 decades the posit gains 0.3 digits over `cfloat<n,5>`, and
  the takums 0.2 to 0.3. `bposit<n,6,5>` loses 0.6 digits: its 6-bit regime and 5-bit exponent
  buy 115 decades of range at 14 and 16 bits, which this domain does not use. `bfloat16` trails
  `half` by 0.9 digits for the same reason: it pays for 76 decades.
- **20 to 48 bits.** The domain is now the posit's range, tens of decades wide. posit, takum and
  `takum_log` deliver 0.7 to 1.8 digits more than `cfloat`, whose `es = 8` (20 to 32 bits) or
  `es = 11` (40 and 48 bits) holds more range than the domain needs. b-posit closes in on the
  posit as the width grows: 0.7 digits behind at 20 bits, level with it at 48 (12.6 against
  12.5).
- **64 bits.** `takum_log<64>` delivers 17.9 digits, `takum<64>` 17.5, b-posit 17.4, posit 17.2,
  `double` and `cfloat<64,11>` 16.3. The first baseline measured `takum<64>` at 16.6, below the
  posit: its `exp` and `log` went through `double`, which carries 7 bits fewer. They are
  correctly rounded since #2287 (#2280), and `takum_log`'s since #2290 (#2286).
- **`takum_log` and `lns` past 32 bits** (#2282). `takum_log` keeps the lead it has from 28 bits
  on, 0.3 to 0.4 digits over `takum`, to 64 bits. `lns<n, 3n/4>` keeps a quarter of its bits for
  the integer part of its exponent: its 0.75 n fraction bits stay ahead of `cfloat` at 40 bits
  (9.6 against 9.0), tie it at 48 (11.4) and fall behind at 64 (15.1 against 16.3), always on
  the part of the domain it holds.
- **128 and 256 bits.** The domain is several hundred decades, and the posit's precision falls
  off across it: its median ties `cfloat<128,15>` (34.4 against 34.3) and falls behind
  `cfloat<256,19>` (69.4 against 71.6), whose precision is flat across the whole domain.
  `dd` and `qd` deliver 2.1 and 7.5 digits fewer than the same-width `cfloat`.
- **fixed-point** has constant absolute resolution, so its relative accuracy is lowest on a
  wide domain. Its `exp` and `log` go through `double` (the #2015 decision): past 64 bits their
  medians stop near 16.3 digits.

![8-bit class](../img/experiments/mathlib-width-8.png)

![16-bit class](../img/experiments/mathlib-width-16.png)

![64-bit class](../img/experiments/mathlib-width-64.png)

The figure of every class, in bits: [8](../img/experiments/mathlib-width-8.png), [10](../img/experiments/mathlib-width-10.png), [12](../img/experiments/mathlib-width-12.png), [14](../img/experiments/mathlib-width-14.png), [16](../img/experiments/mathlib-width-16.png), [20](../img/experiments/mathlib-width-20.png), [24](../img/experiments/mathlib-width-24.png), [28](../img/experiments/mathlib-width-28.png), [32](../img/experiments/mathlib-width-32.png), [40](../img/experiments/mathlib-width-40.png), [48](../img/experiments/mathlib-width-48.png), [64](../img/experiments/mathlib-width-64.png), [128](../img/experiments/mathlib-width-128.png), [256](../img/experiments/mathlib-width-256.png). Each has the precision of each type across the
class domain (shaded) and half its width on either side, a panel per function with its worst
digits in each bin of the domain, and the median digits against evaluations per second. The
natives and `bfloat16` are drawn first, as wide pale bands, so that a `cfloat` line with the
same values stays visible on top. `cfloat<64,11>` has the same results as `double` on every
function. `cfloat<32,8>` has the same curves as `float` on all functions but `log2`; its
results also differ on `log`, where glibc's `logf` and `log2f` round some results to the
farther neighbour (98.4% and 97.2% correctly rounded, below), a difference the worst digits of
a bin do not show for `log`.

### Accuracy relative to precision

Almost every type delivers what its precision allows: on every sampled input of every class,
the results of `cfloat`, posit, b-posit, `lns`, `fixpnt` (to 48 bits), `takum`, `takum_log`, `bfloat16` and the multi-component types are correctly rounded, or within 0.5 ULP
where the type defines no correct rounding. The exceptions:

| type | function | worst ULPs | correctly rounded | cause |
|---|---|---|---|---|
| `float` | log | 0.62 | 98.4% | the platform's libm (glibc `logf`) is not correctly rounded |
| `cfloat<40,11>`, `cfloat<48,11>` | log | 0.50 | 99.1%, 99.7% | results next to a midpoint, rounded to the farther neighbour |
| `fixpnt<64,32>` | exp | 489 | 91.0% | evaluated in `double` (#2015) |
| `fixpnt<128,64>`, `fixpnt<256,128>` | exp, log | up to 1.3e60 | 0% to 23% | evaluated in `double` (#2015) |
| `dd` | sqrt | 0.61 | - | `dd` defines no correct rounding |

Some rows go past 0.5 ULP and still count as correctly rounded: `takum_log<8>` and
`takum_log<10>` `sqrt` and `exp` (0.51 to 0.53 ULP), and the posit's `exp` from 20 to 128 bits
(0.58 to 0.80 ULP), on the large results where the regime leaves few fraction bits. The ULP
measure is linear, and these types round in log2: at a logarithmic or regime midpoint the
nearest encoding in log2 is not always the nearest in value.

### Cost

The evaluations per second, the geometric mean over `sqrt`, `exp` and `log` (the full table is
in `baseline.txt`), on one core of the i7-12700K:

| family | 8 to 16 bits | 20 to 32 bits | 40 and 48 bits | 64 bits | 128 bits | 256 bits |
|---|---|---|---|---|---|---|
| native, `bfloat16` | `bfloat16` 2.3e8 | `float` 8.3e8 |  | `double` 4.6e8 |  |  |
| `cfloat` | 6.2e7 to 6.7e7 | 6.1e7 to 6.4e7 | 3.4e7 to 3.7e7 | 7.7e7 | 5.2e5 | 2.9e5 |
| `takum` | 4.4e7 to 4.9e7 | 1.9e7 to 4.5e7 | 1.7e7 to 1.9e7 | 2.5e6 |  |  |
| `takum_log` | 4.6e7 to 5.4e7 | 4.5e7 to 4.6e7 | 4.2e6 to 4.2e7 | 5.6e6 |  |  |
| `fixpnt` | 6.5e7 to 7.0e7 | 1.6e7 to 4.4e7 | 1.2e7 to 1.7e7 | 6.4e6 | 2.6e6 | 1.5e6 |
| `lns` | 2.7e7 to 4.4e7 | 7.8e6 to 1.1e7 | 1.0e6 to 6.2e6 | 7.2e5 |  |  |
| `bposit` | 3.2e7 to 3.3e7 | 3.3e7 to 3.4e7 | 2.8e7 | 1.3e6 |  |  |
| posit | 5.2e6 to 6.9e6 | 5.1e6 to 5.4e6 | 4.7e6 | 4.3e6 | 2.5e6 | 1.7e6 |
| multi-component |  |  |  |  | `dd` 1.8e6, `dd_cascade` 8.5e5 | `qd` 2.7e5, `qd_cascade` 1.6e5 |

- The natives and `bfloat16` run in hardware or close to it: 3.4 to 13 times faster than the
  fastest emulated type of their width.
- The posit buys its extra digits with its engine: its math library evaluates in `efloat` at
  the posit's precision (#1855), which costs it a factor of 7 to 18 against `cfloat` at every
  width to 64 bits. Past 64 bits the balance turns:
  `posit<128,2>` and `posit<256,2>` are 5 to 6 times faster than the `cfloat` of their width,
  which also delivers fewer digits at 128 bits.
- `takum` and `takum_log` pay for their correct rounding (#2287, #2290): a libm result is
  checked by a second conversion at every width, which brought `takum_log`'s `exp` from 6.8e7
  to 2.9e7 at 16 bits. Where the double cannot hold the result's extra bits, they evaluate in
  `efloat`: `takum<64>` at about half the posit's rate for 0.3 digits more, and `takum_log`
  from 48 bits, where a double has only a few bits to spare past its fraction (4.2e6 at 48 bits
  against 4.2e7 at 40).
- `bposit<64,6,5>` is 22 times slower than `bposit<48,6,5>` on `sqrt`, `exp` and `log` (1.3e6
  against 2.8e7), and 14 to 63 times on a single function. Its correctly rounded engine takes a
  libm fast path only when the significand fits a `double` (at most 52 fraction bits); with 56
  it evaluated every call in quad-double. Since #2281, #2315 and #2316 a double-double stage
  decides almost every call before quad-double. Against the baseline of 2026-12-22, before them:
  - `sqrt` is 4.7 times faster (3.0e6 evaluations per second), `exp` and `exp2` 4.4 times
    (8.7e5 and 8.4e5) and `log` and `log2` 10.4 times (7.7e5 and 7.6e5), with the same results;
  - `sin` and `cos` are 4.9 and 5.0 times faster (1.1e6), `tan` 4.6 times (8.9e5), `atan` 8.4
    times (6.7e5) and `pow` 7.9 times (4.2e5), also with the same results. Part of the
    trigonometric gain is the exact reduction modulo pi/2, which now works on 64-bit words and
    takes 0.2 microseconds in place of 1.5;
  - `tanh` is 5.7 times faster (1.3e6) and `erf` 7.6 times (6.0e5), with the same results.

  The narrower b-posits gained as well, from the word-level conversion to `double` of #2327:
  1.0 to 1.6 times at 14 bits, 2.7 to 6.7 times at 40 bits and 3.2 to 7.6 times at 48 bits,
  most on `exp` and `exp2`. `bposit<48,6,5>` `erf` runs
  at 2.3e7, 6.3 times its 3.6e6 of 2026-12-22, which also takes the double-double stage of
  #2316 for the calls libm's result does not decide.
- At 128 bits `dd` is 3.5 times faster than `cfloat<128,15>`, for 2.1 digits fewer. At 256 bits
  `qd` runs at the speed of `cfloat<256,19>` (2.7e5 against 2.9e5) and delivers 7.5 digits fewer.

### The functions of phase 2

`exp2`, `log2`, `atan`, `tanh` and `erf` (#2282), on the same classes, types and measures. The
median digits, averaged over the five:

| width | cfloat | posit | bposit | takum | takum_log | lns | fixpnt | fixed formats |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 1.5 | 1.5 | | 1.4 | 1.5 | 2.4 | 1.8 | |
| 10 | 1.8 | 2.1 | | 2.0 | 2.1 | 2.7 | 2.2 | |
| 12 | 2.4 | 2.7 | | 2.6 | 2.6 | 3.3 | 2.4 | |
| 14 | 3.0 | 3.3 | 2.4 | 3.2 | 3.1 | 3.6 | 2.7 | |
| 16 | 3.6 | 3.9 | 3.0 | 3.8 | 3.8 | 4.2 | 3.0 | bfloat16 2.7 |
| 20 | 3.9 | 4.8 | 4.2 | 4.8 | 4.7 | 5.1 | 3.6 | |
| 24 | 5.1 | 5.9 | 5.4 | 5.9 | 5.9 | 6.0 | 4.3 | |
| 28 | 6.3 | 7.0 | 6.6 | 7.1 | 7.1 | 6.9 | 4.8 | |
| 32 | 7.5 | 8.1 | 7.8 | 8.3 | 8.3 | 7.8 | 5.3 | float 7.5 |
| 40 | 9.0 | 10.3 | 10.2 | 10.7 | 10.6 | 9.6 | 6.4 | |
| 48 | 11.4 | 12.6 | 12.6 | 13.0 | 13.0 | 11.4 | 7.5 | |
| 64 | 16.3 | 17.3 | 17.4 | 17.8 | 17.7 | 15.1 | 9.8 | double 16.3 |
| 128 | 34.3 | 34.6 | |  | |  | 15.8 | dd 32.2, dd_cascade 32.2 |
| 256 | 71.6 | 70.8 | |  | |  | 19.9 | qd 64.1, qd_cascade 64.1 |

- **`cfloat`, the natives, `bfloat16` and the multi-component types score what they did on
  `sqrt`, `exp` and `log`,** to the tenth of a digit: their precision is the same at every
  magnitude, so the inputs these functions draw do not matter to them.
- **The tapered types move, by up to 0.2 digits either way,** because their precision depends
  on the magnitude and these functions draw different magnitudes: `atan`, `tanh` and `erf` stop
  where their result saturates, and return values below pi/2. `takum` gains 0.2 digits from 20
  bits on, `takum_log` loses 0.1 to 0.2, and the posit moves by 0.1 to 0.2 either way to 128
  bits. The exception is `posit<256,2>`, which gains 1.4 digits (70.8 against 69.4) and still
  trails `cfloat<256,19>` (71.6): `sqrt`, `exp` and `log` sample the widest domain, most of
  which lies where the posit has few bits, and `atan`, `tanh` and `erf` stay near 1.
- **`takum_log` ties `takum`, or trails it by 0.1,** where it led it by 0.3 to 0.4 digits on
  phase 1.
- **`fixpnt` loses 0.2 to 5.3 digits against phase 1:** the results of `atan`, `tanh` and `erf`
  near 0 are small, where a fixed absolute resolution is a coarse relative one.

The results that are not correctly rounded, or are past 0.5 ULP:

| type | function | worst ULPs | correctly rounded | cause |
|---|---|---|---|---|
| `fixpnt<64,32>` | exp2 | 507 | 93.8% | evaluated in `double` (#2015) |
| `fixpnt<128,64>`, `fixpnt<256,128>` | all five | up to 3.0e60 | 1% to 77% | evaluated in `double` (#2015) |
| `float` | log2 | 0.63 | 97.2% | the platform's libm (glibc `log2f`) is not correctly rounded |
| `double`, `cfloat<64,11>` | tanh | 1.34 | 90.9% | the platform's libm (glibc `tanh`), which `cfloat<64,11>` calls |
| `double`, `cfloat<64,11>` | exp2 | 0.50 | 99.8% | the platform's libm (glibc `exp2`): one result of 576 next to a midpoint, rounded to the farther neighbour |
| `dd`, `dd_cascade` | log2, atan, erf | up to 2.15 | - | `dd` defines no correct rounding; the error is in epsilon() relative |

`takum_log<8>` and `takum_log<10>` `exp2` and `log2` (0.51 ULP) and the posit's `exp2` from 20
to 128 bits (0.53 to 0.79 ULP) are past 0.5 ULP and correctly rounded: they round in log2, as
the `sqrt` and `exp` rows above.

The cost follows phase 1, with three differences. The posit's `efloat` engine is 1.7 to 5.3 times
slower on these functions than on `sqrt`, `exp` and `log` (1.0e6 to 1.6e6 evaluations per second
at every width). `takum`'s `atan`, `tanh` and `erf` are checked as its `exp` and `log` are (#2294),
so it runs at 1.8e7 to 3.6e7 to 48 bits, and `takum<64>` in `efloat` at 8.2e5 to 2.6e6; `takum_log`
at 1.3e7 to 1.9e7 to 40 bits, and `lns<48,36>` and `lns<64,48>`, whose `erf` now evaluates in
`efloat`, at 5.7e4 to 9.2e4. `cfloat<128,15>` and `cfloat<256,19>` run 1.5 and 1.7 times faster than on phase 1.

### sin, cos and tan

`sin`, `cos` and `tan` (#2282, part 2) take the whole class domain, to 2^1016 at 256 bits, so a
type's argument reduction is measured where x is far larger than pi. The reference reduces x
with pi widened by the magnitude of x: at 2^120, 2^183, 2^504 and 2^1016 it agrees with mpmath
at 4000 bits. The median digits, averaged over the three:

| width | cfloat | posit | bposit | takum | takum_log | lns | fixpnt | fixed formats |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 1.5 | 1.5 |  | 1.5 | 1.5 | 2.4 | 2.1 |  |
| 10 | 1.8 | 2.1 |  | 2.1 | 2.1 | 2.7 | 2.4 |  |
| 12 | 2.4 | 2.7 |  | 2.7 | 2.7 | 3.3 | 2.7 |  |
| 14 | 3.0 | 3.3 | 2.4 | 3.3 | 3.3 | 3.6 | 3.0 |  |
| 16 | 3.6 | 3.9 | 3.0 | 3.9 | 3.9 | 4.2 | 3.3 | bfloat16 2.7 |
| 20 | 3.9 | 5.1 | 4.2 | 5.1 | 5.1 | 5.1 | 3.9 |  |
| 24 | 5.1 | 6.3 | 5.4 | 6.3 | 6.3 | 6.0 | 4.5 |  |
| 28 | 6.3 | 7.5 | 6.6 | 7.5 | 7.5 | 6.9 | 5.1 |  |
| 32 | 7.5 | 8.7 | 7.8 | 8.7 | 8.7 | 7.8 | 5.6 | float 7.5 |
| 40 | 9.0 | 11.1 | 10.2 | 11.1 | 11.1 | 9.6 | 6.8 |  |
| 48 | 11.4 | 13.5 | 12.6 | 13.5 | 13.5 | 11.4 | 8.0 |  |
| 64 | 16.3 | 18.4 | 17.5 | 18.4 | 18.4 | 15.1 | 10.4 | double 16.3 |
| 128 | 34.3 | 37.6 |  |  |  |  | 16.7 | dd 32.2, dd_cascade 32.2 |
| 256 | 71.6 | 76.2 |  |  |  |  | 17.2 | qd 64.1, qd_cascade 64.1 |

- **Every type is correctly rounded on the whole domain,** with the exceptions below: `cfloat`,
  posit, b-posit, the takums, `lns`, the natives and `bfloat16`.
- **The tapered types deliver their best precision here:** the results of `sin` and `cos`, and
  most of `tan`'s, lie between -1 and 1, where posit and the takums carry the most fraction
  bits. posit and the takums score their cap at every width from 20 bits (8.7 digits at 32 bits,
  against 7.5 for `cfloat<32,8>`), and `posit<256,2>` 76.2 digits, against 71.6 for
  `cfloat<256,19>`.
- **`takum_log` from 20 bits, `takum<64>` and `lns` from 32 bits reached `std::sin` through
  `double(x)` until #2294,** which a takum_log value, sqrt(e)^l, does not convert to exactly,
  and which rounds `takum<64>`'s 60 bits. The rounding of x, about 2^-53 x, passed into the
  result: `takum_log<32>` had no digits left past 2^53, where the rounding exceeds pi, and
  `takum<64>` none for |x| from 1 to 2^60, at 40% to 81% correctly rounded. `lns<40,30>` was off
  by up to 3.7e3 ULPs next to the multiples of pi/2. They now evaluate in `efloat` wherever the
  `double` result is not proven, with x widened by its magnitude, at the cost below.

The results that are not correctly rounded, or are past 0.5 ULP:

| type | function | worst ULPs | correctly rounded | cause |
|---|---|---|---|---|
| `fixpnt<128,64>`, `fixpnt<256,128>` | sin, cos, tan | up to 8.5e37 | 32% to 55% | evaluated in `double` (#2015) |
| `float` | sin, cos | 0.53, 0.55 | 98.8%, 99.4% | the platform's libm (glibc `sinf`, `cosf`) |
| `double`, `cfloat<64,11>` | tan | 0.51 | 99.7% | the platform's libm (glibc `tan`), which `cfloat<64,11>` calls |
| `dd`, `dd_cascade` | sin, cos, tan | up to 0.91 | - | `dd` defines no correct rounding; the error is in epsilon() relative |

`takum_log<8>` `sin` (0.51 ULP) is past 0.5 ULP and correctly rounded, in log2.

The cost differs from phase 1 where the reduction runs long: `double` evaluates `sin`, `cos`
and `tan` at 9.3e7 a second, 5 times slower than its `sqrt`, `exp` and `log`, because most
inputs need glibc's large-argument reduction; posit runs at 3.7e5 to 1.3e6, 3.7 to 5.6 times
slower than on phase 1. `lns` from 28 bits falls back to `efloat` on many inputs, 11 to 40
times slower than on phase 1. `takum_log` from 20 bits reduces a large x in `efloat`, 54 to
105 times slower than on phase 1 to 40 bits (4.0e5 to 8.4e5 a second), and 13 and 26 times at
48 and 64 bits; to 16 bits it stays on its `double` path, 3 times slower than on phase 1.
`takum` runs 1.5 times slower than on phase 1 to 28 bits, and `takum<64>`, in `efloat`, 2.4
times.

### pow

`pow` (#2282, part 3) takes two arguments, x > 0 and y, with x, |y| and the result inside the
class domain. 256 inputs draw x uniform in exponent, with y each of 0.5, 2.5, -1.75 and 1/3 (as
the type rounds it) in equal shares. The other 64 put x next to 1, x = 1 +- d, and |y| large:
y is the encoding nearest L / log2 x, for a result near 2^L with |L| up to the domain's edge.
There the result inherits the error of log x times |y log x|, up to 700 at 256 bits, so a `pow`
that forms y log x at the type's own precision loses those bits. The curves are binned on
log2 of the result, where that error grows. The median digits:

| width | cfloat | posit | bposit | takum | takum_log | lns | fixpnt | fixed formats |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 1.5 | 1.5 |  | 1.4 | 1.3 | 2.4 | 1.9 |  |
| 10 | 1.8 | 2.1 |  | 1.8 | 1.8 | 2.7 | 2.2 |  |
| 12 | 2.4 | 2.7 |  | 2.4 | 2.3 | 3.3 | 2.6 |  |
| 14 | 3.0 | 3.3 | 2.4 | 3.0 | 3.0 | 3.6 | 2.9 |  |
| 16 | 3.6 | 3.9 | 3.0 | 3.6 | 3.5 | 4.2 | 3.1 | bfloat16 2.7 |
| 20 | 3.9 | 4.2 | 4.2 | 4.2 | 4.5 | 5.1 | 3.7 |  |
| 24 | 5.1 | 5.1 | 5.4 | 5.3 | 5.3 | 6.0 | 4.2 |  |
| 28 | 6.3 | 6.0 | 6.6 | 6.4 | 6.7 | 6.9 | 4.7 |  |
| 32 | 7.5 | 7.0 | 7.8 | 7.6 | 7.5 | 7.8 | 5.6 | float 7.5 |
| 40 | 9.0 | 8.5 | 10.2 | 10.0 | 9.9 | 9.6 | 6.6 |  |
| 48 | 11.4 | 10.4 | 12.5 | 12.3 | 12.2 | 11.4 | 7.9 |  |
| 64 | 16.3 | 15.2 | 17.3 | 17.1 | 17.0 | 15.1 | 10.3 | double 16.3 |
| 128 | 34.3 | 28.0 |  |  |  |  | 15.7 | dd 30.9, dd_cascade 30.9 |
| 256 | 71.6 | 58.5 |  |  |  |  | 16.3 | qd 63.6, qd_cascade 63.6 |

- **`pow` is the posit's weakest function from 28 bits:** its results spread over the whole
  class domain, as `exp`'s do, and the posit's fraction bits sit near 1. It trails `cfloat` by
  0.3 digits at 28 bits, 0.5 at 32, 1.1 at 64, 6.3 at 128 and 13.1 at 256, where on `sin`, `cos`
  and `tan`, whose results stay near 1, it led by up to 4.6. Every one of its results is still
  correctly rounded.
- **b-posit and the takums match or lead `cfloat` from 20 bits,** by up to 1.2 digits: their precision
  falls off more slowly away from 1 than the posit's (the precision panel of each figure).
- **`lns` leads to 28 bits:** its 3n/4 fraction bits hold at every magnitude it reaches.
- **The multi-component types lose the bits of y log x:** `dd` evaluates `exp(y * log(x))` in
  `dd`, so its error grows with |y log x|, to 103 ULPs (30.9 digits, against 32.2 on phase 1);
  `qd` reaches 7.9 ULPs.

The results that are not correctly rounded, or are past 0.5 ULP:

| type | function | worst ULPs | correctly rounded | cause |
|---|---|---|---|---|
| `fixpnt<64,32>` to `fixpnt<256,128>` | pow | 236 to 6.1e73 | 12% to 93% | evaluated in `double` (#2015) |
| `dd`, `dd_cascade`, `qd`, `qd_cascade` | pow | 103, 7.9 | - | `exp(y * log(x))` at the type's own precision; no correct rounding defined |

The posit from 20 to 48 bits and at 256 (0.56 to 0.79 ULP), and `takum_log<8>` and
`takum_log<10>` (0.53 and 0.52), are past 0.5 ULP and correctly rounded, in log2.

`pow` costs `double` 3.4 times its `sqrt`, `exp` and `log` (1.4e8 a second), and the posit 4.0
to 6.7 times (4.2e5 to 1.3e6). `takum_log` from 48 bits and `takum<64>` are 3.9 to 6.9 times
slower than on phase 1, and `lns<48,36>` and `lns<64,48>` 28 to 40 times (2.6e4 a second).
`cfloat<128,15>` and `cfloat<256,19>` run at about their phase 1 speed.

### The 4-bit class

Four types have 16 encodings each: `fp4` (the library's 4-bit IEEE-style format with
subnormals; unlike OCP's e2m1, whose largest value is 6, its all-ones exponent holds only inf
and NaN, so its largest value is 3), `posit<4,2>`, `lns<4,3>` and
`fixpnt<4,2>`. Each cell is the result, starred when another encoding is closer, and the exact
value in parentheses; `pow`, a function of two arguments, has a grid of its own, x the row and
y the column. Every result of every type is correctly rounded. What the tables show is
range and coverage:
- `fp4` holds 0, 0.5, 1, 1.5, 2 and 3: `exp` overflows to inf from 1.5 up;
- `posit<4,2>` holds 1/256 to 256, so `exp(4)` = 54.6 is held as 16, and `exp(256)` saturates at
  256;
- `lns<4,3>` has no integer bits: it holds 0 and the magnitudes 0.77 to 1.30, so `exp` of a
  positive value saturates and of a negative one flushes to 0;
- `fixpnt<4,2>` holds -2 to 1.75 in steps of 0.25.

#### `fp4`

correctly rounded: sqrt 7 of 7, exp 12 of 12, log 5 of 5, exp2 12 of 12, log2 5 of 5, atan 12 of 12, tanh 12 of 12, erf 12 of 12, sin 12 of 12, cos 12 of 12, tan 12 of 12, pow 60 of 60

| encoding | value | sqrt | exp | log | exp2 | log2 | atan | tanh | erf | sin | cos | tan |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `0000` | 0 | 0 (0) | 1 (1) |  | 1 (1) |  | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 1 (1) | 0 (0) |
| `0001` | 0.5 | 0.5 (0.707107) | 1.5 (1.64872) | -0.5 (-0.693147) | 1.5 (1.41421) | -1 (-1) | 0.5 (0.463648) | 0.5 (0.462117) | 0.5 (0.5205) | 0.5 (0.479426) | 1 (0.877583) | 0.5 (0.546302) |
| `0010` | 1 | 1 (1) | 3 (2.71828) | 0 (0) | 2 (2) | 0 (0) | 1 (0.785398) | 1 (0.761594) | 1 (0.842701) | 1 (0.841471) | 0.5 (0.540302) | 1.5 (1.55741) |
| `0011` | 1.5 | 1 (1.22474) | inf (4.48169) | 0.5 (0.405465) | 3 (2.82843) | 0.5 (0.584963) | 1 (0.982794) | 1 (0.905148) | 1 (0.966105) | 1 (0.997495) | 0 (0.0707372) | inf (14.1014) |
| `0100` | 2 | 1.5 (1.41421) | inf (7.38906) | 0.5 (0.693147) | inf (4) | 1 (1) | 1 (1.10715) | 1 (0.964028) | 1 (0.995322) | 1 (0.909297) | -0.5 (-0.416147) | -2 (-2.18504) |
| `0101` | 3 | 1.5 (1.73205) | inf (20.0855) | 1 (1.09861) | inf (8) | 1.5 (1.58496) | 1 (1.24905) | 1 (0.995055) | 1 (0.999978) | 0 (0.14112) | -1 (-0.989992) | -0 (-0.142547) |
| `0110` | inf |  |  |  |  |  |  |  |  |  |  |  |
| `0111` | nan |  |  |  |  |  |  |  |  |  |  |  |
| `1000` | -0 | -0 (0) | 1 (1) |  | 1 (1) |  | -0 (0) | -0 (0) | -0 (0) | -0 (0) | 1 (1) | -0 (0) |
| `1001` | -0.5 |  | 0.5 (0.606531) |  | 0.5 (0.707107) |  | -0.5 (-0.463648) | -0.5 (-0.462117) | -0.5 (-0.5205) | -0.5 (-0.479426) | 1 (0.877583) | -0.5 (-0.546302) |
| `1010` | -1 |  | 0.5 (0.367879) |  | 0.5 (0.5) |  | -1 (-0.785398) | -1 (-0.761594) | -1 (-0.842701) | -1 (-0.841471) | 0.5 (0.540302) | -1.5 (-1.55741) |
| `1011` | -1.5 |  | 0 (0.22313) |  | 0.5 (0.353553) |  | -1 (-0.982794) | -1 (-0.905148) | -1 (-0.966105) | -1 (-0.997495) | 0 (0.0707372) | -inf (-14.1014) |
| `1100` | -2 |  | 0 (0.135335) |  | 0 (0.25) |  | -1 (-1.10715) | -1 (-0.964028) | -1 (-0.995322) | -1 (-0.909297) | -0.5 (-0.416147) | 2 (2.18504) |
| `1101` | -3 |  | 0 (0.0497871) |  | 0 (0.125) |  | -1 (-1.24905) | -1 (-0.995055) | -1 (-0.999978) | -0 (-0.14112) | -1 (-0.989992) | 0 (0.142547) |
| `1110` | -inf |  |  |  |  |  |  |  |  |  |  |  |
| `1111` | nan |  |  |  |  |  |  |  |  |  |  |  |

`pow(x, y)`, x the row and y the column:

| x \ y | 0 | 0.5 | 1 | 1.5 | 2 | 3 | -0 | -0.5 | -1 | -1.5 | -2 | -3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 1 (1) | 0.5 (0.707107) | 0.5 (0.5) | 0.5 (0.353553) | 0 (0.25) | 0 (0.125) | 1 (1) | 1.5 (1.41421) | 2 (2) | 3 (2.82843) | inf (4) | inf (8) |
| 1 | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) |
| 1.5 | 1 (1) | 1 (1.22474) | 1.5 (1.5) | 2 (1.83712) | 2 (2.25) | 3 (3.375) | 1 (1) | 1 (0.816497) | 0.5 (0.666667) | 0.5 (0.544331) | 0.5 (0.444444) | 0.5 (0.296296) |
| 2 | 1 (1) | 1.5 (1.41421) | 2 (2) | 3 (2.82843) | inf (4) | inf (8) | 1 (1) | 0.5 (0.707107) | 0.5 (0.5) | 0.5 (0.353553) | 0 (0.25) | 0 (0.125) |
| 3 | 1 (1) | 1.5 (1.73205) | 3 (3) | inf (5.19615) | inf (9) | inf (27) | 1 (1) | 0.5 (0.57735) | 0.5 (0.333333) | 0 (0.19245) | 0 (0.111111) | 0 (0.037037) |

#### `posit<4,2>`

correctly rounded: sqrt 8 of 8, exp 15 of 15, log 7 of 7, exp2 15 of 15, log2 7 of 7, atan 15 of 15, tanh 15 of 15, erf 15 of 15, sin 15 of 15, cos 15 of 15, tan 15 of 15, pow 105 of 105

| encoding | value | sqrt | exp | log | exp2 | log2 | atan | tanh | erf | sin | cos | tan |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `0000` | 0 | 0 (0) | 1 (1) |  | 1 (1) |  | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 1 (1) | 0 (0) |
| `0001` | 0.00390625 | 0.0625 (0.0625) | 1 (1.00391) | -4 (-5.54518) | 1 (1.00271) | -16 (-8) | 0.00390625 (0.00390623) | 0.00390625 (0.00390623) | 0.00390625 (0.00440771) | 0.00390625 (0.00390624) | 1 (0.999992) | 0.00390625 (0.00390627) |
| `0010` | 0.0625 | 0.25 (0.25) | 1 (1.06449) | -4 (-2.77259) | 1 (1.04427) | -4 (-4) | 0.0625 (0.0624188) | 0.0625 (0.0624187) | 0.0625 (0.070432) | 0.0625 (0.0624593) | 1 (0.998048) | 0.0625 (0.0625815) |
| `0011` | 0.25 | 1 (0.5) | 1 (1.28403) | -1 (-1.38629) | 1 (1.18921) | -1 (-2) | 0.25 (0.244979) | 0.25 (0.244919) | 0.25 (0.276326) | 0.25 (0.247404) | 1 (0.968912) | 0.25 (0.255342) |
| `0100` | 1 | 1 (1) | 4 (2.71828) | 0 (0) | 1 (2) | 0 (0) | 1 (0.785398) | 1 (0.761594) | 1 (0.842701) | 1 (0.841471) | 1 (0.540302) | 1 (1.55741) |
| `0101` | 4 | 1 (2) | 16 (54.5982) | 1 (1.38629) | 16 (16) | 1 (2) | 1 (1.32582) | 1 (0.999329) | 1 (1) | -1 (-0.756802) | -1 (-0.653644) | 1 (1.15782) |
| `0110` | 16 | 4 (4) | 256 (8.88611e+06) | 4 (2.77259) | 256 (65536) | 4 (4) | 1 (1.50838) | 1 (1) | 1 (1) | -0.25 (-0.287903) | -1 (-0.957659) | 0.25 (0.300632) |
| `0111` | 256 | 16 (16) | 256 (1.51143e+111) | 4 (5.54518) | 256 (1.15792e+77) | 16 (8) | 1 (1.56689) | 1 (1) | 1 (1) | -1 (-0.999208) | -0.0625 (-0.0397908) | 16 (25.1116) |
| `1000` | NaR |  |  |  |  |  |  |  |  |  |  |  |
| `1001` | -256 |  | 0.00390625 (6.61626e-112) |  | 0.00390625 (8.63617e-78) |  | -1 (-1.56689) | -1 (-1) | -1 (-1) | 1 (0.999208) | -0.0625 (-0.0397908) | -16 (-25.1116) |
| `1010` | -16 |  | 0.00390625 (1.12535e-07) |  | 0.00390625 (1.52588e-05) |  | -1 (-1.50838) | -1 (-1) | -1 (-1) | 0.25 (0.287903) | -1 (-0.957659) | -0.25 (-0.300632) |
| `1011` | -4 |  | 0.0625 (0.0183156) |  | 0.0625 (0.0625) |  | -1 (-1.32582) | -1 (-0.999329) | -1 (-1) | 1 (0.756802) | -1 (-0.653644) | -1 (-1.15782) |
| `1100` | -1 |  | 0.25 (0.367879) |  | 1 (0.5) |  | -1 (-0.785398) | -1 (-0.761594) | -1 (-0.842701) | -1 (-0.841471) | 1 (0.540302) | -1 (-1.55741) |
| `1101` | -0.25 |  | 1 (0.778801) |  | 1 (0.840896) |  | -0.25 (-0.244979) | -0.25 (-0.244919) | -0.25 (-0.276326) | -0.25 (-0.247404) | 1 (0.968912) | -0.25 (-0.255342) |
| `1110` | -0.0625 |  | 1 (0.939413) |  | 1 (0.957603) |  | -0.0625 (-0.0624188) | -0.0625 (-0.0624187) | -0.0625 (-0.070432) | -0.0625 (-0.0624593) | 1 (0.998048) | -0.0625 (-0.0625815) |
| `1111` | -0.00390625 |  | 1 (0.996101) |  | 1 (0.997296) |  | -0.00390625 (-0.00390623) | -0.00390625 (-0.00390623) | -0.00390625 (-0.00440771) | -0.00390625 (-0.00390624) | 1 (0.999992) | -0.00390625 (-0.00390627) |

`pow(x, y)`, x the row and y the column:

| x \ y | 0 | 0.00390625 | 0.0625 | 0.25 | 1 | 4 | 16 | 256 | -256 | -16 | -4 | -1 | -0.25 | -0.0625 | -0.00390625 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.00390625 | 1 (1) | 1 (0.978572) | 1 (0.707107) | 0.25 (0.25) | 0.00390625 (0.00390625) | 0.00390625 (2.32831e-10) | 0.00390625 (2.93874e-39) | 0.00390625 (2^-2048) | 256 (2^2048) | 256 (3.40282e+38) | 256 (4.29497e+09) | 256 (256) | 4 (4) | 1 (1.41421) | 1 (1.0219) |
| 0.0625 | 1 (1) | 1 (0.989228) | 1 (0.840896) | 1 (0.5) | 0.0625 (0.0625) | 0.00390625 (1.52588e-05) | 0.00390625 (5.42101e-20) | 0.00390625 (2^-1024) | 256 (2^1024) | 256 (1.84467e+19) | 256 (65536) | 16 (16) | 1 (2) | 1 (1.18921) | 1 (1.01089) |
| 0.25 | 1 (1) | 1 (0.994599) | 1 (0.917004) | 1 (0.707107) | 0.25 (0.25) | 0.00390625 (0.00390625) | 0.00390625 (2.32831e-10) | 0.00390625 (7.45834e-155) | 256 (1.34078e+154) | 256 (4.29497e+09) | 256 (256) | 4 (4) | 1 (1.41421) | 1 (1.09051) | 1 (1.00543) |
| 1 | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) |
| 4 | 1 (1) | 1 (1.00543) | 1 (1.09051) | 1 (1.41421) | 4 (4) | 256 (256) | 256 (4.29497e+09) | 256 (1.34078e+154) | 0.00390625 (7.45834e-155) | 0.00390625 (2.32831e-10) | 0.00390625 (0.00390625) | 0.25 (0.25) | 1 (0.707107) | 1 (0.917004) | 1 (0.994599) |
| 16 | 1 (1) | 1 (1.01089) | 1 (1.18921) | 1 (2) | 16 (16) | 256 (65536) | 256 (1.84467e+19) | 256 (2^1024) | 0.00390625 (2^-1024) | 0.00390625 (5.42101e-20) | 0.00390625 (1.52588e-05) | 0.0625 (0.0625) | 1 (0.5) | 1 (0.840896) | 1 (0.989228) |
| 256 | 1 (1) | 1 (1.0219) | 1 (1.41421) | 4 (4) | 256 (256) | 256 (4.29497e+09) | 256 (3.40282e+38) | 256 (2^2048) | 0.00390625 (2^-2048) | 0.00390625 (2.93874e-39) | 0.00390625 (2.32831e-10) | 0.00390625 (0.00390625) | 0.25 (0.25) | 1 (0.707107) | 1 (0.978572) |

#### `lns<4,3>`

correctly rounded: sqrt 8 of 8, exp 15 of 15, log 7 of 7, exp2 15 of 15, log2 7 of 7, atan 15 of 15, tanh 15 of 15, erf 15 of 15, sin 15 of 15, cos 15 of 15, tan 15 of 15, pow 105 of 105

| encoding | value | sqrt | exp | log | exp2 | log2 | atan | tanh | erf | sin | cos | tan |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `0000` | 1 | 1 (1) | 1.29684 (2.71828) | 0 (0) | 1.29684 (2) | 0 (0) | 0.771105 (0.785398) | 0.771105 (0.761594) | 0.840896 (0.842701) | 0.840896 (0.841471) | 0 (0.540302) | 1.29684 (1.55741) |
| `0001` | 1.09051 | 1 (1.04427) | 1.29684 (2.97578) | 0 (0.0866434) | 1.29684 (2.12949) | 0 (0.125) | 0.840896 (0.828666) | 0.771105 (0.797063) | 0.840896 (0.876978) | 0.917004 (0.886862) | 0 (0.462035) | 1.29684 (1.91947) |
| `0010` | 1.18921 | 1.09051 (1.09051) | 1.29684 (3.28448) | 0 (0.173287) | 1.29684 (2.28027) | 0 (0.25) | 0.840896 (0.871611) | 0.840896 (0.830333) | 0.917004 (0.907391) | 0.917004 (0.928074) | 0 (0.372396) | 1.29684 (2.49217) |
| `0011` | 1.29684 | 1.18921 (1.13879) | 1.29684 (3.65772) | 0 (0.25993) | 1.29684 (2.4569) | 0 (0.375) | 0.917004 (0.913924) | 0.840896 (0.860907) | 0.917004 (0.933347) | 1 (0.962708) | 0 (0.270543) | 1.29684 (3.55843) |
| `0100` | 0 | 0 (0) | 1 (1) |  | 1 (1) |  | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 1 (1) | 0 (0) |
| `0101` | 0.771105 | 0.840896 (0.878126) | 1.29684 (2.16216) | 0 (-0.25993) | 1.29684 (1.70658) | 0 (-0.375) | 0 (0.656872) | 0 (0.647572) | 0 (0.72451) | 0 (0.696928) | 0 (0.717141) | 1 (0.971815) |
| `0110` | 0.840896 | 0.917004 (0.917004) | 1.29684 (2.31844) | 0 (-0.173287) | 1.29684 (1.79116) | 0 (-0.25) | 0 (0.699185) | 0 (0.686284) | 0.771105 (0.765642) | 0.771105 (0.745241) | 0 (0.666795) | 1.09051 (1.11765) |
| `0111` | 0.917004 | 1 (0.957603) | 1.29684 (2.50178) | 0 (-0.0866434) | 1.29684 (1.88819) | 0 (-0.125) | 0.771105 (0.742131) | 0 (0.724477) | 0.840896 (0.805314) | 0.771105 (0.793783) | 0 (0.608201) | 1.29684 (1.30513) |
| `1000` | -1 |  | 0 (0.367879) |  | 0 (0.5) |  | -0.771105 (-0.785398) | -0.771105 (-0.761594) | -0.840896 (-0.842701) | -0.840896 (-0.841471) | 0 (0.540302) | -1.29684 (-1.55741) |
| `1001` | -1.09051 |  | 0 (0.336046) |  | 0 (0.469596) |  | -0.840896 (-0.828666) | -0.771105 (-0.797063) | -0.840896 (-0.876978) | -0.917004 (-0.886862) | 0 (0.462035) | -1.29684 (-1.91947) |
| `1010` | -1.18921 |  | 0 (0.304463) |  | 0 (0.438544) |  | -0.840896 (-0.871611) | -0.840896 (-0.830333) | -0.917004 (-0.907391) | -0.917004 (-0.928074) | 0 (0.372396) | -1.29684 (-2.49217) |
| `1011` | -1.29684 |  | 0 (0.273394) |  | 0 (0.407017) |  | -0.917004 (-0.913924) | -0.840896 (-0.860907) | -0.917004 (-0.933347) | -1 (-0.962708) | 0 (0.270543) | -1.29684 (-3.55843) |
| `1100` | nan |  |  |  |  |  |  |  |  |  |  |  |
| `1101` | -0.771105 |  | 0 (0.462502) |  | 0 (0.585968) |  | 0 (-0.656872) | 0 (-0.647572) | 0 (-0.72451) | 0 (-0.696928) | 0 (0.717141) | -1 (-0.971815) |
| `1110` | -0.840896 |  | 0 (0.431324) |  | 0 (0.558297) |  | 0 (-0.699185) | 0 (-0.686284) | -0.771105 (-0.765642) | -0.771105 (-0.745241) | 0 (0.666795) | -1.09051 (-1.11765) |
| `1111` | -0.917004 |  | 0 (0.399715) |  | 0 (0.529608) |  | -0.771105 (-0.742131) | 0 (-0.724477) | -0.840896 (-0.805314) | -0.771105 (-0.793783) | 0 (0.608201) | -1.29684 (-1.30513) |

`pow(x, y)`, x the row and y the column:

| x \ y | 1 | 1.09051 | 1.18921 | 1.29684 | 0 | 0.771105 | 0.840896 | 0.917004 | -1 | -1.09051 | -1.18921 | -1.29684 | -0.771105 | -0.840896 | -0.917004 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) |
| 1.09051 | 1.09051 (1.09051) | 1.09051 (1.09909) | 1.09051 (1.10853) | 1.09051 (1.11892) | 1 (1) | 1.09051 (1.06909) | 1.09051 (1.07558) | 1.09051 (1.08269) | 0.917004 (0.917004) | 0.917004 (0.909841) | 0.917004 (0.902094) | 0.917004 (0.89372) | 0.917004 (0.935372) | 0.917004 (0.929733) | 0.917004 (0.923622) |
| 1.18921 | 1.18921 (1.18921) | 1.18921 (1.20801) | 1.18921 (1.22884) | 1.29684 (1.25198) | 1 (1) | 1.18921 (1.14296) | 1.18921 (1.15687) | 1.18921 (1.17223) | 0.840896 (0.840896) | 0.840896 (0.827811) | 0.840896 (0.813773) | 0.771105 (0.798736) | 0.840896 (0.87492) | 0.840896 (0.864403) | 0.840896 (0.853078) |
| 1.29684 | 1.29684 (1.29684) | 1.29684 (1.32771) | 1.29684 (1.36221) | 1.29684 (1.40086) | 1 (1) | 1.18921 (1.22193) | 1.29684 (1.2443) | 1.29684 (1.26916) | 0.771105 (0.771105) | 0.771105 (0.753176) | 0 (0.734099) | 0 (0.713846) | 0.840896 (0.818376) | 0.771105 (0.803664) | 0.771105 (0.787921) |
| 0.771105 | 0.771105 (0.771105) | 0.771105 (0.753176) | 0 (0.734099) | 0 (0.713846) | 1 (1) | 0.840896 (0.818376) | 0.771105 (0.803664) | 0.771105 (0.787921) | 1.29684 (1.29684) | 1.29684 (1.32771) | 1.29684 (1.36221) | 1.29684 (1.40086) | 1.18921 (1.22193) | 1.29684 (1.2443) | 1.29684 (1.26916) |
| 0.840896 | 0.840896 (0.840896) | 0.840896 (0.827811) | 0.840896 (0.813773) | 0.771105 (0.798736) | 1 (1) | 0.840896 (0.87492) | 0.840896 (0.864403) | 0.840896 (0.853078) | 1.18921 (1.18921) | 1.18921 (1.20801) | 1.18921 (1.22884) | 1.29684 (1.25198) | 1.18921 (1.14296) | 1.18921 (1.15687) | 1.18921 (1.17223) |
| 0.917004 | 0.917004 (0.917004) | 0.917004 (0.909841) | 0.917004 (0.902094) | 0.917004 (0.89372) | 1 (1) | 0.917004 (0.935372) | 0.917004 (0.929733) | 0.917004 (0.923622) | 1.09051 (1.09051) | 1.09051 (1.09909) | 1.09051 (1.10853) | 1.09051 (1.11892) | 1.09051 (1.06909) | 1.09051 (1.07558) | 1.09051 (1.08269) |

#### `fixpnt<4,2>`

correctly rounded: sqrt 8 of 8, exp 16 of 16, log 7 of 7, exp2 16 of 16, log2 7 of 7, atan 16 of 16, tanh 16 of 16, erf 16 of 16, sin 16 of 16, cos 16 of 16, tan 16 of 16, pow 112 of 112

| encoding | value | sqrt | exp | log | exp2 | log2 | atan | tanh | erf | sin | cos | tan |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `0000` | 0 | 0 (0) | 1 (1) |  | 1 (1) |  | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 1 (1) | 0 (0) |
| `0001` | 0.25 | 0.5 (0.5) | 1.25 (1.28403) | -1.5 (-1.38629) | 1.25 (1.18921) | -2 (-2) | 0.25 (0.244979) | 0.25 (0.244919) | 0.25 (0.276326) | 0.25 (0.247404) | 1 (0.968912) | 0.25 (0.255342) |
| `0010` | 0.5 | 0.75 (0.707107) | 1.75 (1.64872) | -0.75 (-0.693147) | 1.5 (1.41421) | -1 (-1) | 0.5 (0.463648) | 0.5 (0.462117) | 0.5 (0.5205) | 0.5 (0.479426) | 1 (0.877583) | 0.5 (0.546302) |
| `0011` | 0.75 | 0.75 (0.866025) | 1.75 (2.117) | -0.25 (-0.287682) | 1.75 (1.68179) | -0.5 (-0.415037) | 0.75 (0.643501) | 0.75 (0.635149) | 0.75 (0.711156) | 0.75 (0.681639) | 0.75 (0.731689) | 1 (0.931596) |
| `0100` | 1 | 1 (1) | 1.75 (2.71828) | 0 (0) | 1.75 (2) | 0 (0) | 0.75 (0.785398) | 0.75 (0.761594) | 0.75 (0.842701) | 0.75 (0.841471) | 0.5 (0.540302) | 1.5 (1.55741) |
| `0101` | 1.25 | 1 (1.11803) | 1.75 (3.49034) | 0.25 (0.223144) | 1.75 (2.37841) | 0.25 (0.321928) | 1 (0.896055) | 0.75 (0.848284) | 1 (0.9229) | 1 (0.948985) | 0.25 (0.315322) | 1.75 (3.00957) |
| `0110` | 1.5 | 1.25 (1.22474) | 1.75 (4.48169) | 0.5 (0.405465) | 1.75 (2.82843) | 0.5 (0.584963) | 1 (0.982794) | 1 (0.905148) | 1 (0.966105) | 1 (0.997495) | 0 (0.0707372) | 1.75 (14.1014) |
| `0111` | 1.75 | 1.25 (1.32288) | 1.75 (5.7546) | 0.5 (0.559616) | 1.75 (3.36359) | 0.75 (0.807355) | 1 (1.05165) | 1 (0.941376) | 1 (0.986672) | 1 (0.983986) | -0.25 (-0.178246) | -2 (-5.52038) |
| `1000` | -2 |  | 0.25 (0.135335) |  | 0.25 (0.25) |  | -1 (-1.10715) | -1 (-0.964028) | -1 (-0.995322) | -1 (-0.909297) | -0.5 (-0.416147) | 1.75 (2.18504) |
| `1001` | -1.75 |  | 0.25 (0.173774) |  | 0.25 (0.297302) |  | -1 (-1.05165) | -1 (-0.941376) | -1 (-0.986672) | -1 (-0.983986) | -0.25 (-0.178246) | 1.75 (5.52038) |
| `1010` | -1.5 |  | 0.25 (0.22313) |  | 0.25 (0.353553) |  | -1 (-0.982794) | -1 (-0.905148) | -1 (-0.966105) | -1 (-0.997495) | 0 (0.0707372) | -2 (-14.1014) |
| `1011` | -1.25 |  | 0.25 (0.286505) |  | 0.5 (0.420448) |  | -1 (-0.896055) | -0.75 (-0.848284) | -1 (-0.9229) | -1 (-0.948985) | 0.25 (0.315322) | -2 (-3.00957) |
| `1100` | -1 |  | 0.25 (0.367879) |  | 0.5 (0.5) |  | -0.75 (-0.785398) | -0.75 (-0.761594) | -0.75 (-0.842701) | -0.75 (-0.841471) | 0.5 (0.540302) | -1.5 (-1.55741) |
| `1101` | -0.75 |  | 0.5 (0.472367) |  | 0.5 (0.594604) |  | -0.75 (-0.643501) | -0.75 (-0.635149) | -0.75 (-0.711156) | -0.75 (-0.681639) | 0.75 (0.731689) | -1 (-0.931596) |
| `1110` | -0.5 |  | 0.5 (0.606531) |  | 0.75 (0.707107) |  | -0.5 (-0.463648) | -0.5 (-0.462117) | -0.5 (-0.5205) | -0.5 (-0.479426) | 1 (0.877583) | -0.5 (-0.546302) |
| `1111` | -0.25 |  | 0.75 (0.778801) |  | 0.75 (0.840896) |  | -0.25 (-0.244979) | -0.25 (-0.244919) | -0.25 (-0.276326) | -0.25 (-0.247404) | 1 (0.968912) | -0.25 (-0.255342) |

`pow(x, y)`, x the row and y the column:

| x \ y | 0 | 0.25 | 0.5 | 0.75 | 1 | 1.25 | 1.5 | 1.75 | -2 | -1.75 | -1.5 | -1.25 | -1 | -0.75 | -0.5 | -0.25 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.25 | 1 (1) | 0.75 (0.707107) | 0.5 (0.5) | 0.25 (0.353553) | 0.25 (0.25) | 0.25 (0.176777) | 0 (0.125) | 0 (0.0883883) | 1.75 (16) | 1.75 (11.3137) | 1.75 (8) | 1.75 (5.65685) | 1.75 (4) | 1.75 (2.82843) | 1.75 (2) | 1.5 (1.41421) |
| 0.5 | 1 (1) | 0.75 (0.840896) | 0.75 (0.707107) | 0.5 (0.594604) | 0.5 (0.5) | 0.5 (0.420448) | 0.25 (0.353553) | 0.25 (0.297302) | 1.75 (4) | 1.75 (3.36359) | 1.75 (2.82843) | 1.75 (2.37841) | 1.75 (2) | 1.75 (1.68179) | 1.5 (1.41421) | 1.25 (1.18921) |
| 0.75 | 1 (1) | 1 (0.930605) | 0.75 (0.866025) | 0.75 (0.805927) | 0.75 (0.75) | 0.75 (0.697954) | 0.75 (0.649519) | 0.5 (0.604446) | 1.75 (1.77778) | 1.75 (1.65441) | 1.5 (1.5396) | 1.5 (1.43276) | 1.25 (1.33333) | 1.25 (1.24081) | 1.25 (1.1547) | 1 (1.07457) |
| 1 | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) | 1 (1) |
| 1.25 | 1 (1) | 1 (1.05737) | 1 (1.11803) | 1.25 (1.18218) | 1.25 (1.25) | 1.25 (1.32171) | 1.5 (1.39754) | 1.5 (1.47772) | 0.75 (0.64) | 0.75 (0.676718) | 0.75 (0.715542) | 0.75 (0.756593) | 0.75 (0.8) | 0.75 (0.845897) | 1 (0.894427) | 1 (0.945742) |
| 1.5 | 1 (1) | 1 (1.10668) | 1.25 (1.22474) | 1.25 (1.3554) | 1.5 (1.5) | 1.75 (1.66002) | 1.75 (1.83712) | 1.75 (2.0331) | 0.5 (0.444444) | 0.5 (0.491859) | 0.5 (0.544331) | 0.5 (0.602401) | 0.75 (0.666667) | 0.75 (0.737788) | 0.75 (0.816497) | 1 (0.903602) |
| 1.75 | 1 (1) | 1.25 (1.15016) | 1.25 (1.32288) | 1.5 (1.52152) | 1.75 (1.75) | 1.75 (2.01279) | 1.75 (2.31503) | 1.75 (2.66267) | 0.25 (0.326531) | 0.5 (0.375564) | 0.5 (0.431959) | 0.5 (0.496824) | 0.5 (0.571429) | 0.75 (0.657236) | 0.75 (0.755929) | 0.75 (0.869442) |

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
  every type's evaluations per second rose; the cost table is from the new run.
- **#2290**, 2026-12-20, fixed #2286: `takum_log`'s `exp`, `log` and `pow` families are correctly
  rounded in the log domain.
- **#2282**, 2026-12-21, phase 2 in three parts (the user's decision). This first part adds
  `exp2`, `log2`, `atan`, `tanh` and `erf`, and the exact reference that lets `takum_log` and
  `lns` into the classes past 32 bits. The 48- and 64-bit domains narrowed to `takum_log`'s
  range with it, and every table was recomputed from the new baseline. Next: `sin`, `cos` and
  `tan` on the full class domain, with inputs next to the multiples of pi/2, so that a type
  whose argument reduction is wrong shows it; then `pow`, with x next to 1 and |y| large.
  Before it merged, two questions from readers changed the figures: `cfloat` looked missing
  from the 32- and 64-bit figures (the native line, drawn after it, covered it exactly; the
  natives are now wide bands underneath), and the logarithmic types seemed to peak at x = -38
  on `exp` (a bin of one sample). `exp` and `exp2` now also draw 256 inputs uniform in x, which
  moved their summaries: more of their inputs lie at large |x|, where the tapered types have
  fewer bits, so on `exp` and `exp2` the posit and the takums lose up to 0.9 digits to 64 bits
  and the posit 2.8 to 5.2 at 128 and 256 bits, and `double` `exp2` shows one result of glibc's
  not correctly rounded.
- **#2282 part 2**, 2026-12-21: `sin`, `cos` and `tan` on the whole class domain. The three
  functions come after the others in the benchmark's list, so the inputs of the eight before
  are the same draws: their accuracy is unchanged, and only their evaluations per second moved,
  by the noise of a run. Found: `takum_log` from 20 bits, `takum<64>` and `lns` past 32 bits
  reach `std::sin` through an inexact `double(x)` (#2294).
- **#2282 part 3**, 2026-12-21: `pow`, the first function of two arguments, with x next to 1
  and |y| large. It comes last in the list, so the other functions keep their inputs: their
  accuracy is unchanged, and the cost tables were refreshed from the new run, which moved them
  by its noise. Found: `bposit<64,6,5>` screens `pow`'s range through `double(x)` (#2299), and the
  multi-component types lose the bits of |y log x|.
- **#2294**, 2026-12-22, in three PRs (the user's decision): `takum` (#2301), `takum_log` (#2303)
  and `lns` (#2302) evaluate `atan`, `tanh`, `erf`, `sin`, `cos` and `tan` without a `double`
  that rounds x or the result: `takum` with the checked libm path and `efloat` behind it, as its
  `exp` and `log`; `takum_log` in the log domain, with the condition number of f in the margin;
  `lns` with every libm result checked against the error of `double(x)` (the user's decision:
  every unary function). Every row of these three families is now correctly rounded but `lns`
  `pow`. The baseline was retaken on main after it; only those rows changed in accuracy, and
  the cost tables were refreshed from the new run.
- **#2281**, 2026-12-23: `bposit<64,6,5>` `sqrt`, `cbrt` and the `exp` and `log` families gain a
  double-double stage between libm and quad-double, at an error budget of 2^-90 relative (the
  user's decisions: these ten functions, that budget). dd's own functions measure within 2^-104
  of the quad-double kernels, and a one-Newton-step dd `log` within 2^-100. The results are
  unchanged; `sqrt` is 4.9 times faster, `exp` 3.7 and `log` 10.4. The baseline was not retaken.
- **#2299**, 2026-12-24: `bposit<64,6,5>` `pow` screens its range with the quad-double product
  y log x that its evaluation uses, in place of y log2 `double(x)`, whose rounding of x - 1 |y|
  multiplied. Types exact in `double` keep the `double` screen. Its row goes from 9.0e15 ULPs
  and 99.7% correctly rounded to 0.50 ULP and 100%; the other rows are unchanged. The baseline
  was not retaken.
- **#2315**, 2026-12-25: the double-double stage of #2281 reaches `sin`, `cos`, `tan`, `asin`,
  `acos`, `atan`, `atan2` and `pow`. sin, cos and tan reduce once, exactly, and evaluate dd on
  the reduced argument rounded to dd, whose relative error near a zero of sin or cos is the
  result's; asin and acos form 1 - x and 1 + x exactly, as in quad-double. `pow`'s budget is
  2^-90 times 1 + |y log x|, since y multiplies the error of the dd log, and its range screen
  past `double` now uses that dd product, whose error |y log x| 2^-96 is far inside the
  screen's margin. The kernels measure within 2^-104 of quad-double, `pow` within 2^-100 times
  1 + |y log x|. The results are unchanged; the rates are in the cost bullet above. The baseline
  was not retaken.
- **#2316**, 2026-12-25: the double-double stage reaches the hyperbolic functions, `erf` and
  `erfc`, every function but `hypot`, `tgamma` and `lgamma`. The hyperbolic kernels repeat the
  quad-double forms in dd (`expm1` near 0, `log1p` of arguments that do not cancel, 1 - x and
  x - 1 exact). `erfc` takes the continued fraction from 2 instead of 3 in dd, since 1 - erf(x)
  loses 15 bits at 3, which put dd's `erfc` at 2^-88, past the 2^-90 budget. Two dd building
  blocks were rewritten for speed: `expm1` multiplies by 1/n! where dd's divides by n (6 times
  faster), and erf's series divides by a double (3 times faster). The kernels measure within
  2^-96 of quad-double (`erfc` in its tail, most within 2^-100). The results are unchanged;
  the rates are in the cost bullet above. The baseline was not retaken.
- **#2310**, 2026-12-25: `lns` `pow`, in a layout that fits a `double`, is evaluated in the log
  domain. log2|x| is exact from the encoding, so the result's exponent field is y k, rounded to
  the nearest integer: computed in `double` and taken when it is clear of a tie, exact ties
  (y a power of 2) to even, and `efloat` otherwise. It was libm's pow of `double(x)`, whose
  rounding |y| multiplied. `lns<32,24>` goes from 1.14 ULPs and 99.7% correctly rounded to 0.50
  ULP and 100%, `lns<40,30>` from 914 ULPs and 95.3% to the same, and every `lns` layout up to
  40 bits evaluates `pow` 5 to 24 times faster, the product of two doubles in place of libm's
  `pow`. The baseline was not retaken.
- **#2328**, 2026-12-27: the inputs reach the partial bottom binade of a domain. The draws took
  their exponents from ceil(log2 of the bottom), so a domain starting inside a binade was never
  sampled below its first power of 2: `lns<8,6>` to `lns<16,12>`, whose ranges start just above
  2^-1, 2^-2 and 2^-4 (2^-0.98 to 2^-3.9998), and every type of the 48- and 64-bit classes, whose domain starts at
  2^-183.94. `lns<8,6>` had no |x| below 1, and its `exp` and `exp2` drew 512 of their 576
  inputs. The rows whose bottom is a power of 2 draw the same inputs as before. The baseline is
  retaken whole, so it now holds the results and rates of #2281 to #2327: `bposit<64,6,5>` `pow`
  at 0.50 ULP (#2299), `lns<32,24>` and `lns<40,30>` `pow` at 0.50 ULP (#2310), the double-double
  stage of `bposit<64,6,5>` and the faster b-posit conversion (#2327). The digits tables are
  unchanged to the tenth of a digit; `double` and `cfloat<64,11>` `tanh` moved from 91.3% to
  90.9% correctly rounded, with the new inputs at the bottom of the domain. The cost tables and
  the figures are from the new run. A ctest, `mathlib_width_check`, now builds the narrow
  classes and compares their accuracy columns and the 4-bit tables with the committed baseline,
  on x86_64 Linux, where the baseline's libm is.

## Next steps

- `areal` and `dbns` math libraries, so that the classes include them.
