# Math library benchmark: sqrt, exp and log across number systems

Measures the math library of 56 number systems on one scale (#2164):
- **throughput** in evaluations per second;
- **accuracy** in decimal digits, -log10 of the relative error against an `efloat` reference at
  the type's precision plus at least 128 bits;
- where the type defines it, the fraction of results that are **correctly rounded**.

The write-up, with the method, the charts and what the numbers show, is
[docs/experiments/mathlib-benchmark.md](../../../docs/experiments/mathlib-benchmark.md).

## Build and run

The benchmark is off by default and no CI tier builds it. It is a measurement, not a test.

```bash
cmake -DUNIVERSAL_BUILD_BENCHMARK_MATHLIB=ON -DCMAKE_BUILD_TYPE=Release ..
cmake --build . --target accuracy_mathlib
./benchmark/accuracy/mathlib/accuracy_mathlib --csv mathlib.csv --specials
```

| option | effect |
|---|---|
| `--type <text>`, `--family <text>` | only the types or families whose name contains the text (repeatable) |
| `--fn sqrt\|exp\|log` | only that function (repeatable) |
| `--samples <n>`, `--hard <n>` | inputs uniform in exponent (256) and near the hard cases (64) |
| `--reps <n>` | timing repeats; the median is reported (5) |
| `--csv <file>` | also write the rows as CSV |
| `--specials` | also report what the special values produce |
| `--list` | list the types |

`plot.py` draws accuracy against throughput, one chart per function, from the CSV. From the same
build directory, one level below the repository root:

```bash
python3 ../benchmark/accuracy/mathlib/plot.py mathlib.csv ../docs/img/experiments
```

## Files

| file | contents |
|---|---|
| `mathlib_benchmark.hpp` | the harness: exact conversion to the reference, input sampling, timing, the correctly rounded check, special values |
| `aliases.hpp` | `posit8`..`posit256`, `takum8`..`takum32`, `takum_log8`..`takum_log32`, `lns8`..`lns32` as decided on #2164 |
| `native_fixpnt.cpp` .. `hfloat.cpp` | one translation unit per family; each `add<T>()` line is one type |
| `mathlib.cpp` | the driver: options, the table, the CSV |
| `baseline.txt`, `baseline.csv` | the committed baseline: gcc 15.2 `-O3`, Intel Core i7-12700K |
| `plot.py` | the charts |
| `width_classes.hpp`, `width/` | the width-class benchmark (#2277): the same functions compared at equal width, in 15 classes from 4 to 256 bits ([width/README.md](width/README.md)) |

Adding a number system is one `add<T, Kind, Step>("family", "name")` line: `Kind` says how its
values reach the reference (binary, decimal or logarithmic), and `Step` says how its neighbouring
encodings are found for the correctly rounded count. Adding a function is described in the
write-up, under "Running it".
