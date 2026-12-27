# Math library benchmark by width class: the elementary functions at equal width

Compares number systems that spend the same number of bits (#2277). The 15 classes:
- **standard widths:** 4, 8, 16, 32, 64, 128 and 256 bits;
- **embedded widths:** 10, 12, 14, 20, 24, 28, 40 and 48 bits.

For each class it reports three things, plus what each costs:
- **width:** the class;
- **precision:** the digits of v / (0.5 ulp(v)) across each type's own range;
- **accuracy:** the digits of each result against an `efloat` reference, and the error in ULPs
  of the type itself, for `sqrt`, `exp` and `log` (#2277) and `exp2`, `log2`, `atan`, `tanh`,
  `erf`, `sin`, `cos`, `tan` and `pow` (#2282);
- **cost:** evaluations per second.

The write-up, with the method, the figures and what they show, is
[docs/experiments/mathlib-width-classes.md](../../../../docs/experiments/mathlib-width-classes.md).
The harness is the one the full mathlib benchmark uses
([../mathlib_benchmark.hpp](../mathlib_benchmark.hpp), #2164), and the types and their parameter
rules are in [../width_classes.hpp](../width_classes.hpp).

## Build and run

It is built with the mathlib benchmark, which is off by default and which no CI tier builds. The
CI_LITE build checks its narrow classes against the committed baseline instead
(`UNIVERSAL_BUILD_BENCHMARK_MATHLIB_CHECK`, on x86_64 Linux in an optimized build, where the
baseline's libm is): a change that moves an accuracy column of the 4-, 8- or 10-bit class, or a
cell of the 4-bit tables, fails `mathlib_width_check` until the baseline is retaken.

```bash
cmake -DUNIVERSAL_BUILD_BENCHMARK_MATHLIB=ON -DCMAKE_BUILD_TYPE=Release ..
cmake --build . --target accuracy_mathlib_width
./benchmark/accuracy/mathlib/width/accuracy_mathlib_width --csv baseline.csv --curves curves.csv \
    --precision precision.csv --table table4.md
```

| option | effect |
|---|---|
| `--width <n>` | only the class of n bits (repeatable) |
| `--type <text>`, `--family <text>` | only the types or families whose name contains the text (repeatable) |
| `--fn <name>` | only that function: `sqrt`, `exp`, `log`, `exp2`, `log2`, `atan`, `tanh`, `erf`, `sin`, `cos`, `tan` or `pow` (repeatable; default all) |
| `--samples <n>`, `--hard <n>` | inputs uniform in exponent (256) and near the hard cases (64) |
| `--linear <n>` | `exp` and `exp2` only: inputs uniform in x (256), so the far bins of their curves are not one or two samples |
| `--reps <n>` | timing repeats; the median is reported (5) |
| `--bins <n>`, `--points <n>` | bins of the accuracy curves (24) and points of the precision curves (48) |
| `--csv <file>` | the summary rows |
| `--curves <file>` | the worst and mean digits in each bin of the class domain |
| `--precision <file>` | the precision curve of each type |
| `--table <file>` | the exhaustive tables of the 4-bit class, as Markdown |
| `--list` | list the classes, their types and the types skipped, with the reason |

`plot.py` draws one figure per class from the three CSVs: precision, accuracy against the input
per function, and accuracy against cost. From the same build directory, one level below the
repository root:

```bash
python3 ../benchmark/accuracy/mathlib/width/plot.py . ../docs/img/experiments
```

## Files

| file | contents |
|---|---|
| `../width_classes.hpp` | the classes, the type aliases and their parameter rules |
| `register_class.hpp` | registers the parameterized families of one class, and the families skipped |
| `class_narrow.cpp` .. `class_256.cpp` | one translation unit per group of classes, with the fixed formats of each width |
| `width.cpp` | the driver: options, the class domain, the report and the CSVs |
| `baseline.txt`, `baseline.csv`, `curves.csv`, `precision.csv`, `table4.md` | the committed baseline: gcc 15.2 `-O3`, Intel Core i7-12700K |
| `plot.py` | the figures |
| `check/` | `mathlib_width_check`, a ctest (#2328): the driver with the narrow classes alone, its 4-, 8- and 10-bit accuracy columns and the 4-bit tables compared with the committed baseline |
