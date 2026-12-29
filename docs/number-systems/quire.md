# Quire: Exact Accumulation for Reproducible Linear Algebra

## Why

The dot product is the most fundamental operation in numerical computing -- it underlies matrix multiplication, linear solvers, neural network inference, and signal processing. In IEEE-754 floating-point, every addition in a dot product introduces rounding error, and the result depends on the order of operations. Sum `a*b + c*d + e*f` in a different order and you get a different answer. This makes floating-point linear algebra *non-reproducible*: the same code on different hardware (or with different compiler flags) produces different results.

The quire is a super-accumulator that is wide enough to hold the exact sum of any number of posit products without *any* intermediate rounding. You multiply-and-accumulate as many times as you need, and only round once at the very end when converting back to a posit. The result is bit-exact, order-independent, and reproducible on every platform.

## What

`quire<nbits, es, capacity>` is a fixed-point super-accumulator:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `nbits` | `unsigned` | -- | Posit configuration width |
| `es` | `unsigned` | -- | Posit exponent bits |
| `capacity` | `unsigned` | 2 | Extra guard bits for accumulation headroom |

### Size

The quire is sized to hold the exact sum of products:
- Dynamic range: `2^es × (4×nbits - 8)` bits
- Total width: dynamic_range + capacity bits
- For `posit<32, 2>`: quire is ~512 bits wide
- For `posit<16, 1>`: quire is ~128 bits wide

### Key Properties

- **Exact accumulation**: no rounding between multiply-accumulate operations
- **Order-independent**: `a*b + c*d = c*d + a*b` always (unlike IEEE-754)
- **Single final rounding**: only rounds when converting quire → posit
- **Reproducible**: same result on every platform, every compiler, every time
- **Fixed-point internal**: radix point at midpoint of dynamic range

### Operations

- `quire += posit × posit` (fused multiply-accumulate)
- `quire -= posit × posit` (fused multiply-subtract)
- `posit = convert(quire)` (final rounding to posit)
- `quire.clear()` (reset to zero)

## How It Works

The quire is a fixed-point register wide enough to represent the exact sum of any number of products of posit values. The key insight is that the product of two `posit<nbits, es>` values has a bounded range and bounded precision, so a fixed-point accumulator of known width can hold the exact result.

The accumulation pipeline:
1. **Multiply** two posits to get an exact product (no rounding)
2. **Align** the product to the quire's fixed-point format
3. **Add** to the quire (exact integer addition, no rounding)
4. Repeat steps 1-3 for all terms
5. **Convert** the quire to a posit (single rounding at the end)

Because there is only one rounding step (at the very end), the result is:
- **Exact** for sums of products that fit in the posit range
- **Faithfully rounded** otherwise (within 1 ULP of the true result)
- **Order-independent** because addition in the fixed-point quire is associative

## How to Use It

### Include

```cpp
#include <universal/number/posit1/posit1.hpp>
using namespace sw::universal;
```

### Exact Dot Product

```cpp
using Posit = posit<32, 2>;
using Quire = quire<32, 2>;

Posit a[] = { Posit(1.0), Posit(1e-10), Posit(1e10), Posit(-1e10) };
Posit b[] = { Posit(1.0), Posit(1e10),  Posit(1.0),  Posit(1.0)  };

Quire q;
q.clear();
for (int i = 0; i < 4; ++i) {
    q += quire_mul(a[i], b[i]);
}

Posit result;
convert(q.to_value(), result);
// result = 2.0 exactly
// IEEE-754 would lose the 1.0 term due to catastrophic cancellation
```

### Reproducible Matrix Multiplication

```cpp
template<typename Posit, unsigned N>
void matmul_exact(const Posit A[N][N], const Posit B[N][N], Posit C[N][N]) {
    constexpr unsigned nbits = Posit::nbits;
    constexpr unsigned es = Posit::es;
    using Quire = quire<nbits, es>;

    for (unsigned i = 0; i < N; ++i) {
        for (unsigned j = 0; j < N; ++j) {
            Quire q;
            q.clear();
            for (unsigned k = 0; k < N; ++k) {
                q += quire_mul(A[i][k], B[k][j]);
            }
            convert(q.to_value(), C[i][j]);
        }
    }
    // C is bit-exact reproducible regardless of hardware or compiler
}
```

### Kahan-Like Summation (But Exact)

```cpp
// No need for Kahan compensated summation -- the quire is exact
using Posit = posit<32, 2>;
using Quire = quire<32, 2>;

Quire q;
q.clear();
Posit one(1.0);

// Sum 1.0 a million times: result is exactly 1,000,000
for (int i = 0; i < 1000000; ++i) {
    q += quire_mul(one, one);  // 1.0 * 1.0 = 1.0, accumulated exactly
}

Posit result;
convert(q.to_value(), result);
// result = 1000000.0 exactly
```

### As the Accumulator of a Linear-Algebra Library

`quire/accumulator.hpp`, included with the quire, defines five free functions for
`quire<T, capacity, LimbType>`. They cover every number type whose `fdp.hpp` provides
`quire_mul` and `quire_resolve`: posit, bposit, takum, cfloat, fixpnt, lns and dbns. The native
`quire<float>` and `quire<double>` get the same five functions from `native/fdp.hpp`,
which `quire/quire.hpp` includes.

| Function | Effect |
|---|---|
| `accumulator_clear(q)` | `q = 0` |
| `accumulator_assign(q, v)` | `q = v`, exactly |
| `accumulator_add_product(q, a, b)` | `q += a * b` (exact product for posit, bposit, takum, cfloat, fixpnt, float, double) |
| `accumulator_value(q, std::type_identity<R>{})` | rounds `q` to `R`, to nearest even |
| `accumulator_merge(q, other)` | `q += other`, exactly |

[MTL5](https://github.com/stillwater-sc/mtl5)'s `accumulator_traits` finds them by
argument-dependent lookup, so a quire is a valid accumulator for any MTL5 operation that
takes one. Neither library includes the other, and no bridge header is needed:

```cpp
using P = posit<32, 2>;
P d = mtl::dot<quire<P>, P>(x, y);                              // exact dot, one rounding
mtl::sparse::factorization::sparse_lu_solve<quire<P>>(A, x, b);  // factor and solve

double e = mtl::dot<quire<double>, double>(u, v);               // exact IEEE dot, one rounding
```

The product is exact for posit, bposit, takum, cfloat, fixpnt, float and double (for float and
double, subnormal operands included). The `quire_mul` of lns and dbns forms the product through `double` and rounds it, so with those types each term carries one product rounding. The accumulation of the products is exact either way.

`accumulator_value` rounds once when `R` is the element type, `float` or `double`. For `float` and `double` it rounds from the full quire, as `convert_to<R>()` does. Any other `R` is reached through the correctly rounded `double`, so it may round twice.

The element type must be exactly `T`. `accumulator_merge` combines the partial quires of a
split reduction exactly, so a parallel or distributed result doesn't depend on how the terms
were divided. With MTL5's thread pool, a `quire<double>` dot product gives the same bits at
any thread count, where a `double` or `long double` accumulator regroups the sum.

`quire_resolve` on `quire<float>` and `quire<double>` now rounds the same way as
`accumulator_value`, once and to nearest even; it used to truncate through `convert_to`.
A `quire<double>` is about 4226 bits (528 bytes), so each partial of a threaded reduction
carries one.

### Infinities and NaN

The accumulator has no encoding for a non-finite value, so the quire keeps one of three sticky
states beside it: +inf, -inf and NaN. They follow IEEE 754 (#2019):

| accumulated | quire state | `float`, `double`, `cfloat` resolve to |
|---|---|---|
| `1 + inf`, `inf + inf` | +inf | +inf |
| `-inf + (-inf)` | -inf | -inf |
| `inf + (-inf)` | NaN | NaN |
| a NaN term, or a product `inf * 0` | NaN | NaN |

- **Products:** `quire_mul` returns an infinity for `inf * x` with `x` nonzero, signed by the XOR of the signs. `inf * 0` and a NaN factor give NaN.
- **Stickiness:** once infinite, the quire ignores finite terms, but a later opposite infinity or NaN still turns it NaN. NaN stays NaN. An assignment, `clear()` or `load_bits()` starts the quire finite again.
- **Selectors:** `isinf()` is true only for an infinity, with `sign()` telling which; `isnan()` only for NaN; `isnar()` for any of the three.
- **Comparisons:** an infinite quire compares as that infinity. A NaN quire is unordered: every comparison is false, and `!=` is true.
- **Posit and bposit:** they have no infinities, so any non-finite state resolves to NaR, as before. lns and dbns have no infinity encoding either and resolve it to NaN.
- **Overflow:** a sum that carries out of the accumulator's top bit leaves the quire overflowed (`isoverflow()`), with the sum's sign. It resolves to +-maxpos in a type without infinities and to +-inf in one with them. With `QUIRE_THROW_ARITHMETIC_EXCEPTION` the addition also throws `quire_overflow`; the quire is overflowed when the exception is caught, not left holding the wrapped sum (#2107).

### `convert_to<T>()`

- **`float` and `double`** round once, to nearest even, from every bit of the accumulator.
- **An integer type** follows [the library's integer-cast rule](posit.md#integer-casts) (#2104, #2107): the value truncates toward zero; past the range, an infinity, or an overflowed sum saturates to +-`max()` (an unsigned type to `max() - 1`, and a negative value to 0); NaN gives the integer NaR, `min()` for a signed type and `max()` for an unsigned one. Before #2107 NaN gave 0 and a large negative value `min()`.
- **fixpnt** `quire_resolve` rounds to nearest even from the exact accumulator bits, at every width. A sum past the fixpnt's range saturates to maxpos / maxneg in both arithmetic modes: maxpos / maxneg is the best approximation of a sum the fixpnt cannot hold, and Modulo governs the fixpnt's own arithmetic, not the quire's. An overflowed or infinite quire saturates the same way, and a NaN quire gives 0 (#2107).
- **Another number type** of at most 64 bits goes through `double`, rounded to odd, which the type's own rounding then makes correct. That works for a type of at most 51 significand bits whose range lies inside double's (`quire_converts_through_double_v<T>`). Any other type does not compile: wider ones such as `cfloat<64,11>`, `posit<64,es>` and `fixpnt<64,r>`, longer-ranged ones such as `posit<32,6>` and `cfloat<32,12>`, and wrapping (`is_modulo`) ones such as a Modulo `fixpnt`, whose conversion from double would wrap a sum that must saturate. For those, use the type's `quire_resolve()`, which rounds from the accumulator, or `to_blocktriple()`.

## Problems It Solves

| Problem | How quire Solves It |
|---------|-----------------------|
| Dot product results depend on summation order | Quire accumulation is order-independent |
| Different hardware/compilers give different results | Single final rounding = bit-exact on all platforms |
| Catastrophic cancellation in sums of large and small products | Quire is wide enough to hold all terms exactly |
| Kahan summation is complex and still not exact | Quire is truly exact -- no compensated summation needed |
| BLAS libraries don't guarantee reproducibility | Quire-based BLAS is reproducible by construction |
| Iterative refinement needs accurate residual computation | Quire computes exact residuals |
