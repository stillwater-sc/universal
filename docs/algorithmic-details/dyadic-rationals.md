# Dyadic Rationals

The fact that every finite binary floating-point number can be represented exactly as a dyadic rational has profound implications for numerical computing. It gives us a way to distinguish the exact value stored in a floating-point number from the rounding errors introduced by arithmetic.

More importantly, it provides a foundation for exact arithmetic, reproducible computation, error analysis, and arbitrary-precision numerical algorithms.

## What is a dyadic rational?

A dyadic rational is a rational number whose denominator is a power of two:

$$
x=\frac{m}{2^k},\qquad m\in\mathbb Z,\quad k\in\mathbb N_0
$$

Equivalently, we can write:

$$
x=m\cdot 2^e,\qquad m,e\in\mathbb Z
$$

Every finite IEEE 754 binary floating-point value has exactly this form.

For example:

$$
0.625=\frac{5}{8}=5\cdot 2^{-3}
$$

Its binary representation is exactly:

$$
0.101_2=0.625_{10}
$$

By contrast, decimal `0.1` is not a dyadic rational. Its binary expansion is infinite, so it must be rounded to fit into a finite floating-point format.

## The critical distinction: representation versus arithmetic

Consider the floating-point expression:

```cpp
double a = 0.1;
double b = 0.2;
double c = a + b;
```

The variables `a`, `b`, and `c` each contain exact dyadic rational values.

However:

- `a` does not contain the exact mathematical value `1/10`.
- `b` does not contain the exact mathematical value `1/5`.
- The addition produces a rounded result, which is itself an exact dyadic rational.

For binary64, the exact stored value of `a` is:

$$
a=\frac{3602879701896397}{36028797018963968}
$$

This leads to an important observation:

**Floating-point numbers themselves are exact. Floating-point arithmetic generally is not.**

There is no uncertainty about the mathematical value represented by a given finite bit pattern. The uncertainty concerns how closely that value approximates the intended real number.

## Why this matters

### A. Exact recovery of floating-point values

Every finite binary floating-point number can be converted into an exact integer-and-exponent representation without losing information.

For example, a binary64 value can be decomposed into:

$$
x=(-1)^s M2^e
$$

where \(M\) is an integer significand.

This is useful for:

- Exact decimal conversion
- Lossless serialization
- Cross-platform numerical comparisons
- Debugging floating-point discrepancies

### B. Exact arithmetic is possible

If two floating-point values are interpreted as dyadic rationals, their sum and product can be computed exactly using sufficiently large integers.

Suppose:

$$
a=m_a2^{e_a},\qquad b=m_b2^{e_b}
$$

Then their exact product is:

$$
ab=(m_am_b)2^{e_a+e_b}
$$

And their exact sum, choosing \(e=\min(e_a,e_b)\), is:

$$
a+b=\left(m_a2^{e_a-e}+m_b2^{e_b-e}\right)2^e
$$

Neither operation requires rounding if the integer representation is allowed to grow.

There is an important asymmetry:

- Addition, subtraction, and multiplication of dyadic rationals produce dyadic rationals.
- Division does not necessarily produce a dyadic rational.

For example, \(1/2\) divided by \(3/2\) equals \(1/3\), which cannot be represented by a finite binary expansion.

### C. Exact accumulation and reproducible reductions

One particularly valuable application is exact summation.

Ordinary floating-point addition is not associative:

$$
\operatorname{fl}(\operatorname{fl}(a+b)+c)\ne\operatorname{fl}(a+\operatorname{fl}(b+c))
$$

For example, with binary64:

```cpp
double a = 1e16;
double b = -1e16;
double c = 1.0;

double x = (a + b) + c;  // 1.0
double y = a + (b + c);  // 0.0
```

But since every input is an exact dyadic rational, we can accumulate the exact mathematical sum of the stored inputs in a sufficiently wide integer accumulator, and round only once at the end.

This is the principle behind a Kulisch accumulator, or superaccumulator.

It enables:

- Order-independent summation
- Reproducible parallel reductions
- More accurate dot products
- Deterministic numerical results across different reduction trees

### D. Rigorous error analysis

Dyadic representations let us separate three different quantities:

1. The intended real number.
2. The exact dyadic value stored in memory.
3. The exact mathematical result of operating on those stored values.

The difference between quantities 1 and 2 is an input representation error.

The difference between the exact arithmetic result and the floating-point result is an arithmetic rounding error.

This separation is fundamental to validated numerics, interval arithmetic, and correctly rounded mathematical functions.

## An important limitation

Exact dyadic arithmetic does not automatically mean exact real-number arithmetic.

Consider:

$$
\frac{1}{10}+\frac{2}{10}=\frac{3}{10}
$$

The real-number result is exactly `0.3`.

But if the operands were first rounded to binary64, exact dyadic addition would recover the exact sum of those rounded inputs, not the original decimal rationals.

This distinction matters enormously when designing numerical algorithms.

## Implications for custom floating-point architectures

For work such as the Universal Numbers Library, dyadic representations suggest an especially interesting architecture:

- Finite floating-point inputs
  - `binary16`
  - `binary32`
  - `binary64`
  - custom formats
- Exact dyadic representation
  - \(m\cdot 2^e\)
- Integer significand + binary exponent
- Exact arithmetic core
  - Integer accumulation
  - products
  - normalization
- Single rounding to target format
  - `binary64`
  - `dd`
  - `qd`
  - adaptive precision

The significance is that you can postpone rounding until the algorithm actually requires a floating-point result.

This can be particularly valuable in dot products, polynomial evaluation, linear algebra, and numerical solvers. The tradeoff is that exact intermediate representations may require substantially more storage and computation.

One caveat: NaNs and infinities are not dyadic rationals, and signed zero requires separate representation metadata if its sign must be preserved.

## The deeper insight

Binary floating-point is not inherently approximate as a number representation. It is a finite subset of the exact rational numbers.

Approximation enters when:

- A real number is converted into that finite subset.
- An arithmetic result cannot be represented in the destination format.
- An algorithm deliberately discards information through rounding.

That distinction opens the door to a powerful design philosophy: compute exactly over the dyadic values you have, and round only when necessary.

For numerical computing, this shifts the central question from "How do I reduce floating-point error?" to "Where, and how often, must my algorithm actually round?"
