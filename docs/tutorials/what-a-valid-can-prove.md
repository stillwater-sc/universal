# What a valid can prove

A floating-point answer carries no record of how much of it is true. When `double` gets a computation wrong, it prints the wrong answer with all sixteen digits, and nothing in the result tells you so.

A [`valid`](../number-systems/valid.md) answers a different question. It does not give one number. It gives a set of reals that is **guaranteed** to hold the exact answer:
- The **width** of the set is the uncertainty of the answer: it counts the rounding, the cancellation and everything inherited from earlier steps.
- A **sign** is reported only when the whole set proves it.
- When a valid has lost all its information, it says so: the result is the whole circle of reals.

This tutorial runs nine classic computations in `double` and in `valid`, and reads what each enclosure says. The program is [`static/tapered/valid/api/showcase.cpp`](https://github.com/stillwater-sc/universal/blob/main/static/tapered/valid/api/showcase.cpp). Every claim it prints is checked, so it is also a regression test, and its output is the same with gcc and clang, with or without fused multiply-add.

```bash
cmake -DUNIVERSAL_BUILD_NUMBER_VALIDS=ON ..
make valid_showcase
./static/tapered/valid/valid_showcase
```

## How to read the output

Each line is one result:

```text
     valid<63,2>             (2.35120950487e-13, 2.35131358828e-13)  4 digits, positive, 25769803775 tiles
```

- **The box** is the set. A parenthesis is an open end, a bracket a closed one.
- **Digits** is the number of decimal digits the box knows: -log10 of its relative width, (hi - lo) / max(|lo|, |hi|). It is measured in long double, so a box narrower than long double can resolve shows as `18+ digits`. The output here is from x86-64 Linux; where long double is double (MSVC, macOS ARM64), such a box shows as `15+ digits`.
- **The sign** is negative, positive or zero only when every member of the box has it.
- **Tiles** is the width in the type's own lattice. `valid<n, es>` has `posit<n, es>` ends, each with an uncertainty bit, so a tile is either an exact posit or the open gap between two neighbouring posits. One tile is the best a type can say.

## 1. Rump's polynomial: a wrong answer, and a precision ladder

```text
1. Rump's polynomial: 333.75 b^6 + a^2 (11 a^2 b^2 - b^6 - 121 b^4 - 2) + 5.5 b^8 + a / (2b)
   at a = 77617, b = 33096. The exact value is -54767 / 66192 = -0.827396059946821...
     double                  -1.18059162072e+21
     valid<63,2>             (-3.96140812571e+28, 5.94211218869e+28)  0 digits, sign undecided, 18446743420874522625 tiles
     valid<127,2>            (-2147483646.83, 2147483649.17)  0 digits, sign undecided, 2^64 tiles or more
     valid<159,2>            (-0.827396059947, -0.827396059947)  18+ digits, negative, 3 tiles
```

The polynomial cancels terms near 10^36 to leave a value near 1. `double` returns -1.18e21: wrong by 21 orders of magnitude, with no sign of trouble.

The valid's result changes with the width:
- **64 and 128 bits:** the box holds the exact value but spans both signs. The valid is saying that this precision cannot answer the question.
- **160 bits:** the box is three tiles wide and proves the value negative. It knows at least 18 digits, all that long double can measure.

So the enclosure measures how much precision the computation needs. That is the accuracy question, answered by running the computation, not by an error analysis.

## 2. The Muller-Kahan recurrence: convergence to the wrong limit

```text
2. The Muller-Kahan recurrence x(n+1) = 111 - (1130 - 3000 / x(n-1)) / x(n), x(0) = 11/2, x(1) = 61/11.
   Exactly, x(n) = (6^(n+1) + 5^(n+1)) / (6^n + 5^n), which tends to 6. Rounding excites the
   other solution, which tends to 100.
     double x(5)             5.71332905246
     valid<63,2> x(5)        (5.71332905237, 5.71332905239)  11 digits, positive, 1923903 tiles
     double x(10)            5.86107848451
     valid<63,2> x(10)       (5.8609366653, 5.86096994346)  5 digits, positive, 4795887197503 tiles
     double x(15)            67.4723983647
     valid<63,2> x(15)       (-45.7709646129, 34.6110495334)  0 digits, sign undecided, 14559074873195184579 tiles
     double x(20)            99.9999627596
     valid<63,2> x(20)       the whole circle: every real and inf  2^64 tiles or more
```

`double` converges smoothly to 100, and convergence usually looks like evidence that an answer is right. The valid shows the instability instead:
- It loses about six digits every five steps.
- At n = 15 it excludes double's 67.47.
- By n = 20 it has lost everything, and says so with the whole circle.

## 3. The quadratic formula: which algorithm to use

```text
3. The smaller root of 3x^2 + 100x + 2 = 0, exactly -0.0200120144216...
   As written, r = (-b + sqrt(b^2 - 4ac)) / (2a) subtracts two numbers near 100.
   Rearranged, r = 2c / (-b - sqrt(b^2 - 4ac)) adds them instead.
     float as written        -0.0200119018555
     float rearranged        -0.0200120136142
     valid<15,2> as written  (-0.0833740234375, 0.0416870117188)  0 digits, sign undecided, 16385 tiles
     valid<15,2> rearranged  (-0.0200805664062, -0.0199584960938)  2 digits, negative, 7 tiles
     valid<31,2> as written  (-0.0200122199021, -0.0200119018555)  4 digits, negative, 1365 tiles
     valid<31,2> rearranged  (-0.0200120150112, -0.0200120140798)  7 digits, negative, 3 tiles
     valid<63,2> as written  (-0.0200120144216, -0.0200120144216)  14 digits, negative, 1367 tiles
     valid<63,2> rearranged  (-0.0200120144216, -0.0200120144216)  16 digits, negative, 3 tiles
```

Both forms are algebraically equal. Both `float` answers look plausible, and nothing shows that the first has lost three digits. The valids show it at every width:
- At 32 and 64 bits, the formula as written ends about 1365 tiles wide.
- At every width, the rearranged form ends at most 7 tiles wide, and 3 from 32 bits up.
- At 16 bits, the formula as written cannot even tell whether the root is negative.

The experiment [Tracing uncertainty through a computation](../experiments/ubox-trace-quadratic.md) follows the same root step by step, and finds the subtraction that loses the digits.

## 4. Absorption: an answer of 0 that should be 1

```text
4. (1e16 + 1) - 1e16, exactly 1.
     double                  0
     valid<63,2>             (0, 256)  0 digits, positive, 8070450532247928831 tiles
```

`double` absorbs the 1 into 1e16 and answers 0. The valid does not know the value either, but it excludes 0 and proves the answer positive. A `double` result of exactly 0 often decides a branch, such as a convergence test or a singularity check. The valid shows that such a decision would be wrong.

## 5. A near-singular determinant: the fifth digit

```text
5. det [[1.61803398875, 1], [1, 0.61803398875]] = 1.61803398875 * 0.61803398875 - 1,
   exactly 2.351265625e-13: the matrix is nearly singular.
     double                  2.35145236616e-13
     valid<31,2>             (-7.36117362976e-06, 1.17421150208e-05)  0 digits, sign undecided, 121372671 tiles
     valid<63,2>             (2.35120950487e-13, 2.35131358828e-13)  4 digits, positive, 25769803775 tiles
```

`double` prints twelve digits and gets the fifth one wrong. The input decimals are not exact in binary, and the cancellation magnifies that error. The valids give different verdicts:
- **valid<63,2>:** it holds the exact value, excludes double's, and proves the matrix non-singular.
- **valid<31,2>:** it cannot tell whether the matrix is singular at all.

## 6. Griewank's function: the wrong sign

```text
6. 1 - cos(x)^2 - 2x^2 / 4000 at x = 1e-8, exactly 9.995e-17 (sin(x)^2 less a small term).
     double                  -5e-20
     valid<63,2>             (9.53597911787e-17, 1.04033408559e-16)  1 digit, positive, 10995116277761 tiles
```

`cos(1e-8)` rounds to 1 in double, so `1 - cos(x)^2` is 0 and the result is negative. The valid's cosine encloses the true value, so the enclosure keeps the small positive difference and proves the sign. Here the valid knows only one digit, but it is the right one.

## 7. The projective circle: division through zero

```text
7. Division through zero. Ordinary interval arithmetic has two infinities; the projective circle
   has one, so 1 / [-1, 1] is one set: |y| >= 1 and inf.
     interval<double>        1 / [-1, 1] = [-inf, inf], and 1 / that = [-inf, inf]
     valid<31,2> 1/x         [1, -1] through inf  2147483649 tiles
     valid<31,2> 1/(1/x)     [-1, 1]  0 digits, sign undecided, 2147483649 tiles

   Exceptional cases are sets, not errors:
     1 / 0                   the point at inf  1 tile
     0 / 0                   the whole circle: every real and inf  4294967296 tiles
     inf - inf               the whole circle: every real and inf  4294967296 tiles
     sqrt(-1)                the empty set  0 tiles
     sqrt(-1) + 1            the empty set  0 tiles
```

Ordinary interval arithmetic has no way to say "everything except (-1, 1)". It gives up with the whole line, and every later step inherits it. A valid lives on the projective circle, where -inf and +inf are one point:
- `1 / [-1, 1]` is the single set `[1, -1]`, running from 1 up through infinity and back to -1.
- Dividing again gives back `[-1, 1]`, where ordinary intervals stay at the whole line.

The cases that raise an exception or produce NaN in floating point are sets too:
- `1/0` is the point at infinity.
- `0/0` and `inf - inf` could be anything: the whole circle.
- `sqrt(-1)` has no real value: the empty set, which propagates through the rest of the computation.

Converted to an ordinary `interval<double>` with `to_interval`, a set through infinity becomes the whole line, which still encloses it.

## 8. The dependency problem: how a formula is written

```text
8. The dependency problem, x in [-1, 2]: x * x treats its two operands as independent.
     x * x                   [-2, 4]  0 digits, sign undecided, 2550136833 tiles
     square(x)               [0, 4]  0 digits, sign undecided, 1342177281 tiles
```

Every interval method has this limitation, and a valid is no exception. `x * x` multiplies two independent members of `[-1, 2]`, so it can reach -2. `square(x)` knows both operands are the same x and gives the true range, `[0, 4]`. Both are correct enclosures, but one is tighter. The width of an enclosure measures the algorithm as well as the arithmetic, which is why section 3 can rank two algebraically equal formulas.

## 9. The BBP series: bounding what a sum leaves out

```text
9. The remainder of the BBP series for pi after 15 terms, exactly 9.109012415e-22.
     double pi - sum         0
     double, summed          9.1090124152e-22
     valid<15,3>             (6.35274710441e-22, 1.27054942088e-21)  0 digits, positive, 3 tiles
     valid<31,2>             (9.09898673808e-22, 9.11553035033e-22)  2 digits, positive, 1 tile
```

The Bailey-Borwein-Plouffe series converges to pi, gaining about 1.2 digits per term. How much is left after 15 terms?
- **pi minus the partial sum,** in double, is 0. The remainder is about half a million times smaller than the spacing of doubles near pi, so the subtraction cancels it completely.
- **Summing the terms directly,** double gets 9.109e-22. That is right, but it is the sum of the terms from 15 to 40. Nothing in the number accounts for the infinitely many terms after them.
- **The valid** sums the same terms, then adds the set `[0, bound]` for all the terms after k = 40. Its box holds the whole infinite remainder. A valid of 16 bits, `valid<15,3>`, already proves the remainder positive and below 1.3e-21, and 32 bits pin it to within 1%.

A truncated series is an approximation that floating point cannot bound. An enclosure can, because a set can stand in for everything the computation left out.

## What this means for an accuracy question

To find out whether an answer can be trusted, run the computation in a valid:
- **A narrow box** is a certificate. The answer is right to the digits it reports, and its sign is proven.
- **A wide box** names the problem. Look for the step where it widens, and change that step.
- **A box that spans zero, or the whole circle,** means this precision cannot answer the question. Rump's polynomial shows how to find the width that can: increase it until the box closes.

None of this needs an error analysis done by hand. The enclosure carries the analysis through the computation. The [valid number system page](../number-systems/valid.md) lists the full set of operations, and the tutorial [A real with an uncertainty bit](a-real-with-uncertainty.md) covers the same ideas for areal and poxel tiles.
