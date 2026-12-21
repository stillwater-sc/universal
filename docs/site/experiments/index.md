---
title: Experiments
description: Executable experiments that measure and visualize how a computation behaves, across Universal's number systems.
---

Executable experiments that measure how a computation behaves: where it loses accuracy,
how uncertainty propagates through it, and how different organizations of the same
mathematics compare. Each experiment is a program in the repository that asserts its own
findings and generates its results.

## Available Experiments

- [Tracing uncertainty through a computation: the quadratic formula](../experiments/ubox-trace-quadratic/) -- the uncertainty box of every intermediate result of a root of 3x^2 + 100x + 2 = 0, in areal and poxel tile intervals and valid, showing the step where the formula as written loses its digits and how the rearranged form keeps them ([interactive trace](/universal/demos/ubox_trace.html))
- [Math library accuracy and throughput across number systems](../experiments/mathlib-benchmark/) -- sqrt, exp and log in 56 types, from an 8-bit posit to a 2048-bit efloat, measured in evaluations per second and in decimal digits of accuracy against an MPFR-checked efloat reference, with an accuracy-against-throughput chart per function
- [Width, precision and accuracy: the elementary functions at equal width](../experiments/mathlib-width-classes/) -- `sqrt`, `exp`, `log`, `exp2`, `log2`, `atan`, `tanh` and `erf` compared only among types that spend the same number of bits, in 15 width classes from 4 to 256 bits including the embedded widths 10 to 48: precision across the range, accuracy in digits and in ULPs of the type, and evaluations per second, with a figure per class and an exhaustive table of the 4-bit types
