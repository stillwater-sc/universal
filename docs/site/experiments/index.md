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
