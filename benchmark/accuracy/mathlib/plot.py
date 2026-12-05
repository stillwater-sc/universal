#!/usr/bin/env python3
# plot.py: accuracy against throughput, one chart per function, from the mathlib benchmark's CSV (#2164)
#
# Usage: python3 plot.py [baseline.csv] [output directory]
#   writes mathlib-sqrt.png, mathlib-exp.png and mathlib-log.png
#
# Copyright (C) 2017 Stillwater Supercomputing, Inc.
# SPDX-License-Identifier: MIT
#
# This file is part of the universal numbers project, which is released under an MIT Open Source license.
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FLOOR = 0.1   # the lowest median digits the log axis shows

FAMILIES = [
    ("native", "#1f77b4"),
    ("fixpnt", "#8c564b"),
    ("cfloat", "#2ca02c"),
    ("posit", "#d62728"),
    ("takum", "#9467bd"),
    ("lns", "#e377c2"),
    ("efloat", "#17becf"),
    ("multi-component", "#ff7f0e"),
    ("ereal", "#bcbd22"),
    ("decimal", "#7f7f7f"),
    ("hexadecimal", "#000000"),
]


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "baseline.csv")
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, "..", "..", "..", "docs", "img", "experiments")
    with open(src, newline="") as f:
        rows = list(csv.DictReader(f))
    colors = dict(FAMILIES)
    for fn in ("sqrt", "exp", "log"):
        fig, ax = plt.subplots(figsize=(11, 7.5))
        seen = set()
        for r in rows:
            if r["function"] != fn or float(r["evals_per_s"]) <= 0:
                continue
            fam = r["family"]
            x = float(r["evals_per_s"])
            digits = float(r["median_digits"])
            # a log axis has no 0: a median below FLOOR is drawn hollow at FLOOR, labelled with its value
            clipped = digits < FLOOR
            y = FLOOR if clipped else digits
            label = fam if fam not in seen else None
            seen.add(fam)
            color = colors.get(fam, "#333333")
            if clipped:
                ax.scatter([x], [y], facecolors="none", edgecolors=color, s=28, label=label, zorder=3)
            else:
                ax.scatter([x], [y], color=color, s=28, label=label, zorder=3)
            text = r["type"] + (" (median %.2f, clipped)" % digits if clipped else "")
            ax.annotate(text, (x, y), textcoords="offset points", xytext=(4, 3), fontsize=6.5, color="#333333")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("evaluations per second (higher is faster)")
        ax.set_ylabel("median decimal digits of accuracy (higher is more accurate)")
        ax.set_title(fn + ": accuracy against throughput, every number system")
        ax.grid(True, which="both", alpha=0.25)
        order = [f for f, _ in FAMILIES if f in seen]
        handles, labels = ax.get_legend_handles_labels()
        lookup = dict(zip(labels, handles))
        ax.legend([lookup[f] for f in order], order, loc="upper right", fontsize=8)
        fig.tight_layout()
        path = os.path.join(out, "mathlib-" + fn + ".png")
        fig.savefig(path, dpi=110)
        plt.close(fig)
        print("wrote " + os.path.normpath(path))


if __name__ == "__main__":
    main()
