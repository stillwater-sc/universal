#!/usr/bin/env python3
# plot.py: one figure per width class from the width-class benchmark's CSVs (#2277)
#
# Usage: python3 plot.py [input directory] [output directory]
#   reads baseline.csv, curves.csv and precision.csv from the input directory (default: this
#   directory) and writes mathlib-width-<n>.png per class, except the tabulated 4-bit class
#
# A figure has a panel per function measured, plus three:
#   precision: digits of v / (0.5 ulp(v)) at the powers of 2 of each type's range, over the
#              class domain (shaded) and half its width on either side
#   one per function (sqrt, exp, log, exp2, log2, atan, tanh, erf, sin, cos, tan): the worst digits of accuracy
#              in each bin of the class domain; exp and exp2 are binned on x, pow on log2 x^y, the
#              others on log2 |x|
#   cost: median digits against evaluations per second, a marker per function
#   the legend
#
# Copyright (C) 2017 Stillwater Supercomputing, Inc.
# SPDX-License-Identifier: MIT
#
# This file is part of the universal numbers project, which is released under an MIT Open Source license.
import csv
import math
import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LOG10_2 = math.log10(2.0)

FAMILIES = [
    ("cfloat", "#2ca02c"),
    ("posit", "#d62728"),
    ("bposit", "#ff9896"),
    ("takum", "#9467bd"),
    ("takum_log", "#c5b0d5"),
    ("lns", "#e377c2"),
    ("fixpnt", "#8c564b"),
    ("native", "#1f77b4"),
    ("bfloat16", "#17becf"),
    ("multi-component", "#ff7f0e"),
]
STYLES = ["-", "--", ":", "-."]
# the functions in the order of the benchmark, a marker each for the cost panel
FUNCTIONS = ["sqrt", "exp", "log", "exp2", "log2", "atan", "tanh", "erf", "sin", "cos", "tan", "pow"]
MARKERS = {"sqrt": "o", "exp": "s", "log": "^", "exp2": "D", "log2": "v", "atan": "P", "tanh": "X", "erf": "*",
           "sin": "<", "cos": ">", "tan": "h", "pow": "p"}
LINEAR = {"exp", "exp2"}   # binned on x; pow on log2 x^y; the others on log2 |x|
UNDER = {"native", "bfloat16"}   # drawn first, wide and pale: a cfloat with the same results stays visible on top
SPARSE = 5                       # a bin with fewer samples is drawn as a faint marker, off the line


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def styles(types):
    """a colour by family and a line style per type within the family"""
    colors = dict(FAMILIES)
    seen = defaultdict(int)
    out = {}
    for fam, name in types:
        out[name] = (colors.get(fam, "#333333"), STYLES[seen[fam] % len(STYLES)])
        seen[fam] += 1
    return out


def draw_order(types):
    """the natives and bfloat16 first, so the lines drawn after them lie on top"""
    return [t for t in types if t[0] in UNDER] + [t for t in types if t[0] not in UNDER]


def line_kw(fam):
    if fam in UNDER:
        return dict(linewidth=4.0, alpha=0.45, solid_capstyle="round")
    return dict(linewidth=1.4)


def twins(types, curves):
    """name -> a legend note, for a native or bfloat16 whose curves match a cfloat's on all
    functions but at most two. A curve is the worst digits per bin: two types can share it and
    still differ in the fraction correctly rounded, which baseline.csv has"""
    pts = defaultdict(lambda: defaultdict(set))
    for r in curves:
        pts[r["type"]][r["function"]].add((r["bin_lo"], r["worst_digits"]))
    out = {}
    for fam, name in types:
        if fam not in UNDER or not pts[name]:
            continue
        for f2, other in types:
            if f2 != "cfloat":
                continue
            fns = [f for f in FUNCTIONS if f in pts[name] or f in pts[other]]
            differ = [f for f in fns if pts[name].get(f) != pts[other].get(f)]
            if len(differ) <= 2 and len(differ) < len(fns):
                out[name] = "wide: the same curves as " + other + ("" if not differ else ", except " + " and ".join(differ))
    return out


def shrink(path):
    """a palette PNG: the figures are line art, and 15 of them should not weigh megabytes"""
    try:
        from PIL import Image
    except ImportError:
        return
    with Image.open(path) as im:
        small = im.convert("RGB").quantize(colors=64, method=Image.Quantize.MEDIANCUT)
    small.save(path, optimize=True)


def plot_class(width, types, summary, curves, precision, out):
    st = styles(types)
    fns = [f for f in FUNCTIONS if any(r["function"] == f for r in summary)]
    panels = len(fns) + 3
    cols = 3
    rows = (panels + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(16, 4.75 * rows), squeeze=False)
    flat = [ax for row in axes for ax in row]
    ax_prec = flat[0]
    ax_fn = dict(zip(fns, flat[1:1 + len(fns)]))
    ax_cost = flat[1 + len(fns)]
    ax_legend = flat[2 + len(fns)]
    for ax in flat[3 + len(fns):]:
        ax.axis("off")

    # precision across the range
    prec = defaultdict(list)
    for r in precision:
        prec[r["type"]].append((float(r["log2_value"]) * LOG10_2, float(r["digits"])))
    # the class domain, shaded, and half its width on either side: where the types are compared
    dlo = float(summary[0]["domain_lo_log2"]) * LOG10_2
    dhi = float(summary[0]["domain_hi_log2"]) * LOG10_2
    half = 0.5 * (dhi - dlo)
    for fam, name in draw_order(types):
        pts = sorted(prec.get(name, []))
        if not pts:
            continue
        c, ls = st[name]
        ax_prec.plot([x for x, _ in pts], [y for _, y in pts], color=c, linestyle=ls, **line_kw(fam))
    ax_prec.set_xlim(dlo - half, dhi + half)
    ax_prec.set_ylim(bottom=0)
    ax_prec.axvspan(dlo, dhi, color="#dddddd", alpha=0.5, zorder=0)
    ax_prec.text(0.98, 0.97, "shaded: the class domain", transform=ax_prec.transAxes, ha="right", va="top", fontsize=7, color="#555555")
    ax_prec.set_xlabel("log10 of the value")
    ax_prec.set_ylabel("digits of v / (0.5 ulp)")
    ax_prec.set_title("precision across the range")

    # accuracy against the input, per function
    for fn, ax in ax_fn.items():
        by_type = defaultdict(list)
        for r in curves:
            if r["function"] != fn:
                continue
            mid = 0.5 * (float(r["bin_lo"]) + float(r["bin_hi"]))
            if fn not in LINEAR:   # binned on log2 |x|
                mid *= LOG10_2
            by_type[r["type"]].append((mid, float(r["worst_digits"]), int(r["samples"])))
        for fam, name in draw_order(types):
            pts = sorted(by_type.get(name, []))
            if not pts:
                continue
            c, ls = st[name]
            dense = [(x, y) for x, y, n in pts if n >= SPARSE]
            sparse = [(x, y) for x, y, n in pts if n < SPARSE]
            ax.plot([x for x, _ in dense], [y for _, y in dense], color=c, linestyle=ls, marker=".", markersize=3, **line_kw(fam))
            if sparse:
                ax.plot([x for x, _ in sparse], [y for _, y in sparse], color=c, linestyle="none", marker="o", markersize=3, alpha=0.3)
        ax.set_xlabel("x" if fn in LINEAR else ("log10 x^y" if fn == "pow" else "log10 |x|"))
        ax.set_ylabel("worst digits of accuracy in the bin")
        ax.set_title(fn + ("(x, y)" if fn == "pow" else "(x)") + " on the class domain")
        ax.text(0.98, 0.03, "faint: a bin of fewer than %d samples" % SPARSE, transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, color="#777777")

    # cost: median digits against evaluations per second, one marker per function
    for r in summary:
        rate = float(r["evals_per_s"])
        if rate <= 0:
            continue
        c, _ = st.get(r["type"], ("#333333", "-"))
        ax_cost.scatter([rate], [float(r["median_digits"])], color=c, marker=MARKERS.get(r["function"], "."), s=26, zorder=3)
        if r["function"] == fns[0]:
            ax_cost.annotate(r["type"], (rate, float(r["median_digits"])), textcoords="offset points", xytext=(4, 3), fontsize=6.5, color="#333333")
    ax_cost.set_xscale("log")
    ax_cost.set_xlabel("evaluations per second (higher is faster)")
    ax_cost.set_ylabel("median digits of accuracy")
    marks = [MARKERS[f] + " " + f for f in fns]
    half = (len(marks) + 1) // 2
    ax_cost.set_title("accuracy against cost\n" + ", ".join(marks[:half]) + "\n" + ", ".join(marks[half:]), fontsize=9)

    for ax in [ax_prec, ax_cost] + list(ax_fn.values()):
        ax.grid(True, alpha=0.25)

    # the legend panel
    ax_legend.axis("off")
    handles = []
    same = twins(types, curves)
    for fam, name in types:
        c, ls = st[name]
        kw = line_kw(fam) if fam in UNDER else dict(linewidth=2)
        h, = ax_legend.plot([], [], color=c, linestyle=ls, **kw)
        handles.append((h, name + (" (" + same[name] + ")" if name in same else "")))
    ax_legend.legend([h for h, _ in handles], [n for _, n in handles], loc="center", fontsize=9, frameon=False)

    domain = summary[0]
    lo, hi = float(domain["domain_lo_log2"]), float(domain["domain_hi_log2"])
    fig.suptitle("%d-bit class: %s on the domain 2^%.1f .. 2^%.1f, every type spending %d bits" % (width, ", ".join(fns), lo, hi, width))
    # the title above the panels: tight_layout lays the axes out under the rectangle given
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.35 / (4.75 * rows)))
    path = os.path.join(out, "mathlib-width-%d.png" % width)
    fig.savefig(path, dpi=80)
    plt.close(fig)
    shrink(path)
    print("wrote " + os.path.normpath(path))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    src = sys.argv[1] if len(sys.argv) > 1 else here
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, "..", "..", "..", "..", "docs", "img", "experiments")
    summary = read(os.path.join(src, "baseline.csv"))
    curves = read(os.path.join(src, "curves.csv"))
    precision = read(os.path.join(src, "precision.csv"))
    widths = sorted({int(r["width"]) for r in summary})
    for w in widths:
        rows = [r for r in summary if int(r["width"]) == w]
        types = []
        for r in rows:
            if (r["family"], r["type"]) not in types:
                types.append((r["family"], r["type"]))
        plot_class(w, types, rows,
                   [r for r in curves if int(r["width"]) == w],
                   [r for r in precision if int(r["width"]) == w], out)


if __name__ == "__main__":
    main()
