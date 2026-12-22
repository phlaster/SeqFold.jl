#!/usr/bin/env python3
"""Render docs/src/assets/comparison_benchmark.png from comparison_benchmark.csv.

Two subplots: one for tm, one for fold. Points: median time per call, in
seconds, log-log scale. Julia curves were measured with Chairmarks.jl
(scripts/bench_chairmarks.jl); Python curves with per-call wall-clock timing.
Medians are plotted instead of means because per-call times are right-skewed
(a few unusually slow calls, e.g. GC pauses, pull the mean up while most calls
stay fast).

Styles are assigned from the labels found in the CSV: the newest SeqFold.jl
version is the current dark-purple curve, SeqFold.jl 0.4.0 is the light-purple
pre-optimisation baseline, and Python seqfold 0.9.0/0.10.2 are the blue curves.
"""

import argparse
import csv
import re
from collections import OrderedDict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

REPO = Path(__file__).resolve().parents[4]
DEFAULT_CSV = REPO / "docs/src/assets/comparison_benchmark.csv"
DEFAULT_PNG = REPO / "docs/src/assets/comparison_benchmark.png"

JULIA_RUNTIME = "Julia 1.13.5"
PYTHON_RUNTIME = "Python 3.12"


def _ver_key(label):
    m = re.search(r"(\d+(?:\.\d+)+)", label)
    return tuple(int(p) for p in m.group(1).split(".")) if m else ()


def styles_for(implementations):
    julia = sorted([i for i in implementations if i.startswith("SeqFold.jl")], key=_ver_key)
    python = sorted([i for i in implementations if i.startswith("seqfold")], key=_ver_key)
    current = julia[-1] if julia else None
    styles = OrderedDict()
    py_colors = {"0.9.0": ("#7FB3E8", "s"), "0.10.2": ("#1D4ED8", "D")}
    for label in python:
        ver = label.split()[-1]
        color, marker = py_colors.get(ver, ("#6B7280", "d"))
        styles[label] = (color, marker, f"{label} ({PYTHON_RUNTIME})")
    for label in julia:
        if label == current:
            color, marker = "#7B2CBF", "o"
            suffix = f"{JULIA_RUNTIME}, batch, 1 thread" if "dev" in label else JULIA_RUNTIME
        elif _ver_key(label) == (0, 4, 0):
            color, marker = "#D8C8EE", "^"
            suffix = JULIA_RUNTIME
        elif _ver_key(label) == (0, 7, 0):
            color, marker = "#B9A4C9", "v"
            suffix = JULIA_RUNTIME
        else:
            color, marker = "#9CA3AF", "v"
            suffix = JULIA_RUNTIME
        styles[label] = (color, marker, f"{label} ({suffix})")
    return styles


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", default=str(DEFAULT_CSV))
    ap.add_argument("--png", default=str(DEFAULT_PNG))
    args = ap.parse_args()

    rows = OrderedDict()  # (implementation, operation) -> {length: (mean, median, p90)} seconds
    implementations = []
    with open(args.csv, newline="") as fh:
        for r in csv.DictReader(fh):
            impl = r["implementation"]
            if impl not in implementations:
                implementations.append(impl)
            key = (impl, r["operation"])
            rows.setdefault(key, {})[int(r["length"])] = (
                float(r["mean_ms"]) / 1000.0,
                float(r["median_ms"]) / 1000.0,
                float(r["p90_ms"]) / 1000.0,
            )

    styles = styles_for(implementations)
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.5), dpi=300, sharex=True)
    for ax, op in zip(axes, ("tm", "fold"), strict=True):
        for impl, (color, marker, legend) in styles.items():
            data = rows.get((impl, op))
            if not data:
                continue
            xs = sorted(data)
            median = [data[x][1] for x in xs]
            ax.plot(
                xs,
                median,
                color=color,
                marker=marker,
                markersize=6,
                markerfacecolor=color,
                markeredgecolor="white",
                markeredgewidth=0.5,
                linewidth=2,
                label=legend,
            )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([5, 10, 20, 40, 80, 160])
        ax.set_xticklabels(["5", "10", "20", "40", "80", "160"])
        ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel("Sequence length (nt)")
        ax.set_ylabel("Time per call (s)")
        ax.set_title(op)
        ax.grid(True, which="major", alpha=0.3)
        ax.grid(True, which="minor", alpha=0.15)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=10, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("SeqFold.jl vs seqfold: median time per call", fontsize=13)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(args.png)
    print("Wrote", args.png)


if __name__ == "__main__":
    main()
