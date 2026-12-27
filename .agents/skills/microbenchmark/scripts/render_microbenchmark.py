#!/usr/bin/env python3
"""Render docs/src/assets/comparison_benchmark.png from comparison_benchmark.csv.

Two subplots (tm and fold) on log-log axes. Each latest implementation is shown
as a filled 95% quantile band (2.5-97.5% per-call times) rather than yield
points or lines. Only the latest SeqFold.jl and seqfold versions are plotted
(lengths 5-640 nt).
"""

import argparse
import csv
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
X_TICKS = [5, 10, 20, 40, 80, 160, 320, 640]


def styles_for(implementations):
    styles = OrderedDict()
    for label in implementations:
        if label.startswith("SeqFold.jl"):
            styles[label] = ("#7B2CBF", f"{label} ({JULIA_RUNTIME})")
        elif label.startswith("seqfold"):
            styles[label] = ("#1D4ED8", f"{label} ({PYTHON_RUNTIME})")
        else:
            styles[label] = ("#6B7280", label)
    return styles


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", default=str(DEFAULT_CSV))
    ap.add_argument("--png", default=str(DEFAULT_PNG))
    args = ap.parse_args()

    rows = OrderedDict()  # (implementation, operation) -> {length: (median, p025, p975)} seconds
    implementations = []
    try:
        with open(args.csv, newline="") as fh:
            for r in csv.DictReader(fh):
                impl = r["implementation"]
                if impl not in implementations:
                    implementations.append(impl)
                key = (impl, r["operation"])
                rows.setdefault(key, {})[int(r["length"])] = (
                    float(r["median_ms"]) / 1000.0,
                    float(r["p025_ms"]) / 1000.0,
                    float(r["p975_ms"]) / 1000.0,
                )
    except OSError as exc:
        raise SystemExit(f"cannot read {args.csv}: {exc}") from exc

    styles = styles_for(implementations)
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.5), dpi=300, sharex=True)
    for ax, op in zip(axes, ("tm", "fold"), strict=True):
        for impl, (color, legend) in styles.items():
            data = rows.get((impl, op))
            if not data:
                continue
            xs = sorted(data)
            lower = [data[x][1] for x in xs]
            upper = [data[x][2] for x in xs]
            ax.fill_between(xs, lower, upper, color=color, alpha=0.28, linewidth=0, label=legend)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks(X_TICKS)
        ax.set_xticklabels([str(x) for x in X_TICKS])
        ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel("Sequence length (nt)")
        ax.set_ylabel("Time per call (s)")
        ax.set_title(op)
        ax.grid(True, which="major", alpha=0.3)
        ax.grid(True, which="minor", alpha=0.15)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, fontsize=10, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle("SeqFold.jl vs seqfold: 95% quantile band (2.5–97.5%)", fontsize=13)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(args.png)
    print("Wrote", args.png)


if __name__ == "__main__":
    main()
