#!/usr/bin/env python3
"""Plot error histograms from test/benchmarks/tm_error_residuals.tsv."""
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
with open(root / "tm_error_residuals.tsv") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))
by = defaultdict(list)
for r in rows:
    by[r["dataset"]].append(float(r["err"]))
with open(root / "tm_error_seqfold_residuals.tsv") as f:
    sf_rows = list(csv.DictReader(f, delimiter="\t"))
by_seqfold = defaultdict(list)
for r in sf_rows:
    by_seqfold[r["dataset"]].append(float(r["err"]))

order = ["Owczarzy2008", "Owczarzy2004", "Bommarito2000"]
labels = {
    "Owczarzy2008": "Owczarzy 2008 (n=1270)",
    "Owczarzy2004": "Owczarzy 2004 (n=460)",
    "Bommarito2000": "Bommarito 2000 overhang/core (n=38)",
}
colors = {"Owczarzy2008": "#4C78A8", "Owczarzy2004": "#F58518", "Bommarito2000": "#54A24B"}
bins = [x / 2.0 for x in range(-14, 15)]

fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), sharex=True)
fig.suptitle("SeqFold vs seqfold Tm prediction error vs experimental ground truth", fontsize=13)
for ax, key in zip(axes, order, strict=True):
    vals = by[key]
    n = len(vals)
    bias = sum(vals) / n
    mae = sum(abs(v) for v in vals) / n
    rms = math.sqrt(sum(v * v for v in vals) / n)
    median = sorted(vals)[n // 2] if n % 2 else 0.5 * (sorted(vals)[n // 2 - 1] + sorted(vals)[n // 2])
    ax.hist(vals, bins=bins, color=colors[key], edgecolor="white", linewidth=0.5)
    if key in by_seqfold:
        sf_vals = by_seqfold[key]
        sf_mae = sum(abs(v) for v in sf_vals) / len(sf_vals)
        ax.hist(sf_vals, bins=bins, color="gray", alpha=0.5,
                edgecolor="black", linewidth=0.5,
                label=f"seqfold 0.10.2 default (MAE {sf_mae:.2f} °C)")
    ax.axvline(0.0, color="black", linestyle="--", linewidth=1, label="zero error")
    ax.axvline(median, color="red", linestyle=":", linewidth=1.8,
               label=f"median {median:+.2f} °C")
    ax.set_title(labels[key], fontsize=10)
    ax.set_xlabel("pred - experimental (°C)")
    ax.grid(axis="y", alpha=0.25)
    handles, legend_labels = ax.get_legend_handles_labels()
    legend_order = ([i for i, entry in enumerate(legend_labels) if not entry.startswith("seqfold")] +
                    [i for i, entry in enumerate(legend_labels) if entry.startswith("seqfold")])
    ax.legend(
        [handles[i] for i in legend_order], [legend_labels[i] for i in legend_order],
        loc="upper left", fontsize=6, title_fontsize=6,
        title=f"bias {bias:+.2f} °C\nMAE {mae:.2f} °C\nRMSE {rms:.2f} °C",
    )
axes[0].set_ylabel("count")
fig.tight_layout()
fig.savefig(root / ".." / ".." / "docs" / "src" / "assets" / "tm_error_histogram.png", dpi=160)
