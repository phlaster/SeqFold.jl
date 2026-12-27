#!/usr/bin/env python3
"""Recompute seqfold 0.10.2 Tm predictions against the experimental gold rows.

Usage (Python environment with seqfold installed):
    python test/benchmarks/tm_error_seqfold_residuals.py > test/benchmarks/tm_error_seqfold_residuals.tsv
"""
import csv
import importlib
import sys
from pathlib import Path

seqfold = importlib.import_module("seqfold")

root = Path(__file__).resolve().parent
infile = root / "tm_error_residuals.tsv"
writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
writer.writerow(["dataset", "table", "seq", "tm_exp", "tm_pred", "err"])
with open(infile, newline="") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["dataset"] not in ("Owczarzy2008", "Owczarzy2004"):
            continue
        seq = row["seq"]
        pred = seqfold.tm(seq)
        tm_exp = float(row["tm_exp"])
        err = pred - tm_exp
        writer.writerow([row["dataset"], row["table"], seq, row["tm_exp"], pred, err])
