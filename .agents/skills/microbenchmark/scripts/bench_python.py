#!/usr/bin/env python3
"""Measure seqfold Python per-call runtime for tm/fold.

Usage:
  python bench_python.py <label> <out.csv>

Protocol: 100 random DNA sequences per length (random.Random(12345)),
5-640 nt; one timed call per sequence after warm-up. Columns match the Julia
Chairmarks CSV format, including the 2.5% and 97.5% quantiles.
"""

import csv
import importlib
import random
import statistics
import sys
import time

seqfold = importlib.import_module("seqfold")

LENGTHS = [5, 10, 20, 40, 80, 160, 320, 640]
NSEQS = 100
BASE = "ACGT"


def quantile(xs, q):
    ys = sorted(xs)
    pos = (len(ys) - 1) * q
    lo = int(pos)
    hi = min(lo + 1, len(ys) - 1)
    return ys[lo] + (ys[hi] - ys[lo]) * (pos - lo)


def make_seqs(rng, length, n):
    return ["".join(rng.choice(BASE) for _ in range(length)) for _ in range(n)]


def measure(fn, seqs):
    # warm up one call, then one timed call per fresh sequence
    fn(seqs[0])
    samples_ms = []
    for seq in seqs:
        t0 = time.perf_counter()
        fn(seq)
        samples_ms.append((time.perf_counter() - t0) * 1e3)
    return {
        "mean_ms": statistics.mean(samples_ms),
        "median_ms": statistics.median(samples_ms),
        "p90_ms": quantile(samples_ms, 0.90),
        "p025_ms": quantile(samples_ms, 0.025),
        "p975_ms": quantile(samples_ms, 0.975),
    }


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: bench_python.py <label> <out.csv>")
    label, outfile = sys.argv[1], sys.argv[2]
    rng = random.Random(12345)
    try:
        with open(outfile, "w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow([
                "length", "implementation", "operation", "mean_ms",
                "median_ms", "p90_ms", "p025_ms", "p975_ms",
            ])
            for length in LENGTHS:
                seqs = make_seqs(rng, length, NSEQS)
                for op, fn in (("tm", seqfold.tm), ("fold", seqfold.fold)):
                    res = measure(fn, seqs)
                    writer.writerow([
                        length, label, op,
                        f"{res['mean_ms']:.10g}",
                        f"{res['median_ms']:.10g}",
                        f"{res['p90_ms']:.10g}",
                        f"{res['p025_ms']:.10g}",
                        f"{res['p975_ms']:.10g}",
                    ])
                    print(
                        f"done {label} {op} length={length} "
                        f"median_ms={res['median_ms']:.6g}",
                        flush=True,
                    )
    except OSError as exc:
        raise SystemExit(f"cannot write {outfile}: {exc}") from exc


if __name__ == "__main__":
    main()
