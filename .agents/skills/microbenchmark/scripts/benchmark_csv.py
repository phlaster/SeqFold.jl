#!/usr/bin/env python3
"""Manage docs/src/assets/comparison_benchmark.csv.

Actions:
  list     print the implementations/labels present in the CSV
  append   append rows from a fresh Chairmarks CSV under --label
  replace  replace all rows for --label with rows from a fresh CSV
  relabel  rename an existing implementation label in place
"""

import argparse
import csv

HEADER = ["length", "implementation", "operation", "mean_ms", "median_ms", "p90_ms", "p025_ms", "p975_ms"]
KEY = ["length", "implementation", "operation"]


def read_rows(path):
    try:
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh)
            if reader.fieldnames != HEADER:
                raise SystemExit(f"{path}: expected columns {HEADER}, got {reader.fieldnames}")
            rows = [dict(r) for r in reader]
    except OSError as exc:
        raise SystemExit(f"cannot read {path}: {exc}") from exc
    for r in rows:
        r["length"] = str(int(r["length"]))
        r["mean_ms"] = str(float(r["mean_ms"]))
        r["median_ms"] = str(float(r["median_ms"]))
        r["p90_ms"] = str(float(r["p90_ms"]))
        r["p025_ms"] = str(float(r["p025_ms"]))
        r["p975_ms"] = str(float(r["p975_ms"]))
        if r["operation"] not in ("tm", "fold"):
            raise SystemExit(f"{path}: unexpected operation {r['operation']!r}")
    return rows


def write_rows(path, rows):
    seen = set()
    for r in rows:
        k = tuple(r[c] for c in KEY)
        if k in seen:
            raise SystemExit(f"duplicate row key {k}")
        seen.add(k)
    try:
        with open(path, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=HEADER)
            writer.writeheader()
            writer.writerows(rows)
    except OSError as exc:
        raise SystemExit(f"cannot write {path}: {exc}") from exc


def load_bench(path, label):
    rows = read_rows(path)
    if not rows:
        raise SystemExit(f"{path}: no rows")
    for r in rows:
        r["implementation"] = label
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("action", choices=["list", "append", "replace", "relabel"])
    ap.add_argument("--csv", default="docs/src/assets/comparison_benchmark.csv")
    ap.add_argument("--bench", help="fresh benchmark CSV (append/replace)")
    ap.add_argument("--label", help="implementation label (append/replace)")
    ap.add_argument("--from", dest="old", help="old label (relabel)")
    ap.add_argument("--to", dest="new", help="new label (relabel)")
    args = ap.parse_args()

    rows = read_rows(args.csv)

    if args.action == "list":
        counts = {}
        for r in rows:
            counts[r["implementation"]] = counts.get(r["implementation"], 0) + 1
        for label in sorted(counts):
            print(f"{counts[label]:3d} rows  {label}")
        return

    if args.action == "relabel":
        if not (args.old and args.new):
            raise SystemExit("relabel requires --from and --to")
        if args.old == args.new:
            raise SystemExit("--from and --to are identical")
        if not any(r["implementation"] == args.old for r in rows):
            raise SystemExit(f"label not found: {args.old}")
        if any(r["implementation"] == args.new for r in rows):
            raise SystemExit(f"target label already exists: {args.new}")
        for r in rows:
            if r["implementation"] == args.old:
                r["implementation"] = args.new
        write_rows(args.csv, rows)
        print(f"relabelled {args.old} -> {args.new} in {args.csv}")
        return

    if not (args.bench and args.label):
        raise SystemExit(f"{args.action} requires --bench and --label")
    fresh = load_bench(args.bench, args.label)
    if args.action == "replace":
        existing = [r for r in rows if r["implementation"] == args.label]
        if not existing:
            raise SystemExit(f"label not found: {args.label} (use append)")
        out = []
        inserted = False
        for r in rows:
            if r["implementation"] == args.label:
                if not inserted:
                    out.extend(fresh)
                    inserted = True
                continue
            out.append(r)
    else:  # append
        if any(r["implementation"] == args.label for r in rows):
            raise SystemExit(f"label already exists: {args.label} (use replace)")
        out = rows + fresh
    write_rows(args.csv, out)
    print(f"{args.action}ed {len(fresh)} rows for {args.label} in {args.csv}")


if __name__ == "__main__":
    main()
