#!/usr/bin/env python3
"""Select a deterministic compact core subset of the Ke 2025 Array Melt table.

Up to 64 sequences per Series (all rows for series with fewer than 64), chosen
by evenly spaced positions after sorting by sequence_5to3. This keeps all loop/
mismatch/bulge contexts represented in routine CI without leaking sequence
identity across split groups (each sequence appears once).

Usage:
    python3 test/gold/layer6_dna_hairpin/extract/select_ke2025_core.py \
        test/gold/layer6_dna_hairpin/data/ke2025_array_melt.tsv \
        > test/gold/layer6_dna_hairpin/data/ke2025_array_melt_core.tsv
"""

import csv
import sys

TARGET_PER_SERIES = 64


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: select_ke2025_core.py FULL_TSV")
    with open(sys.argv[1], newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)
        header = reader.fieldnames
    if header is None:
        raise SystemExit("missing TSV header")
    if len(rows) != 27732:
        raise SystemExit(f"expected 27732 full rows, got {len(rows)}")

    by_series = {}
    for idx, row in enumerate(rows):
        by_series.setdefault(row["series"], []).append((idx, row))
    selected = []
    for series in sorted(by_series):
        items = sorted(by_series[series], key=lambda x: (x[1]["sequence_5to3"], x[0]))
        n = len(items)
        if n <= TARGET_PER_SERIES:
            chosen = items
        else:
            # include positions spanning the sorted range, including both ends
            indices = sorted({round(i * (n - 1) / (TARGET_PER_SERIES - 1)) for i in range(TARGET_PER_SERIES)})
            if len(indices) != TARGET_PER_SERIES:
                raise SystemExit(f"core selection produced {len(indices)} rows for {series}")
            chosen = [items[i] for i in indices]
        selected.extend(chosen)
    selected.sort(key=lambda x: x[0])
    print("\t".join(header))
    for _, row in selected:
        print("\t".join(row[c] for c in header))


if __name__ == "__main__":
    main()
