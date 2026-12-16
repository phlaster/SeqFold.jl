#!/usr/bin/env python3
"""Extract a deterministic 30-RNA subset of the ArchiveII benchmark.

Provenance:
  ArchiveII benchmark: Sloma & Mathews (2016), 3,380 sequences (<=512 nt),
  distributed in the Q1Fold Zenodo record 10.5281/zenodo.24330964,
  file `q1fold_data.zip` -> `data/RNAstralign/ArchiveII_512.csv`.
  Columns: id, sequence, dotbracket, family, length.

The full ArchiveII set is too large for the routine test suite, so this script
selects a deterministic subset: 20 tRNA entries with length <= 80 nt and 10
5S rRNA entries with length <= 120 nt (each group sorted by id and evenly
strided).

Usage:
    python3 test/gold/extract_archiveii_subset.py ArchiveII_512.csv \
        > test/gold/archiveii_subset30.csv

Output columns (CSV):
  id,family,length,sequence,dotbracket
"""
import csv
import sys


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: extract_archiveii_subset.py ArchiveII_512.csv")
    with open(sys.argv[1], newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    selected = []
    for family, max_len, count in [("tRNA", 80, 20), ("5S_rRNA", 120, 10)]:
        group = sorted(
            (r for r in rows if r["family"] == family and int(r["length"]) <= max_len),
            key=lambda r: r["id"],
        )
        if len(group) < count:
            raise SystemExit(f"not enough {family} sequences: {len(group)}")
        step = len(group) // count
        selected.extend(group[i * step] for i in range(count))

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["id", "family", "length", "sequence", "dotbracket"])
    for r in selected:
        writer.writerow([r["id"], r["family"], r["length"], r["sequence"], r["dotbracket"]])


if __name__ == "__main__":
    main()
