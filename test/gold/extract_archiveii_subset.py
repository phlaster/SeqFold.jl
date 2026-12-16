#!/usr/bin/env python3
"""Extract a deterministic 20-tRNA subset of the ArchiveII benchmark.

Provenance:
  ArchiveII benchmark: Sloma & Mathews (2016), 3,380 sequences (<=512 nt),
  distributed in the Q1Fold Zenodo record 10.5281/zenodo.24330964,
  file `q1fold_data.zip` -> `data/RNAstralign/ArchiveII_512.csv`.
  Columns: id, sequence, dotbracket, family, length.

The full ArchiveII set is too large for the routine test suite, so this script
selects a deterministic, family-homogeneous subset: all tRNA entries with
length <= 80 nt, sorted by id, then evenly strided to 20 sequences.

Usage:
    python3 test/gold/extract_archiveii_subset.py ArchiveII_512.csv \
        > test/gold/archiveii_tRNA20.csv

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
    trna = sorted(
        (r for r in rows if r["family"] == "tRNA" and int(r["length"]) <= 80),
        key=lambda r: r["id"],
    )
    if len(trna) < 20:
        raise SystemExit(f"not enough tRNA sequences: {len(trna)}")
    step = len(trna) // 20
    selected = [trna[i * step] for i in range(20)]

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["id", "family", "length", "sequence", "dotbracket"])
    for r in selected:
        writer.writerow([r["id"], r["family"], r["length"], r["sequence"], r["dotbracket"]])


if __name__ == "__main__":
    main()
