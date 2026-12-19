#!/usr/bin/env python3
"""Extract a deterministic, length-stratified extended ArchiveII benchmark.

Provenance is the same as `extract_archiveii_subset.py`: ArchiveII benchmark
(Sloma & Mathews, 2016), Q1Fold Zenodo record 10.5281/zenodo.24330964,
`q1fold_data.zip` -> `data/RNAstralign/ArchiveII_512.csv`.

Unlike the routine 80-RNA subset and the 125-RNA heavy subset, this benchmark
covers every standard ArchiveII family and stratifies each family across its
available length range. It is a standalone validation set; the small subset
remains the routine regression gate.

Usage:
    python3 test/gold/layer3_structure/extract/extract_archiveii_extended.py \
        ArchiveII_512.csv > test/gold/layer3_structure/data/archiveii_extended.csv
"""
import csv
import sys

SELECTION = {
    "tRNA": 30,
    "5S_rRNA": 40,
    "SRP": 40,
    "RNaseP": 35,
    "tmRNA": 35,
    "16S_rRNA": 30,
    "group_I_intron": 12,
    "23S_rRNA": 6,
    "telomerase": 6,
}


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: extract_archiveii_extended.py ArchiveII_512.csv")
    with open(sys.argv[1], newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    selected = []
    for family, count in SELECTION.items():
        group = sorted(
            (r for r in rows if r["family"] == family),
            key=lambda r: (int(r["length"]), r["id"]),
        )
        if len(group) < count:
            raise SystemExit(f"not enough {family} sequences: {len(group)}")
        if len(group) == count:
            chosen = group
        else:
            chosen = []
            for i in range(count):
                idx = round(1 + i * (len(group) - 1) / (count - 1))
                chosen.append(group[idx - 1])
        selected.extend(chosen)

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["id", "family", "length", "sequence", "dotbracket"])
    for r in selected:
        writer.writerow([r["id"], r["family"], r["length"], r["sequence"], r["dotbracket"]])


if __name__ == "__main__":
    main()
