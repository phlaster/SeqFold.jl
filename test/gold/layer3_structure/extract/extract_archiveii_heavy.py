#!/usr/bin/env python3
"""Extract a deterministic heavy ArchiveII subset with longer families.

Provenance is the same as `extract_archiveii_subset.py`: ArchiveII benchmark
(Sloma & Mathews, 2016), Q1Fold Zenodo record 10.5281/zenodo.24330964,
`q1fold_data.zip` -> `data/RNAstralign/ArchiveII_512.csv`.

The routine test subset (`archiveii_subset80.csv`) stays small and fast. This
heavy subset keeps those 80 sequences and adds representatives from longer
families (shortest available per family to bound runtime).

Usage:
    python3 test/gold/layer3_structure/extract/extract_archiveii_heavy.py \
        ArchiveII_512.csv > test/gold/layer3_structure/data/archiveii_subset_heavy.csv
"""
import csv
import sys


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: extract_archiveii_heavy.py ArchiveII_512.csv")
    with open(sys.argv[1], newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    selected = []
    selected_ids = set()

    # Routine 80-RNA base subset.
    for family, max_len, count in [
        ("tRNA", 90, 25),
        ("5S_rRNA", 125, 25),
        ("SRP", 120, 25),
        ("16S_rRNA", 140, 5),
    ]:
        group = sorted(
            (r for r in rows if r["family"] == family and int(r["length"]) <= max_len),
            key=lambda r: r["id"],
        )
        if len(group) < count:
            raise SystemExit(f"not enough {family} sequences: {len(group)}")
        step = len(group) // count
        for i in range(count):
            r = group[i * step]
            if r["id"] not in selected_ids:
                selected_ids.add(r["id"])
                selected.append(r)

    # Extra longer-family representatives: shortest available after base.
    extra_specs = [
        ("SRP", 140, None, 10),
        ("RNaseP", None, None, 10),
        ("tmRNA", None, None, 10),
        ("16S_rRNA", None, None, 8),
        ("23S_rRNA", None, None, 3),
        ("group_I_intron", None, None, 3),
        ("telomerase", None, None, 1),
    ]
    for family, min_len, max_len, count in extra_specs:
        group = [
            r for r in rows
            if r["family"] == family
            and r["id"] not in selected_ids
            and (min_len is None or int(r["length"]) > min_len)
            and (max_len is None or int(r["length"]) <= max_len)
        ]
        group.sort(key=lambda r: (int(r["length"]), r["id"]))
        for r in group[:count]:
            selected_ids.add(r["id"])
            selected.append(r)

    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["id", "family", "length", "sequence", "dotbracket"])
    for r in selected:
        writer.writerow([r["id"], r["family"], r["length"], r["sequence"], r["dotbracket"]])


if __name__ == "__main__":
    main()
