#!/usr/bin/env python3
"""Extract DNA tri/tetra loop and multibranch tables from SantaLucia 2004 supplement.

Source: Supplementary Material to SantaLucia & Hicks (2004),
Annu. Rev. Biophys. Biomol. Struct. 33:415-440,
doi:10.1146/annurev.biophys.32.110601.141800,
file `bb33_santalucia_supmat.pdf`.

Usage:
    pdftotext -layout bb33_santalucia_supmat.pdf supp.txt
    python3 test/gold/layer1_constants/extract/extract_santalucia2004_supp.py supp.txt \
        > test/gold/layer1_constants/data/santalucia2004_dna_supp.tsv

Output columns:
  lang  table  key  dg37  dh  source

Tables:
  DNA_TRI_TETRA       Table S1 (131 sequences: 16 triloops + 115 tetraloops)
  DNA_MULTIBRANCH_S2  Table S2 raw increments (add +2.6 kcal/mol for total penalty)
"""
import re
import sys


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: extract_santalucia2004_supp.py SUPP_LAYOUT_TXT")
    with open(sys.argv[1], encoding="utf-8") as fh:
        lines = fh.read().splitlines()

    # Table S1: tri/tetra loops.
    tri_tetra = []
    for line in lines:
        m = re.match(
            r"^\s*([ACGTacgt]{5,6})\s+([+-]?\d+(?:\.\d+)?)\s+([+-]?\d+(?:\.\d+)?)\s*$",
            line,
        )
        if m:
            tri_tetra.append(
                (m.group(1).upper(), float(m.group(2)), float(m.group(3)))
            )
    if len(tri_tetra) != 131:
        raise SystemExit(f"expected 131 tri/tetra rows, found {len(tri_tetra)}")

    print("lang\ttable\tkey\tdg37\tdh\tsource")
    for seq, dg, dh in tri_tetra:
        print(f"DNA\tDNA_TRI_TETRA\t{seq}\t{dg}\t{dh}\tTable S1")

    # Table S2: multibranch loop increments (raw values; total = +2.6).
    start = next(i for i, line in enumerate(lines) if "Table S2" in line)
    s2_rows = []
    for line in lines[start:]:
        s = line.strip()
        m = re.match(r"^([3-7])\s+((?:[-+]?\d+\.\d+\s+){6}[-+]?\d+\.\d+)$", s)
        if m:
            helices = int(m.group(1))
            vals = [float(x) for x in m.group(2).split()]
            s2_rows.append((helices, vals))
    if len(s2_rows) != 5:
        raise SystemExit(f"expected 5 multibranch rows, found {len(s2_rows)}")
    for helices, vals in s2_rows:
        for ss, val in enumerate(vals):
            print(f"DNA\tDNA_MULTIBRANCH_S2\tH{helices}_SS{ss}\t{val}\t\tTable S2")


if __name__ == "__main__":
    main()
