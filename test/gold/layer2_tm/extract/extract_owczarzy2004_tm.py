#!/usr/bin/env python3
"""Extract experimental Tm data from Owczarzy et al. (2004) Table 2.

Source:
  Owczarzy R, Vallone PM, Gallo FJ, Paner TM, Lane MJ, Benight AS. (2004)
  Effects of sodium ions on DNA duplex oligomers: improved predictions of
  melting temperatures. Biochemistry 43(12):3537-3554.
  doi:10.1021/bi034621r, PMID 15035624.

Table 2 lists UV melting temperatures for 92 blunt-ended DNA duplex oligomers
(10-30 bp) at five total Na+ concentrations (69, 119, 220, 621, 1020 mM).
Conditions: Ct = 2 +/- 0.2 uM total single strand concentration (equal strands,
1000 nM each in SeqFold's MeltingConditions); buffer 3.87 mM NaH2PO4 +
6.13 mM Na2HPO4 + 1 mM Na2EDTA + 50/100/200/600/1000 mM NaCl; no Tris/K/Mg.

Usage:
    pdftotext -layout owczarzy2004.pdf owczarzy2004.txt
    python3 test/gold/layer2_tm/extract/extract_owczarzy2004_tm.py owczarzy2004.txt \
        > test/gold/layer2_tm/data/owczarzy2004_tm.tsv
"""
import re
import sys

NA_LEVELS = [69.0, 119.0, 220.0, 621.0, 1020.0]
ROW = re.compile(r"^([ACGT]{6,})[a-z]?\s+\d+\.\d+\s+((?:\d+\.\d+\s*){5})$")


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: extract_owczarzy2004_tm.py MAIN_TXT")
    with open(sys.argv[1], encoding="utf-8") as fh:
        lines = fh.read().splitlines()

    start = next(
        i for i, line in enumerate(lines)
        if "Table 2: Experimentally Measured UV" in line
    )
    end = next(i for i, line in enumerate(lines) if i > start and line.strip() == "a")

    rows = []
    for line in lines[start:end]:
        match = ROW.match(line.strip())
        if not match:
            continue
        seq = match.group(1)
        values = [float(x) for x in re.findall(r"\d+\.\d+", match.group(2))]
        rows.append((seq, values))

    if len(rows) != 92:
        raise SystemExit(f"Table 2: expected 92 rows, found {len(rows)}")

    print("seq\tMg_mM\tNa_mM\tK_mM\tTris_mM\ttm_exp_C\ttable")
    for seq, values in rows:
        for na, tm in zip(NA_LEVELS, values, strict=True):
            print(f"{seq}\t0\t{na:g}\t0\t0\t{tm}\tOwczarzy2004_Table2")


if __name__ == "__main__":
    main()
