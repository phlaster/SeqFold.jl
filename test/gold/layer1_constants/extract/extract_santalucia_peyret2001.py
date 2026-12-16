#!/usr/bin/env python3
"""Extract DNA terminal-mismatch parameters from patent WO2001094611A2.

Source: SantaLucia & Peyret (2001), patent application WO 01/94611 A2,
"Method and system for predicting nucleic acid hybridization thermodynamics
and computer-readable storage medium for use therein", Tables 2 and 3.

The full-text HTML version is available from Google Patents:
  https://patents.google.com/patent/WO2001094611A2/en

Usage:
    curl -sL 'https://patents.google.com/patent/WO2001094611A2/en' -o patent.html
    python3 test/gold/layer1_constants/extract/extract_santalucia_peyret2001.py patent.html \
        > test/gold/layer1_constants/data/santalucia_peyret2001_dna_terminal_mm.tsv

Note: the Google Patents OCR occasionally mangles base letters in the row
labels (e.g. 'AA/T£', 'TQ/AA'). The numeric columns are clean. Row order is
fixed by the patent tables, and PATENT_KEYS below records the corresponding
SeqFold lookup keys reconstructed from the table group headings and dimer
labels (Tables 2 and 3: A·A, C·C, G·G, T·T, A·C, C·T, G·A, G·T).
"""
import html
import re
import sys

# Tables 2 and 3 in patent order: like-with-like then mixed-base mismatches.
# Each row gives ΔH° (kcal/mol), ΔS° (e.u.), ΔG°37 (kcal/mol).
PATENT_KEYS = [
    # Table 2: like-with-like terminal mismatches
    "AA/TA", "TA/AA", "CA/GA", "GA/CA",      # A·A
    "AC/TC", "TC/AC", "CC/GC", "GC/CC",      # C·C
    "AG/TG", "TG/AG", "CG/GG", "GG/CG",      # G·G
    "AT/TT", "TT/AT", "CT/GT", "GT/CT",      # T·T
    # Table 3: mixed-base terminal mismatches
    "AA/TC", "AC/TA", "CA/GC", "CC/GA",
    "GA/CC", "GC/CA", "TA/AC", "TC/AA",      # A·C
    "AC/TT", "AT/TC", "CC/GT", "CT/GC",
    "GC/CT", "GT/CC", "TC/AT", "TT/AC",      # C·T
    "AA/TG", "AG/TA", "CA/GG", "CG/GA",
    "GA/CG", "GG/CA", "TA/AG", "TG/AA",      # G·A
    "AG/TT", "AT/TG", "CG/GT", "CT/GG",
    "GG/CT", "GT/CG", "TG/AT", "TT/AG",      # G·T
]

NUMBER_ROW = re.compile(
    r"([+-]?\d+\.\d+)\s*±\s*[\d.]+\s+"
    r"([+-]?\d+\.\d+)\s*±\s*[\d.]+\s+"
    r"([+-]?\d+\.\d+)\s*±\s*[\d.]+"
)


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: extract_santalucia_peyret2001.py PATENT_HTML")
    with open(sys.argv[1], encoding="utf-8") as fh:
        page = fh.read()

    paragraphs = re.findall(
        r'<div class="description-paragraph"[^>]*>(.*?)</div>', page, re.S
    )
    lines = [
        re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", p))).strip()
        for p in paragraphs
    ]

    start = next(
        i
        for i, line in enumerate(lines)
        if line.startswith("Table 2: Nearest-neighbor thermodynamic paramters")
    )
    end = next(i for i, line in enumerate(lines) if line.startswith("Table SI:"))

    records = []
    for line in lines[start:end]:
        for match in NUMBER_ROW.finditer(line):
            records.append(
                (
                    float(match.group(1)),
                    float(match.group(2)),
                    float(match.group(3)),
                    line,
                )
            )

    if len(records) != len(PATENT_KEYS):
        raise SystemExit(
            f"expected {len(PATENT_KEYS)} rows, parsed {len(records)}"
        )

    for index, ((dh, _ds, dg, line), key) in enumerate(
        zip(records, PATENT_KEYS, strict=True), start=1
    ):
        table = "Table 2" if index <= 16 else "Table 3"
        _ = line  # retained for debugging; labels are OCR-noisy
        print(f"DNA\tTERMINAL_MM\t{key}\t{dg}\t{dh}\tWO2001094611A2 {table}")


if __name__ == "__main__":
    main()
