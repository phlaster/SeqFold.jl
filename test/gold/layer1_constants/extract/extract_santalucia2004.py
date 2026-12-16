#!/usr/bin/env python3
"""Extract DNA parameter tables from SantaLucia & Hicks (2004) into TSV.

Source PDF:
  SantaLucia J Jr, Hicks D. (2004) The Thermodynamics of DNA Structural Motifs.
  Annu. Rev. Biophys. Biomol. Struct. 33:415-440.
  doi:10.1146/annurev.biophys.32.110601.141800

The paper PDF is available from the Internet Archive copy of the UC Santa Cruz
course mirror:
  https://web.archive.org/web/20170811062725if_/https://classes.soe.ucsc.edu/bme207/Fall09/Lecture%201/SantaLucia-DNA-annurev.biophys.2004.pdf

Usage:
    pdftotext -layout SantaLucia-DNA-annurev.biophys2004.pdf layout.txt
    python3 test/gold/layer1_constants/extract/extract_santalucia2004.py layout.txt \
        > test/gold/layer1_constants/data/santalucia2004_dna.tsv

Keys follow SeqFold's lookup conventions. Tables covered:
  Table 1 (p. 420): Watson-Crick stacks and initiation terms -> DNA_NN
  Table 2 (p. 424): internal single mismatches, dG37 only -> DNA_INTERNAL_MM
  Table 3 (p. 426): dangling ends -> DNA_DE
  Table 4 (p. 427): loop length dependence -> DNA_LOOP (INTERNAL/BULGE/HAIRPIN)
"""
import re
import sys

MINUS = "\u2212"


def to_float(token):
    return float(token.replace(MINUS, "-").replace("+", ""))


def find_line(lines, predicate, start=0):
    for i in range(start, len(lines)):
        if predicate(lines[i]):
            return i
    return -1


def parse_table1(lines):
    start = find_line(lines, lambda s: "TABLE 1" in s and "Nearest-neighbor" in s)
    end = find_line(lines, lambda s: "The slash indicates" in s, start)
    rows = {}
    for line in lines[start:end]:
        s = line.strip()
        m = re.match(
            r"^([ACGT]{2}/[ACGT]{2})\s+([+\-−]?[\d.]+)\s+([+\-−]?[\d.]+)\s+([+\-−]?[\d.]+)",
            s,
        )
        if m:
            rows[m.group(1)] = tuple(to_float(x) for x in m.groups()[1:])
        elif s.startswith("Initiation"):
            parts = s.split()
            rows["init"] = tuple(to_float(x) for x in parts[1:4])
        elif s.startswith("Terminal AT penalty"):
            parts = s.split()
            rows["init_A/T"] = tuple(to_float(x) for x in parts[3:6])
        elif s.startswith("Symmetry correction"):
            parts = s.split()
            rows["sym"] = tuple(to_float(x) for x in parts[2:5])
    return rows


def parse_table2(lines):
    start = find_line(lines, lambda s: "TABLE 2" in s and "Nearest-neighbor" in s)
    end = find_line(lines, lambda s: s.strip().startswith("WC indicates"), start)
    rows = {}
    block_top = block_bottom = None
    for line in lines[start:end]:
        s = line.strip()
        if not s or "Annu. Rev." in s or "by UNIVERSITY" in s:
            continue
        m = re.match(r"^([ACGT])X/([ACGT])Y\s+([ACGT])\s+(.+)$", s)
        if m:
            block_top, block_bottom = m.group(1), m.group(2)
            x = m.group(3)
            tokens = m.group(4).split()
        else:
            m2 = re.match(r"^([ACGT])\s+((?:(?:WC|[+\-−]?[\d.]+)\s*){4})$", s)
            if not m2 or block_top is None:
                continue
            x = m2.group(1)
            tokens = m2.group(2).split()
        if len(tokens) != 4:
            continue
        for y, cell in zip("ACGT", tokens, strict=True):
            if cell == "WC":
                continue
            key = f"{block_top}{x}/{block_bottom}{y}"
            rows[key] = to_float(cell)
    return rows


def parse_table3(lines):
    start = find_line(lines, lambda s: "TABLE 3" in s and "Nearest-neighbor" in s)
    end = find_line(lines, lambda s: "The slash indicates" in s, start)
    rows = {}
    for line in lines[start:end]:
        s = line.strip()
        if not s or "Annu. Rev." in s or "by UNIVERSITY" in s or "TABLE 3" in s:
            continue
        m = re.match(r"^([ACGTX]{2,4}/[ACGT])\s+(.+)$", s)
        if not m:
            continue
        label = m.group(1)
        tokens = m.group(2).split()
        if len(tokens) != 8:
            continue
        for xi, x in enumerate("ACGT"):
            dh = to_float(tokens[2 * xi])
            dg = to_float(tokens[2 * xi + 1])
            if label.startswith("X"):
                paired = label[1]
                bottom = label[3]
                key = f"{x}{paired}/.{bottom}"
            else:
                paired = label[0]
                bottom = label[3]
                key = f".{bottom}/{x}{paired}"
            rows[key] = (dh, dg)
    return rows


def parse_table4(lines):
    start = find_line(lines, lambda s: "TABLE 4" in s and "1G" in s)
    end = find_line(lines, lambda s: s.strip().startswith("A dash indicates"), start)
    rows = {}
    for line in lines[start:end]:
        s = line.strip()
        if (
            not s
            or "Annu. Rev." in s
            or "by UNIVERSITY" in s
            or s.startswith(("Loop size", "TABLE 4"))
        ):
            continue
        parts = s.split()
        if not parts or not parts[0].isdigit():
            continue
        size = int(parts[0])
        values = parts[1:4]
        if len(values) != 3:
            continue
        for kind, token in zip(["INTERNAL", "BULGE", "HAIRPIN"], values, strict=True):
            if token in ("\u2014", "-", "(f)"):
                continue
            rows[f"{kind}:{size}"] = to_float(token)
    return rows


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: extract_santalucia2004.py LAYOUT_TXT")
    with open(sys.argv[1], encoding="utf-8") as fh:
        lines = fh.read().splitlines()

    for key, (dh, _ds, dg) in parse_table1(lines).items():
        print(f"DNA\tNN\t{key}\t{dg}\t{dh}\tTable 1 p.420")
    for key, dg in parse_table2(lines).items():
        print(f"DNA\tINTERNAL_MM\t{key}\t{dg}\t\tTable 2 p.424")
    for key, (dh, dg) in parse_table3(lines).items():
        print(f"DNA\tDE\t{key}\t{dg}\t{dh}\tTable 3 p.426")
    for key, dg in parse_table4(lines).items():
        # Paper: all loop dH parameters are assumed to equal zero.
        print(f"DNA\tLOOP\t{key}\t{dg}\t0.0\tTable 4 p.427")


if __name__ == "__main__":
    main()
