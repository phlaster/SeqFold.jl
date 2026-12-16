#!/usr/bin/env python3
"""Extract NNDB Turner-2004 RNA parameter tables into a compact TSV gold file.

Source: Nearest Neighbor Database, Mathews lab
        https://rna.urmc.rochester.edu/NNDB/
Reference: Mathews et al. (2004), PNAS 101:7287-7292 (Turner 2004 parameters)

Download the turner_2004 parameter_tables/*.txt files from NNDB into a local
directory, then run:

    python3 test/gold/extract_nndb_turner2004.py RAW_DIR \
        > test/gold/nndb_turner2004_rna.tsv

The output keys follow the SeqFold / seqfold.py lookup conventions so the
result can be compared directly against SeqFold.RNA_ENERGIES.
"""
import contextlib
import os
import sys

FILES = {
    "stack_dg": "turner_2004_watson_crick_stack_dg.txt",
    "stack_dh": "turner_2004_watson_crick_stack_dh.txt",
    "tmm_dg": "turner_2004_terminal_mismatch_dg.txt",
    "tmm_dh": "turner_2004_terminal_mismatch_dh.txt",
    "de_dg": "turner_2004_dangle_dg.txt",
    "de_dh": "turner_2004_dangle_dh.txt",
    "loop_dg": "turner_2004_loop_dg.txt",
    "loop_dh": "turner_2004_loop_dh.txt",
    "tri_dg": "turner_2004_triloop_dg.txt",
    "tri_dh": "turner_2004_triloop_dh.txt",
    "tetra_dg": "turner_2004_tetraloop_dg.txt",
    "hexa_dg": "turner_2004_hexaloop_dg.txt",
}


def read_lines(path):
    with open(path, encoding="utf-8") as fh:
        return [line.rstrip("\n") for line in fh]


def clean_lines(path):
    return [
        line
        for line in read_lines(path)
        if line.strip() and not line.lstrip().startswith("#")
    ]


def parse_blocks_4x4(path):
    """Parse NNDB 4x4 blocks.

    Returns a list of (header_lines, rows) where rows maps a row label to a
    list of four floats (None for '.').
    """
    lines = clean_lines(path)
    blocks = []
    i = 0
    while i < len(lines):
        hdr = []
        while i < len(lines) and "A\tC\tG\tU" not in lines[i]:
            hdr.append(lines[i].strip())
            i += 1
        if i >= len(lines):
            break
        i += 1
        rows = {}
        while i < len(lines):
            if "A\tC\tG\tU" in lines[i]:
                break
            parts = lines[i].split()
            if len(parts) == 5:
                rows[parts[0]] = [None if x == "." else float(x) for x in parts[1:]]
                i += 1
            elif len(parts) == 4:
                rows["_"] = [None if x == "." else float(x) for x in parts]
                i += 1
            else:
                break
        blocks.append((hdr, rows))
    return blocks


def parse_pair_table(path):
    """Stack or terminal mismatch, key = top-left + X + '/' + bottom-left + Y."""
    out = {}
    for hdr, rows in parse_blocks_4x4(path):
        if len(hdr) < 2 or len(hdr[-2]) < 2 or len(hdr[-1]) < 2:
            continue
        top, bot = hdr[-2], hdr[-1]
        for x, vals in rows.items():
            if x == "_":
                continue
            for yi, val in enumerate(vals):
                out[top[0] + x + "/" + bot[0] + "ACGU"[yi]] = val
    return out


def parse_dangle_table(path):
    """Dangle tables: blocks of 4 lines (top header, bottom header, col header, data).

    Two orientations in the file:
      top "AX", bottom "B": key "AX/B."  (X = dangling base)
      top "A",  bottom "BX": key "A./BX" (X = dangling base)
    """
    lines = clean_lines(path)
    assert len(lines) % 4 == 0
    out = {}
    for bi in range(len(lines) // 4):
        top = lines[bi * 4].strip()
        bot = lines[bi * 4 + 1].strip()
        vals = lines[bi * 4 + 3].split()
        for xi, x in enumerate("ACGU"):
            if len(top) == 2 and len(bot) == 1:
                key = f"{top[0]}{x}/{bot}."
            elif len(top) == 1 and len(bot) == 2:
                key = f"{top}./{bot[0]}{x}"
            else:
                raise ValueError((top, bot))
            out[key] = None if vals[xi] == "." else float(vals[xi])
    return out


def parse_loops(path):
    out = {}
    for line in read_lines(path):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) != 4 or not parts[0].isdigit():
            continue
        size = int(parts[0])
        for kind, v in zip(["INTERNAL", "BULGE", "HAIRPIN"], parts[1:], strict=True):
            if v != ".":
                out[f"{kind}:{size}"] = float(v)
    return out


def parse_special(path):
    out = {}
    for line in read_lines(path):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) >= 2:
            with contextlib.suppress(ValueError):
                out[parts[0]] = float(parts[1])
    return out


def emit(table, key, dg, dh, src):
    print(f"RNA\t{table}\t{key}\t{dg}\t{dh}\t{src}")


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: extract_nndb_turner2004.py RAW_DIR")
    raw_dir = sys.argv[1]
    files = {k: os.path.join(raw_dir, v) for k, v in FILES.items()}

    # Stacks: canonical (NN) and non-canonical valid stacks (GU-containing).
    stack_dg = parse_pair_table(files["stack_dg"])
    stack_dh = parse_pair_table(files["stack_dh"])
    comp = {"A": "U", "U": "A", "G": "C", "C": "G"}
    for k, dg in stack_dg.items():
        if dg is None:
            continue
        is_nn = comp.get(k[0]) == k[3] and comp.get(k[1]) == k[-1]
        table = "NN" if is_nn else "INTERNAL_MM"
        emit(table, k, dg, stack_dh[k], FILES["stack_dg"])

    tmm_dg = parse_pair_table(files["tmm_dg"])
    tmm_dh = parse_pair_table(files["tmm_dh"])
    for k, dg in tmm_dg.items():
        if dg is not None:
            emit("TERMINAL_MM", k, dg, tmm_dh[k], FILES["tmm_dg"])

    de_dg = parse_dangle_table(files["de_dg"])
    de_dh = parse_dangle_table(files["de_dh"])
    for k, dg in de_dg.items():
        if dg is not None:
            emit("DE", k, dg, de_dh[k], FILES["de_dg"])

    loop_dg = parse_loops(files["loop_dg"])
    loop_dh = parse_loops(files["loop_dh"])
    for k, dg in loop_dg.items():
        emit("LOOP", k, dg, loop_dh.get(k), FILES["loop_dg"])

    # Special hairpin loops (documented but not used by the current model).
    for table, dgfile, dhfile in [
        ("TRILOOP", "tri_dg", "tri_dh"),
        ("TETRALOOP", "tetra_dg", None),
        ("HEXALOOP", "hexa_dg", None),
    ]:
        dgmap = parse_special(files[dgfile])
        dhmap = parse_special(files[dhfile]) if dhfile else {}
        for k, dg in dgmap.items():
            emit(table, k, dg, dhmap.get(k), FILES[dgfile])


if __name__ == "__main__":
    main()
