#!/usr/bin/env python3
"""Extract NNDB Turner-2004 RNA parameter tables into a compact TSV gold file.

Source: Nearest Neighbor Database, Mathews lab
        https://rna.urmc.rochester.edu/NNDB/
Reference: Mathews et al. (2004), PNAS 101:7287-7292 (Turner 2004 parameters)

Download the turner_2004 parameter_tables/*.txt files from NNDB into a local
directory, then run:

    python3 test/gold/layer1_constants/extract/extract_nndb_turner2004.py RAW_DIR \
        > test/gold/layer1_constants/data/nndb_turner2004_rna.tsv

The output keys follow the SeqFold / seqfold.py lookup conventions so the
result can be compared directly against SeqFold.RNA_ENERGIES.
"""
import html
import os
import re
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
    "special_hp": "turner_2004_special_hairpin.htm",
    "hairpin_mm": "turner_2004_hairpin_mismatch.htm",
    "wc_html": "turner_2004_watson_crick_stack.htm",
    "gu_html": "turner_2004_gu_pair.htm",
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


def parse_special_hairpin(path):
    """Parse turner_2004_special_hairpin.htm: sequence, dG37, dH."""
    with open(path, encoding="utf-8") as fh:
        page = fh.read()
    out = {}
    for tr in re.findall(r"<tr>(.*?)</tr>", page, re.S):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", tr, re.S)
        if len(cells) != 3:
            continue
        cells = [
            re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", c))).strip()
            for c in cells
        ]
        seq = cells[0].upper().replace(" ", "")
        if not re.fullmatch(r"[ACGU]+", seq):
            continue
        dg = float(cells[1].replace("\u2212", "-").replace("\u2013", "-").replace("+", ""))
        dh = float(cells[2].replace("\u2212", "-").replace("\u2013", "-").replace("+", ""))
        out[seq] = (dg, dh)
    return out


def emit(table, key, dg, dh, src):
    print(f"RNA\t{table}\t{key}\t{dg}\t{dh}\t{src}")


def first_float(text):
    m = re.search(r"[+\-–−]?\d+\.\d+", text)
    if not m:
        return None
    token = m.group(0).replace("–", "-").replace("−", "-").replace("+", "")
    return float(token)


def parse_numeric_html_table(path):
    """Extract label, first dG, first dH from simple <tr><td> tables."""
    with open(path, encoding="utf-8") as fh:
        page = fh.read()
    rows = []
    for tr in re.findall(r"<tr>(.*?)</tr>", page, re.S):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", tr, re.S)
        if len(cells) < 3:
            continue
        cleaned = [
            re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", c))).strip()
            for c in cells
        ]
        dg = first_float(cleaned[1])
        dh = first_float(cleaned[2])
        if dg is not None and dh is not None:
            rows.append((cleaned[0], dg, dh))
    return rows


HAIRPIN_MM_KEYS = {
    "UU or GA first mismatch": "UU_GA",
    "GG first mismatch": "GG",
    "special GU closure": "SPECIAL_GU_CLOSURE",
    "C3 loop": "C3_LOOP",
    "All-C loop, A": "ALL_C_A",
    "All-C loop, B": "ALL_C_B",
}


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

    # Special hairpin loops: total loop dG37 and dH from NNDB special table.
    for seq, (dg, dh) in parse_special_hairpin(files["special_hp"]).items():
        emit("SPECIAL_HAIRPIN", seq, dg, dh, FILES["special_hp"])

    # Hairpin first-mismatch / C3 / all-C penalties.
    for label, dg, dh in parse_numeric_html_table(files["hairpin_mm"]):
        key = HAIRPIN_MM_KEYS.get(label.replace("  ", " "))
        if key is not None:
            emit("HAIRPIN_MISMATCH", key, dg, dh, FILES["hairpin_mm"])

    # AU and GU helix-end penalties (both tables share the same values).
    end_penalties = {}
    for fkey, label in [("wc_html", "Per AU end"), ("gu_html", "Per GU end")]:
        for row_label, dg, dh in parse_numeric_html_table(files[fkey]):
            if row_label == label:
                end_penalties[label] = (dg, dh)
    if len(end_penalties) != 2 or len(set(end_penalties.values())) != 1:
        raise SystemExit(f"unexpected AU/GU end penalties: {end_penalties}")
    dg, dh = next(iter(end_penalties.values()))
    emit("END_PENALTY", "AU_GU_END", dg, dh, FILES["wc_html"])


if __name__ == "__main__":
    main()
