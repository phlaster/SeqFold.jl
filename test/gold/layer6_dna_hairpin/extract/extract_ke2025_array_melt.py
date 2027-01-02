#!/usr/bin/env python3
"""Extract cleaned Array Melt DNA hairpin observations from Ke et al. (2025).

Usage:
    python3 test/gold/layer6_dna_hairpin/extract/extract_ke2025_array_melt.py \
        docs/papers/ke2025_SuppMaterials.zip \
        > test/gold/layer6_dna_hairpin/data/ke2025_array_melt.tsv

Source: Zenodo record 15299579 (concept DOI 10.5281/zenodo.15299578), dataset
license CC BY 4.0, file SuppMaterials.zip:
  SuppMaterials/SuppFiles/ArrayMeltData/arr_v1_n=27732.csv
  SuppMaterials/SuppFiles/ArrayMeltData/arr_v1_1M_n=27732.csv

All numerical values are copied as strings from those source files. The first
file contains the Array Melt fit at the assay buffer conditions; the second is
the source's 1 M Na+ salt-corrected table (derived). Raw fluorescence/image
data, arr_v0 (pre-two-state filter), and the undocumented arr_v1_adjusted file
are not used here; see layer6 README/manifest for provenance and exclusions.
"""

import csv
import io
import sys
import zipfile
from collections import Counter

V1_NAME = "SuppMaterials/SuppFiles/ArrayMeltData/arr_v1_n=27732.csv"
M1_NAME = "SuppMaterials/SuppFiles/ArrayMeltData/arr_v1_1M_n=27732.csv"

EXPECTED_ROWS = 27732

COLUMNS = [
    "record_id",
    "record_id_1M_Na",
    "series",
    "construct_type",
    "sequence_5to3",
    "target_structure",
    "sequence_split",
    "dH_kcal_mol",
    "dH_se_kcal_mol",
    "dS_kcal_mol_K",
    "dS_se_kcal_mol_K",
    "Tm_C",
    "Tm_se_C",
    "dG_37_kcal_mol",
    "dG_37_se_kcal_mol",
    "two_state",
    "fmax",
    "fmin",
    "dH_1M_Na_kcal_mol",
    "dH_1M_Na_se_kcal_mol",
    "dS_1M_Na_kcal_mol_K",
    "dS_1M_Na_se_kcal_mol_K",
    "Tm_1M_Na_C",
    "Tm_1M_Na_se_C",
    "dG_37_1M_Na_kcal_mol",
    "dG_37_1M_Na_se_kcal_mol",
    "conditions_tag",
    "raw_or_derived",
    "doi",
]


def fnv1a64(text: str) -> int:
    h = 0xCBF29CE484222325
    for b in text.encode("utf-8"):
        h ^= b
        h = (h * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return h


def sequence_split(seq: str) -> str:
    pct = fnv1a64(seq) % 100
    if pct < 70:
        return "train"
    if pct < 85:
        return "val"
    return "test"


def read_csv_member(zf: zipfile.ZipFile, name: str):
    with zf.open(name) as fh:
        reader = csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8", errors="replace"))
        return list(reader)


def fail(msg: str):
    raise SystemExit(msg)


def main():
    if len(sys.argv) != 2:
        fail("usage: extract_ke2025_array_melt.py SUPP_MATERIALS_ZIP")
    zip_path = sys.argv[1]
    with zipfile.ZipFile(zip_path) as zf:
        v1 = read_csv_member(zf, V1_NAME)
        m1 = read_csv_member(zf, M1_NAME)

    if len(v1) != EXPECTED_ROWS or len(m1) != EXPECTED_ROWS:
        fail(f"expected {EXPECTED_ROWS} rows, got v1={len(v1)} 1M={len(m1)}")
    m1_by_seq = {}
    for r in m1:
        key = (r["RefSeq"].strip().upper(), r["TargetStruct"].strip())
        if key in m1_by_seq:
            fail(f"duplicate sequence/target in arr_v1_1M: {key}")
        m1_by_seq[key] = r
    ids = [r["SEQID"] for r in v1]
    if len(set(ids)) != EXPECTED_ROWS:
        fail("duplicate SEQID in arr_v1")
    if len(m1_by_seq) != EXPECTED_ROWS:
        fail("duplicate sequence/target in arr_v1_1M")

    series_counts = Counter(r["Series"] for r in v1)
    if "Control" in series_counts:
        fail("Control rows unexpectedly present in v1")
    if any(r["two_state"] != "True" for r in v1):
        fail("arr_v1 contains a row with two_state != True")

    print("\t".join(COLUMNS))
    for r in v1:
        sid = r["SEQID"]
        seq = r["RefSeq"].strip().upper()
        if not seq or any(c not in "ACGT" for c in seq):
            fail(f"invalid RefSeq for {sid}: {r['RefSeq']!r}")
        key = (seq, r["TargetStruct"].strip())
        if key not in m1_by_seq:
            fail(f"missing 1M Na row for {sid}: {key}")
        s = m1_by_seq[key]
        fields = [
            sid,
            s["SEQID"],
            r["Series"],
            r["ConstructType"],
            seq,
            r["TargetStruct"],
            sequence_split(seq),
            r["dH"],
            r["dH_se"],
            r["dS"],
            r["dS_se"],
            r["Tm"],
            r["Tm_se"],
            r["dG_37"],
            r["dG_37_se"],
            r["two_state"],
            r["fmax"],
            r["fmin"],
            s["dH"],
            s["dH_se"],
            s["dS"],
            s["dS_se"],
            s["Tm"],
            s["Tm_se"],
            s["dG_37"],
            s["dG_37_se"],
            "25mM_NaCl_50mM_HEPES_pH8.0_array_surface",
            "derived_from_Array_Melt_fit_and_source_1M_Na_salt_correction",
            "10.1038/s41467-025-60455-4",
        ]
        print("\t".join(fields))


if __name__ == "__main__":
    main()
