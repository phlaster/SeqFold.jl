#!/usr/bin/env python3
"""Extract experimental Tm data from Owczarzy et al. (2008) Tables 1 and S1.

Source:
  Owczarzy R, Moreira BG, You Y, Behlke MA, Walder JA. (2008)
  Predicting stability of DNA duplexes in solutions containing magnesium and
  monovalent cations. Biochemistry 47(19):5336-5353. doi:10.1021/bi702363u
  PMID 18422348.

The article PDF and Supporting Information were retrieved from Internet Archive
snapshots of the ACS pages:
  https://web.archive.org/web/20170116183724if_/http://pubs.acs.org/doi/pdf/10.1021/bi702363u
  https://web.archive.org/web/20170116183945if_/http://pubs.acs.org/doi/suppl/10.1021/bi702363u/suppl_file/bi702363u-file013.pdf

Usage:
    pdftotext -layout owczarzy2008.pdf owczarzy2008.txt
    pdftotext -layout owczarzy2008_si.pdf owczarzy2008_si.txt
    python3 test/gold/layer2_tm/extract/extract_owczarzy2008_tm.py owczarzy2008.txt owczarzy2008_si.txt \
        > test/gold/layer2_tm/data/owczarzy2008_tm.tsv

Conditions from the paper:
  - Total single strand concentration Ct = 2 ± 0.2 µM (equal 1:1 strands,
    i.e. 1000 nM each in SeqFold's MeltingConditions).
  - No KCl. 2 mM Tris-HCl for 0.5-20 mM Mg2+, 10 mM Tris-HCl for 50-600 mM Mg2+.
  - Table 1: 18 duplexes x 9 Mg2+ concentrations.
  - Table S1: 74 duplexes x 7 Mg2+ concentrations + measured 1 M Na+ reference.
  - Table 1 + Table S1 form the 92-duplex / 680-measurement dataset of the paper.
  - Table 4: 12 duplexes across Mg2+ (0-125 mM) and monovalent K+/Tris+ total
    concentrations (1-1005 mM); 516 measurements.

Output columns (tab separated):
  seq  Mg_mM  Na_mM  K_mM  Tris_mM  tm_exp_C  table
"""
import re
import sys

MG_TABLE1 = [0.5, 1.5, 3.0, 10.0, 20.0, 50.0, 125.0, 300.0, 600.0]
MG_S1 = [0.5, 1.5, 3.0, 10.0, 20.0, 50.0, 125.0]
ROW1 = re.compile(r"^([ACGT]{8,})\s+((?:\d+\.\d+[a-z]?\s*){9})$")
ROW_S1 = re.compile(r"^([ACGT]{8,})\s+((?:\d+\.\d+[a-z]?\s*){8})$")


def tris_for_mg(mg):
    return 2.0 if mg <= 20.0 else 10.0


def parse_table4(main_lines):
    """Parse Table 4 mixed Mg2+/monovalent buffers.

    [Mon+] is the total monovalent cation concentration (K+ and Tris+).
    SeqFold's salt model only depends on total monovalent concentration, so
    it is supplied as K+ (Na=0, Tris=0) in the output.
    """
    header_idx = next(
        i for i, line in enumerate(main_lines)
        if "[Mon+]" in line and "0 mM" in line and "125 mM" in line
    )
    stop_idx = next(
        i for i, line in enumerate(main_lines[header_idx:], start=header_idx)
        if line.strip().startswith("Table 5:")
    )
    rows = []
    mgs = []
    cur_seq = None
    plus_mon = re.compile(r"^(\d+(?:\.\d+)?)\s*(mM|M)\b(.*)$")
    for line in main_lines[header_idx:stop_idx]:
        if "[Mon+]" in line and "0 mM" in line:
            mgs = [
                (float(m.group(1)), (m.start() + m.end()) / 2.0)
                for m in re.finditer(r"(\d+(?:\.\d+)?)\s*mM", line)
            ]
            continue
        m_seq = re.search(r"\(ODN\d+\)", line)
        if m_seq:
            sm = re.match(r"\s*([ACGT]{8,})", line)
            if sm:
                cur_seq = sm.group(1)
            continue
        if cur_seq is None or not mgs:
            continue
        m = plus_mon.match(line.strip())
        if not m:
            continue
        mon_mm = float(m.group(1)) * (1000.0 if m.group(2) == "M" else 1.0)
        rest = m.group(3)
        # find positions relative to the original line
        start_rest = line.find(rest)
        for nm in re.finditer(r"\d+\.\d+", rest):
            center = start_rest + (nm.start() + nm.end()) / 2.0
            mg, _ = min(mgs, key=lambda item: abs(center - item[1]))
            rows.append((cur_seq, mg, mon_mm, float(nm.group(0))))
    return rows


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: extract_owczarzy2008_tm.py MAIN_TXT SI_TXT")
    with open(sys.argv[1], encoding="utf-8") as fh:
        main_lines = fh.read().splitlines()
    with open(sys.argv[2], encoding="utf-8") as fh:
        si_lines = fh.read().splitlines()

    # Table 1
    start = next(
        i for i, line in enumerate(main_lines)
        if "Table 1: Experimental Melting Temperatures" in line
    )
    table1 = []
    for line in main_lines[start + 1 : start + 30]:
        m = ROW1.match(line.strip())
        if m:
            nums = [float(x) for x in re.findall(r"\d+\.\d+", m.group(2))]
            table1.append((m.group(1), nums))
    if len(table1) != 18:
        raise SystemExit(f"Table 1: expected 18 rows, found {len(table1)}")

    # Table S1
    s1_start = next(i for i, line in enumerate(si_lines) if line.startswith("Table S1."))
    s1_end = next(i for i, line in enumerate(si_lines) if line.startswith("Table S2."))
    table_s1 = []
    for line in si_lines[s1_start:s1_end]:
        m = ROW_S1.match(line.strip())
        if m:
            nums = [float(x) for x in re.findall(r"\d+\.\d+", m.group(2))]
            table_s1.append((m.group(1), nums))
    if len(table_s1) != 74:
        raise SystemExit(f"Table S1: expected 74 rows, found {len(table_s1)}")

    print("seq\tMg_mM\tNa_mM\tK_mM\tTris_mM\ttm_exp_C\ttable")
    for seq, nums in table1:
        for mg, tm_exp in zip(MG_TABLE1, nums, strict=True):
            print(f"{seq}\t{mg}\t0\t0\t{tris_for_mg(mg):g}\t{tm_exp}\tTable1")
    for seq, nums in table_s1:
        tm_1m_na = nums[0]
        print(f"{seq}\t0\t1000\t0\t0\t{tm_1m_na}\tTableS1_1MNa")
        for mg, tm_exp in zip(MG_S1, nums[1:], strict=True):
            print(f"{seq}\t{mg}\t0\t0\t{tris_for_mg(mg):g}\t{tm_exp}\tTableS1")
    for seq, mg, mon_mm, tm_exp in parse_table4(main_lines):
        print(f"{seq}\t{mg}\t0\t{mon_mm:g}\t0\t{tm_exp}\tTable4")


if __name__ == "__main__":
    main()
