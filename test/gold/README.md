# Gold verification base

This directory holds externally sourced reference values and checks used to
verify SeqFold against published sources, independently of any other
implementation (in particular, not by copying `seqfold.py` output). It is
organised by verification layer:

```text
test/gold/
  README.md                  this file
  BASELINE.md                consolidated metrics, tolerances, provenance, gaps
  layer1_constants/
    data/                    extracted published constants (TSV)
    extract/                 Python extractors from source files
    checks/                  Julia gold checks (run standalone or via Pkg.test)
  layer2_tm/
    data/                    experimental Tm dataset (TSV)
    extract/                 Owczarzy 2008/2004 extractors
    checks/                  Tm gold check
  layer3_structure/
    data/                    ArchiveII fixed subset (CSV)
    extract/                 deterministic subset selector
    checks/                  structure benchmark check
  layer4_ionic/
    data/                    RNA Mg2+ hairpin observations (TSV)
    checks/                  provenance/data and model check
  layer5_mismatch_tm/
    data/                    Oliveira 2020 mismatch-duplex Tm table + core TSV
    extract/                 ESI Table S1 parser and core selector
    checks/                  schema/data and Tm baseline checks
  layer6_dna_hairpin/
    data/                    Ke 2025 Array Melt + Vallone 1999 hairpin TSVs
    extract/                 ZIP/CSV and text-table extractors
    checks/                  schema/data and folding baseline checks
  source_manifest.tsv        verified DOI/license/provenance/exclusions manifest
  manifest_check.jl          manifest schema/invariant check
```

## Files

- `layer1_constants/extract/extract_nndb_turner2004.jl` — converts the NNDB Turner 2004 plain-text
  parameter files into `layer1_constants/data/nndb_turner2004_rna.tsv`.
- `layer1_constants/data/nndb_turner2004_rna.tsv` — extracted RNA reference values (ΔG°37, ΔH°,
  source table file), keyed in SeqFold's lookup format.
- `layer1_constants/checks/check_nndb_turner2004.jl` — standalone check against
  `SeqFold.RNA_ENERGIES`.
- `layer1_constants/extract/extract_santalucia2004.jl` — converts the layout text of the
  SantaLucia & Hicks (2004) paper PDF into `layer1_constants/data/santalucia2004_dna.tsv`.
- `layer1_constants/data/santalucia2004_dna.tsv` — extracted DNA reference values (Tables 1–4,
  ΔG°37 and ΔH° where published), keyed in SeqFold's lookup format.
- `layer1_constants/checks/check_santalucia2004_dna.jl` — standalone check against
  `SeqFold.DNA_ENERGIES` (Tables 1–4 + supplemental Table S1/DNA_TRI_TETRA).
- `layer1_constants/extract/extract_santalucia2004_supp.jl` — extracts supplemental
  `bb33_santalucia_supmat.pdf` Table S1 (tri/tetra loops) and Table S2 (multibranch)
  into `layer1_constants/data/santalucia2004_dna_supp.tsv`.
- `layer1_constants/extract/extract_santalucia_peyret2001.jl` — extracts terminal mismatch Tables 2–3
  from patent WO2001094611A2 into `layer1_constants/data/santalucia_peyret2001_dna_terminal_mm.tsv`.
- `layer1_constants/checks/check_santalucia_peyret2001.jl` — standalone check of
  `SeqFold.DNA_ENERGIES.TERMINAL_MM`; validates all 48 entries, applying the
  documented `GG/CG` ΔH correction from the corrections TSV.
- `layer1_constants/data/santalucia_peyret2001_dna_terminal_mm_corrections.tsv` —
  documented source-table transcription correction (`GG/CG` ΔH: published -0.7
  → reconstructed -6.9 from Table 1 full/core duplexes).
- `layer1_constants/extract/extract_bommarito2000.jl` — OCR scraper for
  Bommarito et al. (2000) Table 2 dangling-end parameters from
  `docs/papers/bommarito2000.pdf` (verifies the 32 canonical `DNA_DE` entries).
- `layer2_tm/extract/extract_owczarzy2008_tm.jl` — extracts experimental DNA Tm values from
  Tables 1 and S1 of Owczarzy et al. (2008) into `layer2_tm/data/owczarzy2008_tm.tsv`.
- `layer2_tm/checks/check_owczarzy2008_tm.jl` — Layer-2 check of `SeqFold.tm` against those
  experimental Tm data.
- `layer2_tm/extract/extract_owczarzy2004_tm.jl` — extracts Table 2 of
  Owczarzy et al. (2004) into `layer2_tm/data/owczarzy2004_tm.tsv`.
- `layer2_tm/checks/check_owczarzy2004_tm.jl` — Layer-2 check against the
  Owczarzy 2004 Na+ dataset.
- `layer2_tm/extract/extract_bommarito2000_tm.jl` — OCR scraper for
  Bommarito et al. (2000) Table 1 overhang/core duplex Tm values into
  `layer2_tm/data/bommarito2000_tm.tsv`.
- `layer2_tm/data/bommarito2000_tm.tsv` — 33 DNA duplexes with 5′/3′ dangling
  ends plus 5 core self-complementary duplexes (aligned strings, measured Tm,
  1 M NaCl, 10⁻⁴ M total strand concentration).
- `layer2_tm/checks/check_bommarito2000_tm.jl` — Layer-2 overhang/core Tm check
  (`tm(...; overhangs=true)`, MAE/RMS/max bounds).
- `layer3_structure/data/archiveii_subset80.csv` — deterministic 80-RNA ArchiveII subset.
- `layer3_structure/extract/extract_archiveii_subset.jl` — selects that subset from ArchiveII.
- `layer3_structure/checks/check_archiveii_structure.jl` — structure sensitivity/PPV/F1 check for the routine 80-RNA subset.
- `layer3_structure/data/archiveii_subset_heavy.csv` — 125-RNA heavy benchmark with longer-family representatives.
- `layer3_structure/extract/extract_archiveii_heavy.jl` — selects that heavy subset.
- `layer3_structure/checks/check_archiveii_heavy.jl` — standalone heavy structure benchmark (not in routine `Pkg.test()`).
- `layer5_mismatch_tm/data/oliveira2020_mismatch_tm.tsv` — full 4096-row Oliveira 2020 mismatch-duplex Tm table; `_core.tsv` is the 256-row deterministic CI subset; see `layer5_mismatch_tm/README.md` for ESI provenance, mapping limitations and split rules.
- `layer5_mismatch_tm/checks/check_oliveira2020_tm_data.jl` — data/schema/mismatch invariants; `check_oliveira2020_tm.jl` — SeqFold Tm baseline against the table.
- `layer6_dna_hairpin/data/ke2025_array_melt.tsv` — full 27,732-row Ke 2025 Array Melt hairpin table; `_core.tsv` is the 344-row CI subset; `vallone1999_dna_hairpins.tsv` is the 28-row UV+DSC table. See `layer6_dna_hairpin/README.md` for licenses, excluded files, conditions, non-two-state flags and split/holdout details.
- `layer6_dna_hairpin/checks/check_ke2025_array_melt_data.jl`, `check_ke2025_array_melt.jl`, `check_vallone1999_data.jl`, `check_vallone1999.jl` — data invariants and separate folding baselines.
- `source_manifest.tsv` — verified source/license/provenance manifest, including explicit unresolved bulk-UV/condition limitations.
- `BASELINE.md` — consolidated snapshot of all gold metrics, tolerances,
  provenance and known gaps before model/code changes.
- [docs/notes/multibranch_research.md](../../docs/notes/multibranch_research.md) — literature/provenance notes on DNA and RNA
  multibranch-loop models (Table S2, NNDB, Ward 2017 and related studies).

Run the checks standalone with:

```bash
julia --project=. test/gold/layer1_constants/checks/check_nndb_turner2004.jl
julia --project=. test/gold/layer1_constants/checks/check_santalucia2004_dna.jl
julia --project=. test/gold/layer1_constants/checks/check_santalucia_peyret2001.jl
julia --project=. test/gold/layer2_tm/checks/check_owczarzy2008_tm.jl
julia --project=. test/gold/layer2_tm/checks/check_owczarzy2004_tm.jl
julia --project=. test/gold/layer2_tm/checks/check_bommarito2000_tm.jl
julia --project=. test/gold/layer3_structure/checks/check_archiveii_structure.jl
julia --project=. test/gold/layer5_mismatch_tm/checks/check_oliveira2020_tm_data.jl
julia --project=. test/gold/layer5_mismatch_tm/checks/check_oliveira2020_tm.jl
julia --project=. test/gold/layer6_dna_hairpin/checks/check_ke2025_array_melt_data.jl
julia --project=. test/gold/layer6_dna_hairpin/checks/check_ke2025_array_melt.jl
julia --project=. test/gold/layer6_dna_hairpin/checks/check_vallone1999_data.jl
julia --project=. test/gold/layer6_dna_hairpin/checks/check_vallone1999.jl
julia --project=. test/gold/manifest_check.jl
```

All gold checks are also included in `test/runtests.jl` as the testset
`Gold parameter constants`, so `Pkg.test()` runs automatically; the routine
core subsets are part of every `Pkg.test()` run, while full-table model checks
run standalone and in the pre-release gate.

## Pre-release validation

Run the full pre-release gate from the repository root:

```bash
bash test/gold/pre_release_check.sh
```

It runs `Pkg.test()` plus all standalone Layer 1/2/3/5/6 and manifest checks,
including ArchiveII Heavy 125-RNA, Extended 234-RNA, the full Oliveira 4096-row
Tm baseline and the full Ke 27,732-row folding baseline. GitHub Actions workflow
`.github/workflows/pre-release.yml` runs the same command on
`workflow_dispatch` and `v*` tags. Python/R interop checks remain available
through `.agents/skills/interop-check/scripts/`.

## RNA source and reproduction

Nearest Neighbor Database (NNDB), Mathews lab:
<https://rna.urmc.rochester.edu/NNDB/>

Parameter set: **RNA (Turner 2004)**, reference:

> Mathews, D.H., Disney, M.D., Childs, J.L., Schroeder, S.J., Zuker, M. and
> Turner, D.H. (2004) Incorporating chemical modification constraints into a
> dynamic programming algorithm for prediction of RNA secondary structure.
> *Proc. Natl. Acad. Sci. USA* **101**, 7287–7292.

Files downloaded 2026-12-16 from
`https://rna.urmc.rochester.edu/NNDB/parameter_tables/turner_2004_rnastructure/`.
Download the twelve `turner_2004_*.txt` files listed in `FILES` into a
directory `RAW_DIR`, then:

```bash
julia --startup-file=no --project=. test/gold/layer1_constants/extract/extract_nndb_turner2004.jl RAW_DIR \
    > test/gold/layer1_constants/data/nndb_turner2004_rna.tsv
```

### Covered RNA tables and key conventions

| TSV `table` | SeqFold field | Rows | Notes |
|---|---|---:|---|
| `NN` | `RNA_NN` | 16 | canonical Watson–Crick/GU stacks |
| `INTERNAL_MM` | `RNA_INTERNAL_MM` | 20 | non-canonical (GU-containing) stacks from the same NNDB stack table |
| `TERMINAL_MM` | `RNA_TERMINAL_MM` | 96 | terminal mismatches |
| `DE` | `RNA_DE` | 48 | dangling ends; NNDB lists both orientations |
| `LOOP` | `RNA_{INTERNAL,BULGE,HAIRPIN}_LOOPS` | 85 | key `KIND:size` (sizes up to 30) |
| `SPECIAL_HAIRPIN` | `RNA_SPECIAL_HAIRPIN_LOOPS` | 22 | triloop/tetraloop/hexaloop total loop ΔG°37/ΔH°; replaces generic loop terms |
| `HAIRPIN_MISMATCH` | `RNA_HAIRPIN_*` constants | 6 | first-mismatch bonuses, special GU closure, C3/all-C penalties |
| `END_PENALTY` | `RNA_HAIRPIN_AU_GU_END_PENALTY` | 1 | per AU/GU helix-end penalty |
| `INT11` | `RNA_INT11_DG/DH` | 576 | 1x1 internal-loop table (DG/ΔH, tenths) |
| `INT21` | `RNA_INT21_DG/DH` | 2304 | 1x2 / 2x1 internal-loop table |
| `INT22` | `RNA_INT22_DG/DH` | 9216 | 2x2 internal-loop table |
| `INTERNAL_PARAM` | `RNA_INTERNAL_*` | 15 | initiation/asymmetry/AU-GU closure/mismatch terms |
| `MULTIBRANCH` | `RNA_MULTIBRANCH_{A,B,C,STRAIN}` | 4 | a, b, c, strain (ΔG°37 and ΔH°) |
| `COAX` | `RNA_COAX_MISMATCH_*` | 3 | mismatch-mediated coaxial stacking terms (references to helical/terminal-mismatch tables for the other terms) |
| `BULGE` | `RNA_BULGE_SPECIAL_C` | 1 | single-nucleotide special C bulge term |

NNDB matrices are indexed by the two variable bases of the block header; the
extraction script maps each cell to SeqFold's `XY/ZW` lookup key. Dangle
blocks come in two orientations (`AX/B` -> `AX/B.`, `A/BX` -> `A./BX`).

### RNA result

`layer1_constants/checks/check_nndb_turner2004.jl` checks **12413** entries (hairpin terms, internal-loop tables and worked examples):

- max |ΔG°37| deviation: **0.0154 kcal/mol** (table rounding)
- max |ΔH°| deviation: **0.0000 kcal/mol**
- 0 failures

Tolerances cover the 0.1 kcal/mol rounding of NNDB (ΔG°37 tolerance
0.08, ΔH tolerance 0.11 kcal/mol).

## DNA source and reproduction

Reference:

> SantaLucia J Jr, Hicks D. (2004) The Thermodynamics of DNA Structural
> Motifs. *Annu. Rev. Biophys. Biomol. Struct.* **33**, 415–440.
> doi:10.1146/annurev.biophys.32.110601.141800

The closed-access paper was retrieved from the Internet Archive copy of a
UC Santa Cruz course mirror:

<https://web.archive.org/web/20170811062725if_/https://classes.soe.ucsc.edu/bme207/Fall09/Lecture%201/SantaLucia-DNA-annurev.biophys2004.pdf>

```bash
pdftotext -layout SantaLucia-DNA-annurev.biophys2004.pdf layout.txt
julia --startup-file=no --project=. test/gold/layer1_constants/extract/extract_santalucia2004.jl layout.txt \
    > test/gold/layer1_constants/data/santalucia2004_dna.tsv
```

Supplemental Material (`bb33_santalucia_supmat.pdf`, 6 pages) provides Table S1
(DNA tri/tetra loop ΔG and ΔH, 131 sequences) and Table S2 (preliminary
multibranch loop increments):

```bash
pdftotext -layout bb33_santalucia_supmat.pdf supp.txt
julia --startup-file=no --project=. test/gold/layer1_constants/extract/extract_santalucia2004_supp.jl supp.txt \
    > test/gold/layer1_constants/data/santalucia2004_dna_supp.tsv
```

Note: non-zero ΔS entries in `DNA_TRI_TETRA_LOOPS` were previously stored
with a sign-flipped ΔS inherited from the old conversion; the table was
corrected using supplemental Table S1 (e.g. CCTTGG tetraloop contribution
−0.8 kcal/mol).

Tables extracted:

| TSV `table` | SeqFold field | Rows | Source | Compared |
|---|---|---:|---|---|
| `NN` | `DNA_NN` (stacks + initiation/A-T penalty/symmetry) | 13 | Table 1, p. 420 | ΔG°37, ΔH° |
| `INTERNAL_MM` | `DNA_INTERNAL_MM` | 48 | Table 2, p. 424 | ΔG°37 only (paper gives only ΔG°37) |
| `DE` | `DNA_DE` | 32 | Table 3, p. 426 | ΔG°37, ΔH° |
| `LOOP` | `DNA_{INTERNAL,BULGE,HAIRPIN}_LOOPS` | 47 | Table 4, p. 427 | ΔG°37, ΔH° (paper assumes loop ΔH°=0) |
| `DNA_TRI_TETRA` | `DNA_TRI_TETRA_LOOPS` | 131 | Table S1 (supplement) | ΔG°37, ΔH° |
| `DNA_MULTIBRANCH_S2` | — | 35 | Table S2 (supplement) | extracted reference; current DNA multibranch is a linear fit, not a table lookup |

### DNA result

`layer1_constants/checks/check_santalucia2004_dna.jl` checks **271** entries with 0 failures:

| Table | n | max \|ΔG°37\| | max \|ΔH°\| |
|---|---:|---:|---:|
| NN (Table 1) | 13 | 0.0147 | 0.0000 |
| INTERNAL_MM (Table 2) | 48 | 0.0629 | — (not published) |
| DE (Table 3) | 32 | 0.0610 | 0.0000 |
| LOOP (Table 4) | 47 | 0.0154 | 0.0000 |
| DNA_TRI_TETRA (Table S1) | 131 | 0.0139 | 0.0000 |

Tolerance for ΔG°37 is 0.08 kcal/mol (Table 2 rounds ΔG°37 to 0.01, while
SeqFold stores ΔH/ΔS rounded to 0.1, propagating to ~0.03 kcal/mol; the
largest observed deviation is 0.063 kcal/mol). ΔH° tolerance is 0.11.

## DNA terminal mismatches (patent WO2001094611A2)

`DNA_TERMINAL_MM` is cited to SantaLucia & Peyret (2001), patent WO 01/94611 A2.
Tables 2 and 3 of the patent describe 48 terminal-mismatch dimers (32 in
Table 3, 16 in Table 2), and are available in the full-text HTML on Google
Patents: <https://patents.google.com/patent/WO2001094611A2/en>.

```bash
curl -sL 'https://patents.google.com/patent/WO2001094611A2/en' -o patent.html
julia --startup-file=no --project=. test/gold/layer1_constants/extract/extract_santalucia_peyret2001.jl patent.html \
    > test/gold/layer1_constants/data/santalucia_peyret2001_dna_terminal_mm.tsv
```

The Google Patents OCR occasionally mangles base letters in row labels; the
numeric columns are clean and the extraction script pairs the 48 numeric rows
with the canonical SeqFold lookup keys in patent table order (documented in
the script).

Result: **47 of 48** entries match the patent in ΔH° (exact) and ΔG°37
(max |ΔG°37| deviation **0.066 kcal/mol**, tolerance 0.08).

### Known source erratum: GG/CG

The patent Table 2 row for `GG/CG` prints `ΔH = -0.7 ± 0.5`, `ΔS = -19.2 ± 1.3`,
`ΔG°37 = -0.96 ± 0.06`, which violates ΔG°37 = ΔH − TΔS (the printed ΔH gives
+5.25 kcal/mol). The scanned page was checked at 400 dpi; the inconsistency is
in the printed patent, not OCR.

Table 1 of the same patent provides the underlying experimental duplex
(`G·CGATATCGG`: ΔH = -65.7 ± 0.9, ΔS = -183.6 ± 2.2, ΔG°37 = -8.81 ± 0.07)
and its core duplex (`CGATATCG`: ΔH = -51.9 ± 0.6, ΔS = -145.3 ± 1.4,
ΔG°37 = -6.89 ± 0.09). Two equivalent terminal mismatches are present, so
dividing the difference by two gives ΔH = -6.9, ΔS = -19.15,
ΔG°37 = -0.96, with propagated uncertainties matching the patent Table 2
(±0.5, ±1.3, ±0.06). SeqFold therefore adopts `GG/CG => (-6.9, -19.2)` in
`DNA_TERMINAL_MM`; the literal published TSV value stays `-0.7` for provenance
and `santalucia_peyret2001_dna_terminal_mm_corrections.tsv` records the adopted
value. The Layer-1 check validates all 48 rows using that correction.

## Layer 2: experimental Tm (Owczarzy et al. 2008)

Reference:

> Owczarzy R, Moreira BG, You Y, Behlke MA, Walder JA. (2008) Predicting
> stability of DNA duplexes in solutions containing magnesium and monovalent
> cations. *Biochemistry* **47**(19), 5336–5353. doi:10.1021/bi702363u

The article and Supporting Information PDFs were retrieved from Internet
Archive snapshots of the ACS pages (ACS itself returns 403):

```text
https://web.archive.org/web/20170116183724if_/http://pubs.acs.org/doi/pdf/10.1021/bi702363u
https://web.archive.org/web/20170116183945if_/http://pubs.acs.org/doi/suppl/10.1021/bi702363u/suppl_file/bi702363u-file013.pdf
```

```bash
pdftotext -layout owczarzy2008.pdf owczarzy2008.txt
pdftotext -layout owczarzy2008_si.pdf owczarzy2008_si.txt
julia --startup-file=no --project=. test/gold/layer2_tm/extract/extract_owczarzy2008_tm.jl \
    owczarzy2008.txt owczarzy2008_si.txt \
    > test/gold/layer2_tm/data/owczarzy2008_tm.tsv
```

Data: blunt-ended non-self-complementary DNA duplexes, equal 1:1 strands,
Ct = 2 ± 0.2 µM (1000 nM each in `MeltingConditions`). TABLE 1 and TABLE S1 have
no KCl: 2 mM Tris-HCl for 0.5–20 mM Mg2+, 10 mM Tris-HCl for 50–600 mM Mg2+.
Table 1 has 18 duplexes × 9 Mg2+ concentrations; Table S1 has 74 duplexes × 7
Mg2+ concentrations plus a measured 1 M Na+ reference; Table 4 has 12 duplexes
across Mg2+ (0–125 mM) and monovalent K+/Tris+ total concentrations
(1–1005 mM). The TSV contains **1270 rows** (162 Table 1 + 518 Table S1 + 74
Table S1 1 M Na+ + 516 Table 4). Table 4's total `[Mon+]` is passed to SeqFold
as K+ (Tris=0) because the salt model depends on total monovalent cation
concentration.

### Results

Absolute `tm` prediction (all 1270 points):

| subset | n | bias | MAE | RMS | max \|err\| |
|---|---:|---:|---:|---:|---:|
| Table 1 | 162 | +1.03 | 1.39 | 1.74 | 5.60 |
| Table S1 Mg2+ | 518 | +0.90 | 1.55 | 2.05 | 5.70 |
| Table S1 1 M Na+ | 74 | +0.91 | 1.65 | 2.14 | 6.00 |
| Table 4 (mixed Mg2+/K+/Tris) | 516 | +1.25 | 1.66 | 2.03 | 5.90 |
| **all** | **1270** | **+1.06** | **1.58** | **2.01** | **6.00** |

Naive absolute prediction includes the nearest-neighbour model error (the paper
cites a literature standard error of ~1.8 °C for perfectly matched duplexes),
so the check uses aggregate thresholds: MAE ≤ 2.0 °C, RMS ≤ 2.5 °C, max ≤ 7.0 °C.
The positive bias (~+0.9 °C) comes from the NN parameters/sequence set and is
smaller than this standard error.

Salt-correction-only check (Table S1, n = 518): using the experimentally
measured 1 M Na+ Tm as the reference and applying SeqFold's predicted 1/Tm
shift for the Mg2+ buffer reproduces the paper's reported salt-correction
accuracy (paper: average 0.5 °C, max 2.9 °C for the 680-point dataset):

- MAE **0.42 °C**, RMS **0.55 °C**, max \|err\| **2.78 °C**

Thresholds: MAE ≤ 1.0 °C, RMS ≤ 1.2 °C, max ≤ 3.0 °C.

### Salt-branch coverage notes

- Tables 1/S1 have R = √[Mg2+]/[Mon+] > 6 (Mg-dominant branch); Table 4 covers
  R = 0.22–6.0 (monovalent competition branch) and its 60 Mg2+=0 points
  (MAE 1.84, RMS 2.28, max 4.8 °C) exercise the monovalent-only salt correction.
### Owczarzy et al. (2004) Na+ dataset

Reference: Owczarzy R, Vallone PM, Gallo FJ, Paner TM, Lane MJ, Benight AS.
(2004) Effects of sodium ions on DNA duplex oligomers: improved predictions of
melting temperatures. *Biochemistry* **43**(12):3537–3554, doi:10.1021/bi034621r.

Table 2 lists UV Tm for 92 duplexes at five total Na+ concentrations
(69, 119, 220, 621, 1020 mM), Ct = 2 ± 0.2 µM, buffer 3.87 mM NaH2PO4 +
6.13 mM Na2HPO4 + 1 mM Na2EDTA + NaCl (no Tris/K/Mg), 460 measurements:

```bash
pdftotext -layout owczarzy2004.pdf owczarzy2004.txt
julia --startup-file=no --project=. test/gold/layer2_tm/extract/extract_owczarzy2004_tm.jl owczarzy2004.txt \
    > test/gold/layer2_tm/data/owczarzy2004_tm.tsv
```

Results:
- absolute `tm` (n=460): bias +1.03, MAE **1.66**, RMS **2.18**, max **6.3** °C;
- salt-correction-only with measured 1020 mM Na+ reference (n=368):
  MAE **0.48**, RMS **0.62**, max **1.92** °C.

- SantaLucia (1998) reports only regression/parameter tables in its open PNAS
  article; SeqFold implements the later Owczarzy 2004/2008 salt equations, so
  the 1998 26-duplex salt formula is not directly applicable to `tm`.

## Layer 3: folding structure benchmark (ArchiveII)

Reference / provenance:

- ArchiveII benchmark (Sloma & Mathews, 2016), 3,380 sequences (≤512 nt),
  as distributed in Q1Fold Zenodo record 10.5281/zenodo.24330964,
  `q1fold_data.zip` → `data/RNAstralign/ArchiveII_512.csv`.
- `layer3_structure/extract/extract_archiveii_subset.jl` selects a deterministic expanded 80-RNA subset
  (25 tRNA ≤90 nt + 25 5S rRNA ≤125 nt + 25 SRP ≤120 nt + 5 16S rRNA ≤140 nt,
  each group sorted by id and evenly strided) into `layer3_structure/data/archiveii_subset80.csv`;
  `layer3_structure/checks/check_archiveii_structure.jl` folds each sequence and compares the
  predicted dot-bracket with the accepted structure.
- `layer3_structure/extract/extract_archiveii_extended.jl` selects the 234-RNA
  all-family length-stratified validation set
  (`layer3_structure/data/archiveii_extended.csv`), run via
  `layer3_structure/checks/check_archiveii_extended.jl`.

Result (simplified SeqFold Turner model):

- mean sensitivity **0.465**, mean PPV **0.565**, mean F1 **0.506** on 80 RNAs
  (25 tRNA + 25 5S rRNA + 25 SRP + 5 16S rRNA).

Heavy standalone benchmark (`archiveii_subset_heavy.csv`, 125 RNAs, ~2.0 s in
current SeqFold.jl): overall sensitivity 0.405, PPV 0.478,
F1 **0.433**; longer families remain weaker (tmRNA 0.273, 23S rRNA 0.205,
group I intron 0.167) while short families remain stronger (tRNA 0.538,
5S 0.554).
Run it manually with `julia --project=. test/gold/layer3_structure/checks/check_archiveii_heavy.jl`.

Extended standalone validation (`extract_archiveii_extended.jl` selects 234
RNAs covering all nine standard ArchiveII families, stratified across each
family's available length range into `archiveii_extended.csv`; ~30 s):
overall sensitivity **0.327**, PPV **0.388**, F1 **0.352**;
per-family F1: tRNA 0.534, 5S 0.509, SRP 0.436, telomerase 0.376,
23S 0.326, 16S 0.299, RNaseP 0.265, group I intron 0.210, tmRNA 0.103.
Run it manually with
`julia --project=. test/gold/layer3_structure/checks/check_archiveii_extended.jl`;
regression floors are overall sensitivity/PPV/F1 ≥ 0.28/0.28/0.25.
`test/gold/layer3_structure/checks/analyze_archiveii_errors.jl` prints error
patterns (per-family/length and missed-pair classes). Current diagnosis: the
model under-pairs long RNAs (251–512 nt F1 0.239; sensitivity 0.223 vs PPV
0.262) and misses reference pairs broadly across leaf/single/multi-child stem
classes, not only multibranch junctions.

This is a statistical regression benchmark, not a per-sequence exact oracle:
the simplified model lacks coaxial stacking, full dangling-end/terminal-mismatch
context, and RNA special hairpin loops. Regression floors are mean sensitivity,
PPV and F1 ≥ 0.30. The full 3,380-sequence ArchiveII run is intentionally not
part of the routine test suite for runtime reasons.

## Implemented model improvements

- RNA multibranch initiation now follows NNDB Turner 2004:
  `a=9.25, b=0.91, c=-0.63, strain=3.14` with `average asymmetry` and
  three-way strain (ΔG/ΔH from NNDB, checked in Layer 1).

## Known differences / gaps (not failures)

- **RNA multibranch/exterior stacking uses the legacy `_stack` approximation.**
  NNDB-correct terminal-mismatch orientations were isolated by loop type:
  enclosed multibranch (`helix=true`) regressed 80 RNA F1 0.506 -> 0.435 and
  heavy 0.433 -> 0.373; exterior-only (`helix=false`) was neutral (80 0.506,
  heavy 0.433, extended 0.352 vs 0.352) with 80/heavy sensitivity/PPV changes
  within rounding. A subsequent full NNDB stacking-configuration optimizer
  (dangles + terminal mismatches + flush/mismatch-mediated coaxial stacking,
  corrected orientations) was also tested: all loops active gave 80 F1 0.452 /
  heavy 0.404; enclosed-only gave 80 0.455 / heavy 0.389. Both regressed
  strongly and were reverted. Full NNDB stacking remains a future candidate
  only together with other missing model contexts.
- **RNA bulge model:** the NNDB Turner-2004 bulge correction (removing the
  legacy `+0.5` A heuristic, adding AU/GU end penalties and single-C bulge
  terms) is literature-correct and neutral-to-slightly-negative on ArchiveII:
  80 RNA F1 0.506 vs 0.510 legacy, heavy 0.433 vs 0.435, extended 0.352 vs
  0.351 legacy. It is kept as the documented NNDB model rather than tuned to
  the regression benchmark.
- **NNDB's DNA section is not the SantaLucia & Hicks (2004) set.** It is the
  RNAstructure DNA parameter set (Reuter & Mathews 2010), which differs from
  SeqFold's declared sources in many values. NNDB DNA values must therefore
  not be used to change SeqFold DNA constants; DNA is verified against the
  primary SantaLucia & Hicks paper instead (see above).
- **DNA_TRI_TETRA_LOOPS** is now verified against supplemental Table S1.
  `DNA_MULTIBRANCH_S2` is extracted, but the current DNA multibranch model
  uses a linear fit rather than a Table S2 lookup, so it is not asserted as a
  table check. `DNA_NN["init_G/C"] = (0,0)` is implicit (not a Table 1 row).
- **DNA loop sizes not published in Table 4** (11, 13, 15, 17, 19, 21–24,
  26–29): comparing our stored values with Equation 7 extrapolated from the
  nearest published Table 4 size, 35 of 39 values agree within 0.1 kcal/mol
  (27 within 0.05) and the largest deviation is 0.234 kcal/mol (`INTERNAL:13`);
  deviations reflect the paper's 0.1 rounding / anchor choice in extrapolation.
  They are not asserted by the Layer-1 TSV.
- **DNA loop tables** carry ΔH = 0 and encode only ΔG°37 via ΔS, matching
  the paper's assumption that loop enthalpy increments are zero.
