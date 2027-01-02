# SeqFold.jl gold baseline

1.0 development baseline. Gold data and checks are built from published
primary sources, independently of `seqfold.py`/Biopython. This file is the
reference for gold datasets, metrics, thresholds and known gaps.

## Reproduce

`Pkg.test()` runs the routine checks below plus Aqua/JET; standalone commands:

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
julia --startup-file=no --project=. test/gold/layer1_constants/checks/check_nndb_turner2004.jl
julia --startup-file=no --project=. test/gold/layer1_constants/checks/check_santalucia2004_dna.jl
julia --startup-file=no --project=. test/gold/layer1_constants/checks/check_santalucia_peyret2001.jl
julia --startup-file=no --project=. test/gold/layer2_tm/checks/check_owczarzy2008_tm.jl
julia --startup-file=no --project=. test/gold/layer2_tm/checks/check_owczarzy2004_tm.jl
julia --startup-file=no --project=. test/gold/layer2_tm/checks/check_bommarito2000_tm.jl
julia --startup-file=no --project=. test/gold/layer3_structure/checks/check_archiveii_structure.jl
julia --startup-file=no --project=. test/gold/layer3_structure/checks/check_archiveii_heavy.jl
julia --startup-file=no --project=. test/gold/layer3_structure/checks/check_archiveii_extended.jl
```

Current `Pkg.test()`: Gold parameter constants 33/33, Aqua 11/11, JET 1/1,
remaining suites pass.

## Layer 1 — constants

| Check | Source | Entries | Result | Max deviation |
|---|---|---:|---|---|
| RNA constants | NNDB Turner 2004 | 12413 | 0 failures | ΔG°37 0.0154 kcal/mol; ΔH° 0.0 |
| DNA Tables 1–4 + S1 | SantaLucia & Hicks 2004 | 271 | 0 failures | ΔG°37 0.0629 kcal/mol; ΔH° 0.0 |
| DNA terminal mismatches | WO2001094611A2 (SantaLucia & Peyret 2001) | 48 (GG/CG corrected from Table 1) | 0 failures | ΔG°37 0.066 kcal/mol; ΔH° 0.0 |

DNA breakdown: NN/initiation 13 (max |ΔG°37| 0.0147), internal mismatches 48
(0.0629), dangling ends 32 (0.0610), loops 47 (0.0154), tri/tetra loops 131
(0.0139). Tolerances: ΔG°37 ≤ 0.08 kcal/mol, ΔH° ≤ 0.11 kcal/mol.

Known deviations and limits:
- `GG/CG` terminal mismatch: patent Table 2 prints ΔH=-0.7, ΔS=-19.2,
  ΔG°37=-0.96; Table 1 full/core duplex reconstruction gives ΔH=-6.9,
  ΔS=-19.15, ΔG°37=-0.96. Adopted `(-6.9, -19.2)`. The literal source TSV and
  `santalucia_peyret2001_dna_terminal_mm_corrections.tsv` preserve provenance;
  all 48 entries are checked.
- `DNA_MULTIBRANCH_S2` is extracted for reference; the DNA multibranch model is
  a linear fit, not a table lookup.
- DNA loop extrapolations outside Table 4: 35/39 within 0.1 kcal/mol of
  Equation 7 (max 0.234 kcal/mol, `INTERNAL:13`); not asserted.

## Layer 2 — Tm

Owczarzy et al. (2008), 1270 rows from Tables 1, S1 and 4 (92 duplexes,
Ct=2 µM; Table 4 mixed Mg/K/Tris):

| Subset | n | bias | MAE | RMS | max |
|---|---:|---:|---:|---:|---:|
| Table 1 | 162 | +1.03 | 1.39 | 1.74 | 5.60 |
| Table S1 Mg2+ | 518 | +0.90 | 1.55 | 2.05 | 5.70 |
| Table S1 1 M Na+ | 74 | +0.91 | 1.65 | 2.14 | 6.00 |
| Table 4 mixed | 516 | +1.25 | 1.66 | 2.03 | 5.90 |
| **All** | **1270** | **+1.06** | **1.58** | **2.01** | **6.00** |

Bounds: MAE ≤ 2.0, RMS ≤ 2.5, max ≤ 7.0 °C (NN standard error ~1.8 °C).
Salt-correction-only (Table S1, n=518, measured 1 M Na+ reference):
MAE 0.42, RMS 0.55, max 2.78 °C (bounds ≤1.0/1.2/3.0); Table 4 Mg2+=0
(n=60): MAE 1.84, RMS 2.28, max 4.8 °C.

Owczarzy et al. (2004) Table 2 (460 points): absolute bias +1.03, MAE 1.66,
RMS 2.18, max 6.3 °C; salt-only (n=368, 1020 mM reference): MAE 0.48, RMS 0.62,
max 1.92 °C.

Bommarito et al. (2000) Table 1 overhang/core duplexes (n=38: 33 overhang + 5
core; 1 M NaCl, 10⁻⁴ M total strand):

| Subset | n | bias | MAE | RMS | max |
|---|---:|---:|---:|---:|---:|
| All | 38 | -0.97 | 1.41 | 1.91 | 4.10 |
| Overhang | 33 | -0.95 | 1.45 | 1.92 | 4.10 |
| 5′ dangling | 17 | -1.05 | 1.51 | 2.05 | 4.10 |
| 3′ dangling | 16 | -0.85 | 1.39 | 1.78 | 3.70 |
| Core | 5 | -1.06 | 1.14 | 1.84 | 4.00 |

Bounds for all/overhang: MAE ≤ 2.0, RMS ≤ 2.5, max ≤ 5.0 °C. Check also verifies
equal-length core behavior.

Tm gaps: SantaLucia (1998) open PNAS has no raw Tm table and its salt formula
is superseded in `tm.jl`; no RNA/DNA hybrid or RNA duplex Tm dataset.

## Layer 3 — ArchiveII folding structure

| Subset | n | sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| Routine 80-RNA | 80 | 0.465 | 0.565 | 0.506 |
| Heavy 125-RNA | 125 | 0.405 | 0.478 | 0.433 |
| Extended 234-RNA | 234 | 0.327 | 0.388 | 0.352 |

Routine subset runs in `Pkg.test()`; heavy (~2 s) and extended (~30 s) are
standalone. Floors: 80-RNA sensitivity/PPV/F1 ≥ 0.30; extended ≥ 0.28/0.28/0.25.
Extended weak families: tmRNA F1 0.103, group I intron 0.210. Long sequences
(251–512 nt): F1 0.239 (sens 0.223, PPV 0.262). Extended predicted 13481 pairs
vs 15657 reference; dominant gap is under-pairing of long RNAs.

Model limits: RNA special hairpins, AU/GU helix-end, UU/GA and GG mismatches,
special GU closure, C3/all-C loop penalties, NNDB internal-loop tables,
multibranch initiation and 1.75 RT large-loop continuation are implemented.
Multibranch/exterior stacking uses the legacy `_stack` approximation; full
coaxial/stacking configurations are not implemented.

Rejected/reverted experiments: full NNDB stacking/TMM configuration regressed
(80 0.452/heavy 0.404; enclosed-only 0.455/0.389; enclosed multibranch TMM
80 0.435/heavy 0.373); exterior TMM neutral (0.506/0.433/0.352); cyclic
multibranch asymmetry correction regressed (80 0.505/heavy 0.427). NNDB bulge
correction retained (extended 0.352 vs 0.351 old; 80 0.506 vs 0.510; heavy
0.433 vs 0.435).

## Model options and interpretation

- `salt` is opt-in DNA-only monovalent correction (mM, 50–1100) on `fold`/`dg`/
  batch; `salt=nothing` is the 1 M NaCl reference unchanged.
  Explicit RNA salt throws `ArgumentError`; no RNA structural salt re-baseline.
- `overhangs` is opt-in DNA dangling-end support for `tm` and pair
  batch; default equal-length behavior is unchanged.
- Layer 1 and salt-correction Layer 2 are strict literature checks. Absolute Tm
  and ArchiveII metrics are statistical regression baselines, not tuned
  targets. Do not change constants or algorithms without literature evidence
  and an explicit decision.

## Layer 5 — mismatch-duplex Tm (Oliveira et al. 2020)

Source and provenance are recorded in `source_manifest.tsv` and
`layer5_mismatch_tm/README.md`. All 4096 ESI Table S1 rows are included:
64 canonical, 576 single, 1728 double and 1728 triple mismatches.
`Tm_measured_C` is the experimental target; source `Ti0`/`tau` are retained
only as provenance and are not evaluation targets. The model check uses
`MeltingConditions(500, 500, 50, 0, 0, 0, 0)` (1.0 µM total strands split
equally), mapping only the 50 mM NaCl component; the 10 mM sodium phosphate
buffer, pH 7.4 and fluorescein/dabcyl labels are explicit limitations.

Full-table baseline (SeqFold `tm`, °C):

| Subset | n | bias | MAE | RMS | max |
|---|---:|---:|---:|---:|---:|
| canonical | 64 | -5.17 | 5.17 | 5.24 | 6.90 |
| single | 576 | -2.93 | 3.02 | 3.25 | 6.00 |
| double | 1728 | -0.55 | 1.89 | 2.44 | 11.1 |
| triple | 1728 | +1.88 | 2.64 | 3.26 | 11.0 |
| **All** | **4096** | **+0.07** | **2.41** | **2.99** | **11.1** |

Deterministic sequence splits (FNV-1a of aligned duplex): train n=2788
(bias +0.11, MAE 2.42, RMS 2.99, max 11.1), val n=638 (+0.08, 2.33, 2.92,
9.8), test n=670 (-0.11, 2.45, 3.01, 9.9) °C. Routine CI uses the 256-row
core subset (all 64 canonical + 64 evenly spaced rows per mismatch class;
overall MAE 3.14, RMS 3.66 °C). No independent mismatch-Tm cross-publication
holdout is available in this scope; Oliveira rows are not merged with
Owczarzy/Bommarito/SantaLucia Tm data. No Tm uncertainties are reported by
the source (`Tm_uncertainty_C` is empty).

## Layer 6 — DNA hairpin folding thermodynamics

### Ke et al. (2025) Array Melt

27,732 unique sequences after the source two-state/Tm-range filter; the model
check compares `dg(seq; temp=37, molecule=:dna)` at the default 1 M Na+ state
against the source's derived 1 M Na+-corrected `dG_37`
(`arr_v1_1M_n=27732.csv`). Buffer-fit values at 25 mM NaCl + 50 mM HEPES pH 8.0
(Array Melt surface assay) remain separate columns and are not mixed into this
metric. Source `arr_v0` (30,872 pre-two-state), `arr_v1_adjusted` (undocumented)
and raw fluorescence pickles are excluded as documented in the layer README;
`WB3`/`WB_controls260871` is the only renamed ID and is joined by sequence and
target structure.

Full-table baseline (kcal/mol):

| Series | n | bias | MAE | RMS | max |
|---|---:|---:|---:|---:|---:|
| WatsonCrick | 2027 | -2.67 | 2.67 | 2.78 | 4.72 |
| TRIloop | 1168 | -0.23 | 0.57 | 0.72 | 4.86 |
| TETRAloop | 4691 | -0.67 | 1.01 | 1.22 | 6.24 |
| VARloop | 5 | -3.08 | 3.08 | 3.10 | 3.40 |
| Bulges | 9097 | -2.04 | 2.07 | 2.40 | 8.78 |
| MisMatches | 10725 | -2.70 | 2.84 | 3.24 | 7.82 |
| External | 19 | -4.31 | 4.31 | 4.40 | 6.14 |
| **All** | **27732** | **-2.03** | **2.17** | **2.61** | **8.78** |

Deterministic sequence splits: train n=19367 (bias -2.03, MAE 2.17, RMS 2.61,
max 8.78), val n=4196 (-2.04, 2.18, 2.62, 7.68), test n=4169 (-2.04, 2.17,
2.61, 7.47) kcal/mol. Routine CI uses the 344-row core subset (up to 64 evenly
spaced sequences per series; all small series; overall MAE 1.95, RMS 2.40).
Bulk-UV subset (paper: 116 samples / 85 variants) is unresolved: the Zenodo
TableS2 has only 12 metadata rows without Tm values, so zero rows are imported
(manifest row `ke2025_bulk_uv`).

### Vallone et al. (1999) short DNA hairpins (independent cross-publication holdout)

28 hairpins; UV van't Hoff and DSC calorimetric values are separate targets.
Model: `dg(seq; temp=20, molecule=:dna, salt=115)` versus ΔG at 293.15 K.
Phosphate/EDTA/pH and the simplified salt mapping remain explicit limitations.
All rows are retained; flags preserve the paper's non-two-state discussion
(`gross_non_two_state_flag` matches all six named gross cases; the paper's
reported count of 10 versus 11 rows exceeding >9% ΔΔH on rounded tables is
documented as unresolved).

| Target | n | bias | MAE | RMS | max |
|---|---:|---:|---:|---:|---:|
| ΔG_vH (all) | 28 | -0.28 | 0.60 | 0.73 | 1.50 |
| ΔG_cal (all) | 28 | -1.00 | 1.04 | 1.14 | 1.90 |
| ΔG_vH (two-state flag=no) | 17 | -0.48 | 0.66 | 0.76 | 1.40 |
| ΔG_cal (two-state flag=no) | 17 | -1.01 | 1.08 | 1.16 | 1.90 |

All values in kcal/mol. Ke 2025 and Vallone 1999 are never pooled; Vallone is
an independent publication/condition holdout rather than a Ke training split.
