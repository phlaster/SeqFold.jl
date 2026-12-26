# SeqFold.jl gold baseline

Pre-1.0 development baseline. Gold data and checks are built from published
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

Current `Pkg.test()`: Gold parameter constants 32/32, Aqua 11/11, JET 1/1,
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
`tm_cache` consistency and equal-length core behavior.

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
  `dg_cache` and batch; `salt=nothing` is the 1 M NaCl reference unchanged.
  Explicit RNA salt throws `ArgumentError`; no RNA structural salt re-baseline.
- `overhangs` is opt-in DNA dangling-end support for `tm`/`tm_cache` and pair
  batch; default equal-length behavior is unchanged.
- Layer 1 and salt-correction Layer 2 are strict literature checks. Absolute Tm
  and ArchiveII metrics are statistical regression baselines, not tuned
  targets. Do not change constants or algorithms without literature evidence
  and an explicit decision.
