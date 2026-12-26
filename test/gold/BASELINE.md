# SeqFold.jl gold baseline

Current independent gold-validation baseline for SeqFold.jl 0.5.0. Gold data
and checks are built from published primary sources, independently of
`seqfold.py`/Biopython outputs. Use this file as the reference baseline before
model or performance work.

## How to reproduce

`Pkg.test()` runs the routine gold checks (Layer 1 constants, Layer 2 Tm
datasets and the 80-RNA ArchiveII gate). Heavy/extended ArchiveII checks are
standalone benchmarks.

```bash
julia --project=. -e 'using Pkg; Pkg.test()'   # routine checks
# standalone checks:
julia --project=. test/gold/layer1_constants/checks/check_nndb_turner2004.jl
julia --project=. test/gold/layer1_constants/checks/check_santalucia2004_dna.jl
julia --project=. test/gold/layer1_constants/checks/check_santalucia_peyret2001.jl
julia --project=. test/gold/layer2_tm/checks/check_owczarzy2008_tm.jl
julia --project=. test/gold/layer2_tm/checks/check_owczarzy2004_tm.jl
julia --project=. test/gold/layer3_structure/checks/check_archiveii_structure.jl
julia --project=. test/gold/layer3_structure/checks/check_archiveii_heavy.jl
julia --project=. test/gold/layer3_structure/checks/check_archiveii_extended.jl
```

`Pkg.test()` summary at this baseline: `Gold parameter constants 24/24`,
`Aqua.jl 11/11`, `JET.jl 1/1`, remaining package test suites pass.

## Layer 1 — thermodynamic constants

| Check | Source | Entries | Result | Max deviation |
|---|---|---:|---|---|
| RNA constants | NNDB Turner 2004 (Mathews et al., PNAS 2004) | 12413 | 0 failures | ΔG°37 0.0154 kcal/mol; ΔH° 0.0 |
| DNA Tables 1–4 + suppl. Table S1 | SantaLucia & Hicks (2004) | 271 | 0 failures | ΔG°37 0.0629 kcal/mol; ΔH° 0.0 |
| DNA terminal mismatches | Patent WO2001094611A2 (SantaLucia & Peyret 2001) | 48 checked (GG/CG ΔH corrected from Table 1) | 0 failures | ΔG°37 0.066 kcal/mol; ΔH° 0.0 |

DNA Table 1–4 + S1 split: NN/initiation 13 (max |ΔG°37| 0.0147),
internal mismatches 48 (0.0629), dangling ends 32 (0.0610),
loops 47 (0.0154), tri/tetra loops 131 (0.0139). Tolerances: ΔG°37 ≤ 0.08 kcal/mol,
ΔH° ≤ 0.11 kcal/mol (table rounding; ΔS stored to 0.1 e.u.).

Known residual gaps:
- `DNA_TRI_TETRA_LOOPS` corrected from the now-available supplemental Table S1
  (previous ΔS sign flip fixed; 131 entries verified). `DNA_MULTIBRANCH_S2`
  extracted for reference; current DNA multibranch is a linear fit, not a
  table lookup.
- `GG/CG` terminal mismatch source erratum: patent Table 2 prints
  (−0.7/−19.2/−0.96); Table 1 full/core duplex reconstruction gives
  ΔH = −6.9, ΔS = −19.15, ΔG°37 = −0.96. SeqFold adopts (−6.9, −19.2) and the
  gold correction TSV records the provenance; all 48 terminal-mismatch entries
  are now checked.
- DNA extrapolated loop sizes not in Table 4: 35/39 within 0.1 kcal/mol of
  Equation 7 (max 0.234 kcal/mol, `INTERNAL:13`); not asserted.

## Layer 2 — experimental Tm (Owczarzy et al., Biochemistry 2008)

1270 rows from Tables 1, S1 and 4 (92 duplexes; Ct = 2 µM total;
Mg2+ buffers with 2/10 mM Tris; mixed Mg/K/Tris in Table 4).

Absolute `SeqFold.tm` predictions:

| Subset | n | bias | MAE | RMS | max \|err\| |
|---|---:|---:|---:|---:|---:|
| Table 1 | 162 | +1.03 | 1.39 | 1.74 | 5.60 |
| Table S1 Mg2+ | 518 | +0.90 | 1.55 | 2.05 | 5.70 |
| Table S1 1 M Na+ | 74 | +0.91 | 1.65 | 2.14 | 6.00 |
| Table 4 mixed | 516 | +1.25 | 1.66 | 2.03 | 5.90 |
| **All** | **1270** | **+1.06** | **1.58** | **2.01** | **6.00** |

Regression bounds: absolute MAE ≤ 2.0 °C, RMS ≤ 2.5 °C, max ≤ 7.0 °C
(nearest-neighbour prediction standard error ~1.8 °C).

Salt-correction-only check (Table S1, n=518, using measured 1 M Na+ as
reference): MAE 0.42 °C, RMS 0.55 °C, max 2.78 °C — reproduces the paper's
reported 0.5 °C average / 2.9 °C max accuracy. Bounds: MAE ≤ 1.0, RMS ≤ 1.2,
max ≤ 3.0 °C.

Table 4 Mg2+=0 subset (n=60, monovalent branch): MAE 1.84, RMS 2.28,
max 4.8 °C.

Owczarzy et al. (2004) Table 2 (92 duplexes × 5 Na+ concentrations, 460 points):
absolute bias +1.03, MAE 1.66, RMS 2.18, max 6.3 °C; salt-only (measured
1020 mM reference, n=368): MAE 0.48, RMS 0.62, max 1.92 °C.

Bommarito et al. (2000) Table 1 overhang/core duplexes (n=38: 33 overhang
duplexes + 5 core; 1 M NaCl reference conditions, 10⁻⁴ M total strand
concentration) using `tm(...; overhangs=true)`:
overall bias −0.97 °C, MAE 1.41, RMS 1.91, max 4.10 °C; overhang subset n=33
bias −0.95, MAE 1.45, RMS 1.92, max 4.10; dangle5 n=17 MAE 1.51/RMS 2.05;
dangle3 n=16 MAE 1.39/RMS 1.78; core n=5 MAE 1.14/RMS 1.84. Regression bounds
for all/overhang: MAE ≤ 2.0, RMS ≤ 2.5, max ≤ 5.0 °C. The check also verifies
`tm_cache` consistency and equal-length core behavior.

Layer 2 gaps: SantaLucia 1998 open PNAS has no raw Tm table and its salt
formula is superseded in `tm.jl`; no RNA/DNA hybrid or RNA duplex Tm dataset.

## Folding salt correction baseline

- Added an opt-in DNA-only monovalent salt correction for `fold`, `dg` and
  `dg_cache` (`salt` keyword, mM total monovalent cations, 50–1100 mM;
  SantaLucia & Hicks 2004 Eqs. 4–5: per canonical stack
  `ΔS += 0.368 ln([Mon+])` cal/K/mol). The default `salt=nothing` path remains
  the exact 1 M NaCl reference and is byte-identical to the previous baseline.
- All gold checks were rerun after the change with unchanged results:
  Layer-1 constants 271/13/47 and NNDB 12413 entries; Layer-2 Tm metrics
  (Owczarzy 2008 n=1270 bias +1.06, MAE 1.58, RMS 2.01, max 6.0 °C; Owczarzy
  2004 n=460 bias +1.03, MAE 1.66, RMS 2.18, max 6.3 °C); ArchiveII structure
  F1 0.506 (80), heavy-125 F1 0.433, extended-234 F1 0.352.
- No salt-mode structural gold re-baseline is applicable: the ArchiveII sets
  are RNA and explicit RNA salt conditions are rejected until a primary-source
  RNA salt model/dataset is available; there is no DNA structural gold set.
  Salt-mode validation is by primary-source reference tests (SantaLucia &
  Hicks 2004 worked example and monotonic/temperature checks), not by tuning
  gold data or regression floors.

## Tm dangling-end baseline

- Added opt-in terminal dangling-end support for DNA `tm`/`tm_cache` via the
  `overhangs` keyword using the 32 Bommarito et al. (2000) dangling-end entries
  already present in `DNA_DE` (64 keys including reverse-string aliases) and
  checked in Layer 1 against SantaLucia & Hicks (2004) Table 3 (`DE: n=32`,
  max |ΔG37| 0.061, max |ΔH| 0.0). The default equal-length path is unchanged
  and preserves `DimensionMismatch` for unequal lengths.
- All gold checks were rerun after the change with unchanged results: Layer-1
  constants and DE; Layer-2 Tm metrics unchanged; ArchiveII structure F1 0.506
  (80), heavy-125 F1 0.433, extended-234 F1 0.352. No new experimental Tm
  overhang dataset is present in the repository; overhang validation is the
  Bommarito table/reference worked-example tests plus the default snapshot
  (`test/benchmarks/tm_dangling_default_snapshot.md`).
- Default-path equal-length allocations are unchanged and Chairmarks impact is
  recorded in `test/benchmarks/tm_dangling_default_impact.csv`.

## Implemented model improvements

- RNA special hairpins (triloop/tetraloop/hexaloop total loop ΔG°37/ΔH°).
- RNA AU/GU helix-end penalty, UU/GA and GG first-mismatch bonuses, special
  GU closure, C3 and all-C loop penalties.
- RNA internal loops: NNDB Turner-2004 1x1/1x2/2x2 tables and generic
  initiation/asymmetry/AU-GU closure/terminal-mismatch terms (worked examples
  2x2 -1.1, 1x5 +5.1, 2x3 +1.3 reproduced within 0.01 kcal/mol).
- RNA multibranch initiation per NNDB Turner 2004 (average asymmetry + strain;
  parameters a=9.25,b=0.91,c=-0.63,strain=3.14).
- NNDB RNA large-loop extrapolation (>30 nt) uses the `1.75 RT ln(n/30)`
  continuation for RNA hairpins/bulges/internal loops (legacy coefficient was
  `2.44`); this is literature-correct and left the ArchiveII metrics unchanged.
- ArchiveII metrics: 80-RNA F1 0.506 (sens 0.465, PPV 0.565), heavy-125 F1
  0.433, extended-234 F1 0.352.

## Layer 3 — folding structure benchmark (ArchiveII)

Deterministic expanded subset `layer3_structure/data/archiveii_subset80.csv`: 25 tRNA (≤90 nt) +
25 5S rRNA (≤125 nt) + 25 SRP (≤120 nt) + 5 16S rRNA (≤140 nt) from ArchiveII
(Sloma & Mathews, 2016; Q1Fold Zenodo record 10.5281/zenodo.24330964).

| Metric | Baseline |
|---|---:|
| n sequences | 80 |
| mean sensitivity | 0.465 |
| mean PPV | 0.565 |
| mean F1 | 0.506 |

Heavy standalone subset (125 RNAs including longer families; not in routine
`Pkg.test()`, ~2.0 s): overall sens 0.405, PPV 0.478, F1 0.433;
per-family F1: tRNA 0.538, 5S 0.554, 16S 0.396, SRP 0.400, RNaseP 0.346,
telomerase 0.402, tmRNA 0.273, 23S 0.205, group I intron 0.167.

Extended standalone subset (234 RNAs covering all nine standard families,
length-stratified; not in routine `Pkg.test()`, ~30 s): overall sens 0.327,
PPV 0.388, F1 0.352; per-family F1: tRNA 0.534, 5S 0.509, SRP 0.436,
telomerase 0.376, 23S 0.326, 16S 0.299, RNaseP 0.265, group I intron 0.210,
tmRNA 0.103.

Regression floors: routine 80-RNA subset mean sensitivity, PPV and F1 ≥ 0.30;
extended subset mean sensitivity/PPV/F1 ≥ 0.28/0.28/0.25 (floors only, not
quality targets). The baseline is limited by SeqFold's simplified stacking
approximation relative to full Turner/RNAstructure: special hairpins, bulge
terms, internal-loop tables and basic multibranch initiation are implemented
(see above), while multibranch/exterior stacking still uses the legacy
`_stack` approximation and full coaxial/stacking configurations remain future
model work.

## Rejected/diagnostic accuracy experiments

- NNDB-correct terminal-mismatch orientations for branch stacking were
  isolated by loop type after adding the extended benchmark. Enclosed
  multibranch (`helix=true`) TMM regressed all sets (80 0.506 -> 0.435, heavy
  0.433 -> 0.373); exterior-only TMM was neutral (80 0.506, heavy 0.433,
  extended 0.352 vs 0.352). A full NNDB stacking-configuration optimizer
  (dangles + TMM + flush/mismatch-mediated coaxial stacking, corrected
  orientations) was also tested and regressed: full 80 F1 0.452 / heavy 0.404;
  enclosed-only 80 0.455 / heavy 0.389. All experiments were reverted; legacy
  `_stack` branch stacking is retained as an empirical simplified-model
  approximation. Full NNDB stacking-configuration optimization should only be
  revisited together with other missing contexts.
- NNDB bulge correction is retained: on the extended 234-RNA set it gives F1
  0.352 vs 0.351 with the old bulge heuristic (80: 0.506 vs 0.510; heavy:
  0.433 vs 0.435), i.e. approximately neutral while matching the NNDB model.
- Correcting the cyclic NNDB average-asymmetry geometry for enclosed
  multibranch loops was tested: 80 F1 0.505, heavy 0.427 vs baseline 0.506/0.433;
  reverted.
- Extended error analysis (`analyze_archiveii_errors.jl`): long sequences
  (251–512 nt) have F1 0.239 (sens 0.223, PPV 0.262); the model predicts 13481
  pairs vs 15657 reference pairs on extended, with high missed-pair rates across
  leaf/single/multi-child stem classes (~65–90% missed), so the dominant gap is
  under-pairing of long RNAs rather than a specific multibranch-junction count
  deficit (predicted vs reference multibranch-pair counts are comparable).

## Baseline interpretation

- Layer 1 and salt-correction Layer 2 are strict literature checks: any failure
  is a correctness regression.
- Absolute Tm and ArchiveII structure metrics are statistical baselines for
  future model improvements; thresholds are regression floors derived from
  published accuracy or stored below the baseline, not tuned constants.
- No source constants or algorithms are to be changed to raise metrics without
  new literature evidence and an explicit decision.
