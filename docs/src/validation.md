# Validation and gold baseline

SeqFold.jl is validated against an independent gold base built from published
primary sources — not against the outputs of `seqfold.py` or Biopython. The
repository source of truth is
[`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md);
dataset and extraction notes are in
[`test/gold/README.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/README.md).
This page summarises the method and the current baseline. Layer 2 details are on
[Melting Temperature](tm.md) and Layer 3 details on [Sequence Folding](fold.md).

## How to read these numbers

- Layer 1 constants and the Layer 2 salt-correction checks are strict literature
  checks: any failure is a correctness regression.
- Absolute $T_m$ and ArchiveII structure metrics are statistical baselines, not
  quality targets. Thresholds are regression floors derived from published
  accuracy or stored below the baseline.
- Source constants and algorithms are not changed to raise benchmark metrics
  without new literature evidence and an explicit model decision.

## Layer 1 — thermodynamic constants

| Check | Source | Entries | Result | Max deviation |
|---|---|---:|---|---|
| RNA constants | NNDB Turner 2004 (Mathews et al., PNAS 2004) | 12413 | 0 failures | ΔG°37 0.0154 kcal/mol; ΔH° 0.0 |
| DNA Tables 1–4 + suppl. Table S1 | SantaLucia & Hicks (2004) | 271 | 0 failures | ΔG°37 0.0629 kcal/mol; ΔH° 0.0 |
| DNA terminal mismatches | Patent WO2001094611A2 (SantaLucia & Peyret 2001) | 48 checked (GG/CG ΔH corrected from Table 1) | 0 failures | ΔG°37 0.066 kcal/mol; ΔH° 0.0 |

Tolerances: ΔG°37 ≤ 0.08 kcal/mol, ΔH° ≤ 0.11 kcal/mol (table rounding;
ΔS stored to 0.1 e.u.). DNA Tables 1–4 + S1 breakdown: NN/initiation 13
(max |ΔG°37| 0.0147), internal mismatches 48 (0.0629), dangling ends 32
(0.0610), loops 47 (0.0154), tri/tetra loops 131 (0.0139).

!!! note "Known gaps"
    - `DNA_TRI_TETRA_LOOPS` is verified against supplemental Table S1 (131
      entries). `DNA_MULTIBRANCH_S2` is extracted for reference, but the current
      DNA multibranch model uses a linear fit rather than a Table S2 lookup.
    - `GG/CG` terminal mismatch source erratum: the patent Table 2 prints
      (−0.7/−19.2/−0.96); Table 1 full/core duplex reconstruction gives
      ΔH = −6.9, ΔS = −19.15, ΔG°37 = −0.96. SeqFold adopts (−6.9, −19.2) and
      documents the correction in the gold corrections TSV.
    - DNA extrapolated loop sizes not in Table 4: 35/39 are within 0.1 kcal/mol
      of Equation 7 (max deviation 0.234 kcal/mol, `INTERNAL:13`); these are
      not asserted by the Layer 1 TSV.

Checks and extracted tables:
[`layer1_constants`](https://github.com/phlaster/SeqFold.jl/tree/master/test/gold/layer1_constants)
([NNDB Turner 2004](https://rna.urmc.rochester.edu/NNDB/),
[SantaLucia 2004](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer1_constants/checks/check_santalucia2004_dna.jl),
[SantaLucia & Peyret 2001](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer1_constants/checks/check_santalucia_peyret2001.jl)).

## Layers 2 and 3

- **Layer 2 — melting temperature.** Absolute $T_m$ and salt-correction-only
  checks against the Owczarzy 2004 and 2008 experimental datasets, plus the
  Bommarito 2000 overhang/core duplex dataset, on
  [Melting Temperature](tm.md).
- **Layer 3 — structure.** Sensitivity / PPV / F1 on the ArchiveII benchmark at
  three scales, on [Sequence Folding](fold.md).

## Layer 2 — Tm accuracy (experimental gold)

Absolute `Tm` prediction errors against experimental ground truth (source data
and regression bounds are in `test/gold/BASELINE.md`):

| Dataset | n | bias (°C) | MAE (°C) | RMSE (°C) | max \|err\| (°C) |
|---|---:|---:|---:|---:|---:|
| Owczarzy 2008 (Tables 1, S1, 4) | 1270 | +1.06 | 1.58 | 2.01 | 6.00 |
| Owczarzy 2004 (Table 2) | 460 | +1.03 | 1.66 | 2.18 | 6.30 |
| Bommarito 2000 overhang/core | 38 | -0.97 | 1.41 | 1.91 | 4.10 |

`seqfold` 0.10.2 exposes only a `pcr` boolean for `Tm` and has no buffer
condition controls, so the overlaid gray bars on the Owczarzy 2008 and 2004
panels show seqfold 0.10.2 evaluated with its default `pcr=True` settings, not
the experimental ion conditions. **These seqfold results are provided for
reference only** and are not part of the validated accuracy comparison. Bommarito 2000 is not overlaid (it has dangling ends and different
ion conditions). Colored bars show SeqFold prediction error
(`pred - experimental`) with red median lines and per-panel bias/MAE/RMSE:

![Tm prediction error distribution](assets/tm_error_histogram.png)

*Gray `seqfold` bars are shown for reference only; they use default conditions,
not the experimental buffer conditions.*


## Reproducing the checks

`Pkg.test()` runs the routine gold checks (Layer 1 constants, Layer 2 Tm
datasets and the 80-RNA ArchiveII gate). Heavy and extended ArchiveII checks
are standalone benchmarks.

```bash
julia --project=. -e 'using Pkg; Pkg.test()'   # routine checks
```

Standalone checks:

```bash
julia --project=. test/gold/layer1_constants/checks/check_nndb_turner2004.jl
julia --project=. test/gold/layer1_constants/checks/check_santalucia2004_dna.jl
julia --project=. test/gold/layer1_constants/checks/check_santalucia_peyret2001.jl
julia --project=. test/gold/layer2_tm/checks/check_owczarzy2008_tm.jl
julia --project=. test/gold/layer2_tm/checks/check_owczarzy2004_tm.jl
julia --project=. test/gold/layer2_tm/checks/check_bommarito2000_tm.jl
julia --project=. test/gold/layer3_structure/checks/check_archiveii_structure.jl
julia --project=. test/gold/layer3_structure/checks/check_archiveii_heavy.jl
julia --project=. test/gold/layer3_structure/checks/check_archiveii_extended.jl
```

For the complete release gate (including Heavy/Extended ArchiveII) run
`bash test/gold/pre_release_check.sh`; the same command is used by the
`Pre-release validation` GitHub Actions workflow.

Current baseline: `Gold parameter constants 33/33`, `Aqua.jl 11/11`,
`JET.jl 1/1`, remaining package test suites pass. The check scripts and
extracted data live under
[`test/gold/`](https://github.com/phlaster/SeqFold.jl/tree/master/test/gold).
