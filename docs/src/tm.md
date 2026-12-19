# Melting Temperature Calculation

[`SeqFold.jl`](https://github.com/phlaster/SeqFold.jl) provides functions for calculating DNA melting temperatures using nearest-neighbor thermodynamics.

## Showcase

```julia
julia> seq = "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT";

julia> tm(seq) # melting at PCR conditions, same as tm(seq, conditions=:pcr)
80.4

julia> MeltingConditions(:pcr) # here they are as a preset inherited from seqfold library
MeltingConditions (PCR preset)
  • NEB PCR buffer conditions for Taq DNA Polymerase
  • seq1 concentration: 250.0 nM (typical primer concentration)
  • seq2 concentration: 0.0 nM (asymmetric PCR)
  • Mg²⁺: 1.5 mM (optimal for Taq DNA Polymerase per NEB guidelines)
  • K⁺: 50.0 mM
  • Tris: 2.0 mM
  • dNTPs: 0.2 mM

julia> tm(seq, Mg=5) # altering default conditions
81.4

julia> MeltingConditions(:std) # second preset, inherited from seqfold library
MeltingConditions (standard preset)
  • Standard hybridization buffer
  • seq1 concentration: 25.0 nM
  • seq2 concentration: 25.0 nM
  • Na⁺: 50.0 mM

julia> tm(seq, conditions=:std, Na=150) # altering chosen preset
79.8

julia> custom_conds = MeltingConditions( # Specifying custom conditions
       seq1_conc=30,seq2_conc=20,Na=5,K=5,Tris=15,Mg=0,dNTPs=0)
MeltingConditions (custom)
  • seq1 concentration: 30.0 nM
  • seq2 concentration: 20.0 nM
  • Na⁺: 5.0 mM
  • K⁺: 5.0 mM
  • Tris: 15.0 mM

julia> tm(seq, conditions=custom_conds, Tris=50) # flexible adjustments
68.4
```

## Exported names
```@docs
tm
MeltingConditions
```

## Public names
```@docs
SeqFold.tm_cache
```
## Validation against experimental Tm data

The full gold methodology is described in [Validation and gold baseline](validation.md);
the repository source of truth is
[`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md).
The experimental datasets, extractors and checks live in
[`test/gold/layer2_tm`](https://github.com/phlaster/SeqFold.jl/tree/master/test/gold/layer2_tm):
[Owczarzy 2008 data](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer2_tm/data/owczarzy2008_tm.tsv),
[Owczarzy 2004 data](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer2_tm/data/owczarzy2004_tm.tsv), and the
[check](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer2_tm/checks/check_owczarzy2008_tm.jl).

### Owczarzy et al. (2008)

1270 rows from Tables 1, S1 and 4 (92 duplexes; Ct = 2 µM total; Mg²⁺ buffers
with 2/10 mM Tris; mixed Mg/K/Tris in Table 4).

Absolute `SeqFold.tm` predictions:

| Subset | n | bias | MAE | RMS | max \|err\| |
|---|---:|---:|---:|---:|---:|
| Table 1 | 162 | +1.03 | 1.39 | 1.74 | 5.60 |
| Table S1 Mg²⁺ | 518 | +0.90 | 1.55 | 2.05 | 5.70 |
| Table S1 1 M Na⁺ | 74 | +0.91 | 1.65 | 2.14 | 6.00 |
| Table 4 mixed | 516 | +1.25 | 1.66 | 2.03 | 5.90 |
| **All** | **1270** | **+1.06** | **1.58** | **2.01** | **6.00** |

Regression bounds: absolute MAE ≤ 2.0 °C, RMS ≤ 2.5 °C, max ≤ 7.0 °C
(nearest-neighbour prediction standard error ~1.8 °C).

Salt-correction-only check (Table S1, n=518, using measured 1 M Na⁺ as
reference): MAE 0.42 °C, RMS 0.55 °C, max 2.78 °C — reproduces the paper's
reported 0.5 °C average / 2.9 °C max accuracy. Bounds: MAE ≤ 1.0, RMS ≤ 1.2,
max ≤ 3.0 °C.

Table 4 Mg²⁺=0 subset (n=60, monovalent branch): MAE 1.84, RMS 2.28,
max 4.8 °C.

### Owczarzy et al. (2004)

Table 2 (92 duplexes × 5 Na⁺ concentrations, 460 points): absolute bias +1.03,
MAE 1.66, RMS 2.18, max 6.3 °C; salt-only (measured 1020 mM reference, n=368):
MAE 0.48, RMS 0.62, max 1.92 °C.

Validation gaps: SantaLucia (1998) open PNAS has no raw Tm table and its salt
formula is superseded in `tm.jl`; no RNA/DNA hybrid or RNA duplex Tm dataset is
currently included.
