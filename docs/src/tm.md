# Melting Temperature Calculation

[`SeqFold.jl`](https://github.com/phlaster/SeqFold.jl) provides functions for calculating DNA melting temperatures using nearest-neighbor thermodynamics.

## Showcase

```julia
julia> seq = "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT";

julia> tm(seq) # melting at PCR conditions, same as tm(seq, conditions=:pcr)
79.8

julia> MeltingConditions(:pcr) # here they are as a preset inherited from seqfold library
MeltingConditions (PCR preset)
  • NEB PCR buffer conditions for Taq DNA Polymerase
  • seq1 concentration: 250.0 nM (typical primer concentration)
  • seq2 concentration: 0.0 nM (asymmetric PCR)
  • Mg²⁺: 1.5 mM (optimal for Taq DNA Polymerase per NEB guidelines)
  • K⁺: 50.0 mM
  • Tris: 2.0 mM
  • dNTPs: 0.8 mM (total)

julia> tm(seq, Mg=5) # altering default conditions
81.3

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

## Self-complementary sequences

When `seq1 == reverse(seq2)` (the sequence is its own reverse complement),
`tm` detects the self-complementary duplex automatically: the symmetry entropy
correction from SantaLucia & Hicks (2004) is applied and the concentration term
uses `seq1_conc` only. A single mismatch breaks the symmetry, so nearly
self-complementary sequences are treated as ordinary mismatch duplexes.

## Dangling ends / overhangs

For DNA duplexes with terminal overhangs, `tm(seq1, seq2; overhangs=true)` uses
the nearest-neighbour dangling-end parameters of Bommarito, Peyret & SantaLucia
(2000). `seq1` is the top strand
written 5′→3′ and `seq2` is aligned to it as in the equal-length API; terminal
unpaired bases are represented by `'.'` gaps in the shorter strand. Examples:

```julia
julia> tm("AAAGC", ".TTCG"; conditions=:std, overhangs=true)  # top 5' dangling A
-52.6

julia> tm("AAGCA", "TTCG."; conditions=:std, overhangs=true)  # top 3' dangling A
-38.2
```

Only the dangling nucleotide adjacent to the terminal base pair contributes;
extra overhang bases are ignored, both-end contributions are additive, and the
paired core supplies initiation, symmetry and GC/length terms. The default
`overhangs=false` preserves the existing strict equal-length API and
`DimensionMismatch` error. Gaps are allowed only at terminal overhang positions;
internal gaps, gap-gap columns, mixed terminal strands and cores shorter than
2 bp throw `ArgumentError`. For T-less DNA pass the aligned complement explicitly
(as usual for `tm` pair input). Pair-form `tm_batch(seq1s, seq2s; overhangs=true)`
and `TmWorkspace(...; overhangs=true)` support the same mode; the single-sequence
batch form rejects it with `ArgumentError`. See
`docs/notes/tm_dangling_ends_spec.md` for the model, orientation mapping and
limitations.

## Types

`MeltingConditions <: AbstractIonConditions` is the immutable
buffer/strand-concentration type. Access its fields directly (`seq1_conc`,
`seq2_conc`, `Na`, `K`, `Tris`, `Mg`, `dNTPs`), or create a modified value with
`MeltingConditions(base; Na = ...)`. The shared abstract interface
`SeqFold.AbstractIonConditions` is also implemented by
[`FoldingConditions`](@ref) for single-strand folding; see
[Sequence Folding](fold.md).

```@docs
MeltingConditions
```

## Functions

`tm` computes a duplex melting temperature.

```@docs
tm
```

For batch calculations, see [`tm_batch`](@ref) and [`SeqFold.batch!`](@ref) with
[`SeqFold.TmWorkspace`](@ref); see also [Batch API](batch.md).
## Validation against experimental Tm data

The full gold methodology is described in [Validation and gold baseline](validation.md);
the repository source of truth is
[`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md).
The experimental datasets, extractors and checks live in
[`test/gold/layer2_tm`](https://github.com/phlaster/SeqFold.jl/tree/master/test/gold/layer2_tm),
including [Owczarzy 2008 data](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer2_tm/data/owczarzy2008_tm.tsv)
and [Owczarzy 2004 data](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer2_tm/data/owczarzy2004_tm.tsv).

All errors below are in °C.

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
| Regression bounds | — | — | ≤ 2.0 | ≤ 2.5 | ≤ 7.0 |

The bounds reflect the nearest-neighbour prediction standard error of ~1.8 °C.

Secondary checks:

| Check | n | MAE | RMS | max \|err\| | Regression bounds |
|---|---:|---:|---:|---:|---|
| Salt-correction only, Table S1 (reference: measured 1 M Na⁺) | 518 | 0.42 | 0.55 | 2.78 | MAE ≤ 1.0, RMS ≤ 1.2, max ≤ 3.0 |
| Table 4, Mg²⁺ = 0 (monovalent branch) | 60 | 1.84 | 2.28 | 4.80 | — |

The salt-correction-only check reproduces the paper's reported 0.5 °C average
/ 2.9 °C max accuracy.

### Bommarito et al. (2000) overhang/core duplexes

Table 1 of Bommarito et al. (2000) supplies 33 DNA duplexes with a single
5′/3′ dangling nucleotide on each strand plus 5 core self-complementary
duplexes (measured at 1 M NaCl, 10⁻⁴ M total strand concentration). With
`tm(seq1, seq2; overhangs=true, conditions=MeltingConditions(100000, 0, 1000, 0, 0, 0, 0))`:

| Subset | n | bias | MAE | RMS | max \|err\| |
|---|---:|---:|---:|---:|---:|
| All rows | 38 | −0.97 | 1.41 | 1.91 | 4.10 |
| Overhang duplexes | 33 | −0.95 | 1.45 | 1.92 | 4.10 |
| 5′ dangling ends | 17 | −1.05 | 1.51 | 2.05 | 4.10 |
| 3′ dangling ends | 16 | −0.85 | 1.39 | 1.78 | 3.70 |
| Core duplexes | 5 | −1.06 | 1.14 | 1.84 | 4.00 |

Regression bounds for the all/overhang rows: MAE ≤ 2.0 °C, RMS ≤ 2.5 °C,
max \|err\| ≤ 5.0 °C. The check verifies direct `tm` values and that core rows
match the equal-length path.

### Owczarzy et al. (2004)

| Check | n | bias | MAE | RMS | max \|err\| |
|---|---:|---:|---:|---:|---:|
| Absolute, Table 2 (92 duplexes × 5 Na⁺ concentrations) | 460 | +1.03 | 1.66 | 2.18 | 6.30 |
| Salt-only (reference: measured 1020 mM Na⁺) | 368 | — | 0.48 | 0.62 | 1.92 |

!!! note "Validation gaps"
    - SantaLucia (1998) open PNAS has no raw Tm table, and its salt formula is
      superseded in `tm.jl`.
    - No RNA/DNA hybrid or RNA duplex Tm dataset is currently included.
    - Dangling-end parameters are validated against the 32 Bommarito (2000) /
      SantaLucia & Hicks (2004) Table 3 entries (Layer 1), and overhang/core
      Tm predictions are checked against Bommarito (2000) Table 1 (Layer 2,
      38 rows); see the overhang/core table above.
