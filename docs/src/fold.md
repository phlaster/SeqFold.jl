# Sequence Folding

[`SeqFold.jl`](https://github.com/phlaster/SeqFold.jl) implements the Zuker and Stiegler (1981) dynamic programming algorithm for predicting nucleic acid secondary structures.

## Showcase

```julia
julia> seq = "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT";

julia> # Get the list of possible secondary structures for a sequence

julia> folded = fold(seq) # calculated at 37°C by default, Julia uses 1-based indexing
FoldResult("GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT", 12 elements)

julia> SeqFold.get_elements(folded) # 12-element Vector{SeqFold.FoldElement}
    3   40   -1.3  STACK:GA/CT    
    4   39   -1.4  STACK:AGG/TGC  
    6   37   -1.5  STACK:GT/CA    
    7   36   -1.3  STACK:TC/AG    
    8   35   -1.5  STACK:CA/GT    
    9   34   -2.0  STACK:AGC/TTG  
   11   32   -1.5  STACK:CA/GT    
   12   31    2.8  INTERIOR_LOOP:4/2
   16   29   -1.3  STACK:CT/GA    
   17   28   -0.1  STACK:TGA/AGT  
   19   26   -1.0  STACK:AA/TT    
   20   25    3.5  HAIRPIN:AC/TG 

julia> dot_bracket(folded) # get the dot-bracket notation
"..((.((((.((...((.((....)).)).)).)))).)).........."

julia> folded_hot = fold(seq, temp=80);

julia> SeqFold.get_elements(folded_hot)
4-element Vector{SeqFold.FoldElement}:
    7   19   -0.4  STACK:TC/AG    
    8   18   -0.5  STACK:CA/GT    
    9   17   -0.4  STACK:AG/TC    
   10   16    3.6  HAIRPIN:GC/CC 

julia> dot_bracket(folded_hot) # at a higher temperature number of secondary structures is decreased
"......((((.....))))..............................."

julia> dg(folded) # get the total free energy of the predicted secondary structures
-6.6

julia> dg(folded_hot)
2.3

julia> dg(seq, temp=4) # this method calls the computationally intensive `fold` internally
-16.2
```

## Folding model

SeqFold uses a Zuker-style dynamic programme with nearest-neighbour
thermodynamics (SantaLucia & Hicks 2004 for DNA, Turner et al. 2009 for RNA).
Hairpins, stacks, bulges, internal loops and multibranch loops are scored from
the corresponding parameter tables; `fold` returns the optimal motif list, `dg`
sums its energies and `dg_cache` fills all subinterval energies.

An isolated base pair `(i,j)` — one where neither `(i-1,j+1)` nor `(i+1,j-1)`
is complementary — is assigned a 1600.0 kcal/mol penalty to prune such
unphysical pairs during the DP. This optimization applies to all sequence
lengths. Sequences shorter than 5 nt cannot close a hairpin and return the
placeholder `-Inf` structure.

## Molecule selection

`fold`, `dg` and `dg_cache` accept `molecule=:auto` (default), `:dna` or `:rna`.
With `:auto` the molecule is detected from the alphabet: a sequence containing `T`
uses DNA parameters (SantaLucia & Hicks 2004), one containing `U` uses RNA
parameters (Turner et al. 2009), and a sequence of only `A`, `C` and `G` is treated
as RNA. Pass `molecule=:dna` explicitly for T-less DNA sequences (e.g. GC-rich
primers), where auto-detection would silently apply RNA parameters. By default,
energy parameters are 1 M NaCl reference values and no salt correction is
applied to folding energies.

### Folding salt correction

For DNA, `fold`, `dg` and `dg_cache` accept an opt-in keyword
`salt = nothing` or a `Real` total monovalent cation concentration in mM
(`50 ≤ salt ≤ 1100`, i.e. 0.05–1.1 M). `salt = nothing` is the default 1 M NaCl
reference and is unchanged. Explicit salt uses the monovalent correction of
SantaLucia & Hicks (2004), Eqs. 4–5:

```math
\Delta S^\circ[\mathrm{Mon}^+] = \Delta S^\circ[1\,\mathrm{M\ NaCl}] + 0.368 \frac{N}{2} \ln[\mathrm{Mon}^+]
```

where $N$ is the number of phosphates in a duplex and $N/2 = L - 1$ for a
contiguous helix of $L$ base pairs. In SeqFold the correction is applied once
per canonical stacked base-pair step (`STACK`/`STACK_DE`), with `ΔS` in
cal/K/mol and `ΔH` held salt-independent; loops, bulges, hairpins,
multibranch penalties and isolated pairs are not directly corrected. This
mapping of a duplex-derived formula onto single-stranded secondary structures
is an explicit model assumption, not a separate primary measurement.

The supported range and limits come from the primary source: total monovalent
cations only, 0.05–1.1 M; Mg²⁺/dNTP terms are not modeled for folding. Explicit
`salt` on RNA is rejected with `ArgumentError` until an RNA primary-source salt
model/dataset is available; default RNA folding is unchanged. Values outside the
range, non-finite values and non-`Real` values also throw `ArgumentError`.
For `T`-less DNA pass `molecule=:dna` together with `salt`, because `:auto`
would resolve to RNA. The batch API mirrors this through
`FoldWorkspace(...; salt=...)`, `dg_batch(...; salt=...)` and
`fold_batch(...; salt=...)`.

!!! note "Reference"
    SantaLucia & Hicks (2004), *Annu. Rev. Biophys. Biomol. Struct.*
    33:415–440, Eqs. 4–5. See also the salt model notes in
    `docs/notes/salt_correction_spec.md`.

## Types and accessors

### FoldResult and FoldElement

`FoldResult` wraps the folded sequence and its motif list. `FoldElement` is the
element type and `FoldElementKind` its motif tag. Use the public getters rather
than internal fields:

```@docs
SeqFold.FoldResult
SeqFold.get_sequence
SeqFold.get_elements
SeqFold.FoldElement
SeqFold.get_energy
SeqFold.get_kind
SeqFold.get_pairs
SeqFold.get_detail
SeqFold.FoldElementKind
```

## Functions

`fold` computes the optimal motif list wrapped in a `FoldResult`; `dot_bracket`
renders its dot-bracket notation; `dg` sums the element energies. `dg_cache`
computes the minimum free energy for every subinterval of a sequence in one DP
fill; its docstring documents the full-sequence boundary convention and
`dg_cache[1, end] == dg(seq)`.

```@docs
fold
dot_bracket
dg
SeqFold.dg_cache
```
## Structural validation (ArchiveII)

Methodology and baseline source of truth: [Validation and gold baseline](validation.md)
and [`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md).
Runtime and accuracy vs Python `seqfold`: [Comparison with `seqfold`](comparison.md).
Data and checks:
[`test/gold/layer3_structure`](https://github.com/phlaster/SeqFold.jl/tree/master/test/gold/layer3_structure).

### Datasets

Deterministic samples from ArchiveII:

| Subset | n | Composition | Runs in |
|---|---:|---|---|
| Routine 80-RNA | 80 | tRNA, 5S rRNA, SRP, 16S rRNA | `Pkg.test()` |
| Heavy 125-RNA | 125 | Routine + longer families (SRP, RNaseP, tmRNA, 16S, 23S, group I intron, telomerase) | standalone, ~2 s |
| Extended 234-RNA | 234 | Length-stratified, all nine standard families | standalone, ~30 s |

Routine subset: 25 tRNA ≤90 nt, 25 5S rRNA ≤125 nt, 25 SRP ≤120 nt,
5 16S rRNA ≤140 nt.

Source: ArchiveII (Sloma & Mathews, 2016;
[Q1Fold Zenodo record 10.5281/zenodo.24330964](https://doi.org/10.5281/zenodo.24330964)).

### Baseline metrics

| Subset | n | Sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| Routine 80-RNA | 80 | 0.465 | 0.565 | **0.506** |
| Heavy 125-RNA | 125 | 0.405 | 0.478 | **0.433** |
| Extended 234-RNA | 234 | 0.327 | 0.388 | **0.352** |

Per-family F1:

| Family | Heavy (125) | Extended (234) |
|---|---:|---:|
| tRNA | 0.538 | 0.534 |
| 5S rRNA | 0.554 | 0.509 |
| SRP | 0.400 | 0.436 |
| Telomerase | 0.402 | 0.376 |
| 16S rRNA | 0.396 | 0.299 |
| 23S rRNA | 0.205 | 0.326 |
| RNaseP | 0.346 | 0.265 |
| Group I intron | 0.167 | 0.210 |
| tmRNA | 0.273 | 0.103 |

!!! note "Regression floors"
    Routine 80-RNA: mean sensitivity, PPV and F1 ≥ 0.30. Extended subset:
    sensitivity/PPV/F1 ≥ 0.28/0.28/0.25. Floors only, not quality targets.

### Model notes

- RNA special hairpins (tri/tetra/hexaloop total ΔG°37/ΔH°).
- AU/GU helix-end penalty, UU/GA and GG first-mismatch bonuses, special GU
  closure, C3 and all-C loop penalties.
- Internal loops: NNDB Turner-2004 1×1/1×2/2×2 tables plus generic
  initiation/asymmetry/AU–GU closure/terminal-mismatch terms (worked examples
  2×2 −1.1, 1×5 +5.1, 2×3 +1.3 reproduced within 0.01 kcal/mol).
- Multibranch initiation per NNDB Turner 2004 (average asymmetry + strain;
  a=9.25, b=0.91, c=−0.63, strain=3.14).
- Large-loop extrapolation (>30 nt) uses the $1.75 RT \ln(n/30)$ continuation
  for RNA hairpins/bulges/internal loops — literature-correct, ArchiveII
  metrics unchanged.
- Bulge model follows NNDB (special C bulge, state entropy, AU/GU end
  penalties for bulges ≥2); approximately neutral on the benchmarks.

The baseline is limited by the simplified stacking approximation relative to
full Turner/RNAstructure: multibranch/exterior stacking still uses the legacy
`_stack` approximation; full coaxial/stacking configurations remain future
model work.

### Experiments that were reverted

F1 values (baseline in the first row):

| Experiment | 80-RNA | Heavy | Extended | Outcome |
|---|---:|---:|---:|---|
| Baseline (current model) | 0.506 | 0.433 | 0.352 | — |
| NNDB terminal-mismatch orientations, enclosed multibranch | 0.435 | 0.373 | — | regressed |
| NNDB terminal-mismatch orientations, exterior only | 0.506 | 0.433 | 0.352 | neutral |
| Full NNDB stacking-configuration optimizer | 0.452 | 0.404 | — | regressed |
| Stacking optimizer, enclosed only | 0.455 | 0.389 | — | regressed |
| Cyclic average-asymmetry geometry, enclosed loops | 0.505 | 0.427 | — | regressed |

All experiments were reverted; legacy `_stack` branch stacking is retained as
an empirical simplified-model approximation.

### Error analysis

[`analyze_archiveii_errors.jl`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer3_structure/checks/analyze_archiveii_errors.jl)
on the extended subset:

| Metric | Value |
|---|---:|
| Long sequences (251–512 nt): F1 | 0.239 |
| Long sequences: sensitivity | 0.223 |
| Long sequences: PPV | 0.262 |
| Predicted pairs (extended) | 13481 |
| Reference pairs (extended) | 15657 |
| Missed pairs, leaf/single/multi-child stems | ~65–90% |

The dominant gap is under-pairing of long RNAs rather than a specific
multibranch-junction count deficit.
