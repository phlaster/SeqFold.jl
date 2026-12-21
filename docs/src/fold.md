# Sequence Folding

[`SeqFold.jl`](https://github.com/phlaster/SeqFold.jl) implements the Zuker and Stiegler (1981) dynamic programming algorithm for predicting nucleic acid secondary structures.

## Showcase

```julia
julia> seq = "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT";

julia> # Get the list of possible secondary structures for a sequence

julia> folded = fold(seq) # calculated at 37°C by default, Julia uses 1-based indexing
12-element Vector{SeqFold.Structure}:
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

julia> dot_bracket(seq, folded) # get the dot-bracket notation
"..((.((((.((...((.((....)).)).)).)))).)).........."

julia> folded_hot = fold(seq, temp=80)
4-element Vector{SeqFold.Structure}:
    7   19   -0.4  STACK:TC/AG    
    8   18   -0.5  STACK:CA/GT    
    9   17   -0.4  STACK:AG/TC    
   10   16    3.6  HAIRPIN:GC/CC 

julia> dot_bracket(seq, folded_hot) # at a higher temperature number of secondary structures is decreased
"......((((.....))))..............................."

julia> dg(folded) # get the total free energy of the predicted secondary structures
-6.6

julia> dg(folded_hot)
2.3

julia> dg(seq, temp=4) # this method calls the computationally intensive `fold` internally
-16.2
```

## Exported names
```@docs
fold
dot_bracket
dg
```

## Public names
```@docs
SeqFold.Structure
SeqFold.dg_cache
```
## Structural validation (ArchiveII)

Methodology and baseline source of truth: [Validation and gold baseline](validation.md)
and [`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md).
Runtime and accuracy vs Python `seqfold`: [Comparison with `seqfold`](comparison.md).
Data and checks:
[`test/gold/layer3_structure`](https://github.com/phlaster/SeqFold.jl/tree/master/test/gold/layer3_structure).

### Datasets

| Subset | n | Composition | Runs in |
|---|---:|---|---|
| Routine 80-RNA | 80 | 25 tRNA ≤90 nt, 25 5S rRNA ≤125 nt, 25 SRP ≤120 nt, 5 16S rRNA ≤140 nt | `Pkg.test()` |
| Heavy 125-RNA | 125 | 80-RNA subset + longer SRP, RNaseP, tmRNA, 16S, 23S, group I intron, telomerase | standalone, ~2 s |
| Extended 234-RNA | 234 | Length-stratified sample, all nine standard families | standalone, ~30 s |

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
- Large-loop extrapolation (>30 nt) uses the `1.75 RT ln(n/30)` continuation
  for RNA hairpins/bulges/internal loops — literature-correct, ArchiveII
  metrics unchanged.
- Bulge model follows NNDB (special C bulge, state entropy, AU/GU end
  penalties for bulges ≥2); approximately neutral on the benchmarks.

The baseline is limited by the simplified stacking approximation relative to
full Turner/RNAstructure: multibranch/exterior stacking still uses the legacy
`_stack` approximation; full coaxial/stacking configurations remain future
model work.

### Experiments that were reverted

- **Terminal-mismatch orientations for branch stacking** (NNDB-correct):
  enclosed multibranch regressed all sets (80-RNA F1 0.506 → 0.435, heavy
  0.433 → 0.373); exterior-only was neutral (0.506 / 0.433 / 0.352). Reverted.
- **Full NNDB stacking-configuration optimizer** (dangles + TMM + flush /
  mismatch-mediated coaxial stacking): 80-RNA F1 0.452, heavy 0.404 (full);
  0.455 / 0.389 (enclosed-only). Reverted.
- **Cyclic average-asymmetry geometry for enclosed multibranch loops**:
  80-RNA F1 0.505, heavy 0.427 vs baseline 0.506 / 0.433. Reverted.

### Error analysis

[`analyze_archiveii_errors.jl`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer3_structure/checks/analyze_archiveii_errors.jl)
on the extended subset: sequences of 251–512 nt have F1 0.239 (sensitivity
0.223, PPV 0.262); SeqFold predicts 13481 pairs vs 15657 reference pairs, with
~65–90% missed pairs across leaf/single/multi-child stem classes. The dominant
gap is under-pairing of long RNAs rather than a specific multibranch-junction
count deficit.
