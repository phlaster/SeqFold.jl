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

The full gold methodology is described in [Validation and gold baseline](validation.md);
the repository source of truth is
[`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md).
The comparison against Python `seqfold` runtime and accuracy is on the
[Comparison with `seqfold`](comparison.md) page. Datasets, extractors and checks
are under
[`test/gold/layer3_structure`](https://github.com/phlaster/SeqFold.jl/tree/master/test/gold/layer3_structure).

### Benchmarks and datasets

- **Routine 80-RNA subset**
  ([`archiveii_subset80.csv`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer3_structure/data/archiveii_subset80.csv)):
  25 tRNA ≤90 nt,
  25 5S rRNA ≤125 nt, 25 SRP ≤120 nt, 5 16S rRNA ≤140 nt, selected
  deterministically from ArchiveII (Sloma & Mathews, 2016;
  [Q1Fold Zenodo record 10.5281/zenodo.24330964](https://doi.org/10.5281/zenodo.24330964)).
- **Heavy 125-RNA subset**
  ([`archiveii_subset_heavy.csv`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer3_structure/data/archiveii_subset_heavy.csv),
  standalone, ~2 s):
  the 80-RNA subset plus representatives from longer families (SRP, RNaseP,
  tmRNA, 16S, 23S, group I intron, telomerase).
- **Extended 234-RNA subset**
  ([`archiveii_extended.csv`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer3_structure/data/archiveii_extended.csv),
  standalone, ~30 s):
  a deterministic length-stratified sample covering all nine standard families.

### Baseline metrics

| Subset | n | sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| Routine 80-RNA | 80 | 0.465 | 0.565 | **0.506** |
| Heavy 125-RNA | 125 | 0.405 | 0.478 | **0.433** |
| Extended 234-RNA | 234 | 0.327 | 0.388 | **0.352** |

Per-family F1 on the heavy subset: tRNA 0.538, 5S 0.554, 16S 0.396, SRP 0.400,
RNaseP 0.346, telomerase 0.402, tmRNA 0.273, 23S 0.205, group I intron 0.167.

Per-family F1 on the extended subset: tRNA 0.534, 5S 0.509, SRP 0.436,
telomerase 0.376, 23S 0.326, 16S 0.299, RNaseP 0.265, group I intron 0.210,
tmRNA 0.103.

Regression floors: routine 80-RNA mean sensitivity, PPV and F1 ≥ 0.30; extended
subset mean sensitivity/PPV/F1 ≥ 0.28/0.28/0.25 (floors only, not quality
targets).

### Implemented model improvements

- RNA special hairpins (triloop/tetraloop/hexaloop total loop ΔG°37/ΔH°).
- RNA AU/GU helix-end penalty, UU/GA and GG first-mismatch bonuses, special GU
  closure, C3 and all-C loop penalties.
- RNA internal loops: NNDB Turner-2004 1x1/1x2/2x2 tables and generic
  initiation/asymmetry/AU-GU closure/terminal-mismatch terms (worked examples
  2x2 −1.1, 1x5 +5.1, 2x3 +1.3 reproduced within 0.01 kcal/mol).
- RNA multibranch initiation per NNDB Turner 2004 (average asymmetry + strain;
  a=9.25, b=0.91, c=−0.63, strain=3.14).
- NNDB RNA large-loop extrapolation (>30 nt) uses the `1.75 RT ln(n/30)`
  continuation for RNA hairpins/bulges/internal loops; this is
  literature-correct and left the ArchiveII metrics unchanged.
- RNA bulge model follows NNDB (special C bulge, state entropy, AU/GU end
  penalties for bulges ≥2); it is approximately neutral on the statistical
  benchmarks and is retained as the documented NNDB model.

The baseline is limited by SeqFold's simplified stacking approximation relative
to full Turner/RNAstructure: multibranch/exterior stacking still uses the
legacy `_stack` approximation and full coaxial/stacking configurations remain
future model work.

### Rejected/diagnostic accuracy experiments

- NNDB-correct terminal-mismatch orientations for branch stacking were isolated
  by loop type after adding the extended benchmark. Enclosed multibranch
  (`helix=true`) TMM regressed all sets (80 F1 0.506 → 0.435, heavy 0.433 →
  0.373); exterior-only TMM was neutral (80 0.506, heavy 0.433, extended 0.352
  vs 0.352). A full NNDB stacking-configuration optimizer (dangles + TMM +
  flush/mismatch-mediated coaxial stacking, corrected orientations) also
  regressed: full 80 F1 0.452 / heavy 0.404; enclosed-only 80 0.455 / heavy
  0.389. All experiments were reverted; legacy `_stack` branch stacking is
  retained as an empirical simplified-model approximation.
- Correcting cyclic NNDB average-asymmetry geometry for enclosed multibranch
  loops was tested: 80 F1 0.505, heavy 0.427 vs baseline 0.506/0.433; reverted.
- Extended error analysis
  ([`analyze_archiveii_errors.jl`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/layer3_structure/checks/analyze_archiveii_errors.jl)):
  long sequences
  (251–512 nt) have F1 0.239 (sens 0.223, PPV 0.262); the model predicts 13481
  pairs vs 15657 reference pairs on extended, with high missed-pair rates across
  leaf/single/multi-child stem classes (~65–90% missed), so the dominant gap is
  under-pairing of long RNAs rather than a specific multibranch-junction count
  deficit.
