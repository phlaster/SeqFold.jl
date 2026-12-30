# Sequence Folding

[`SeqFold.jl`](https://github.com/phlaster/SeqFold.jl) implements the Zuker and Stiegler (1981) dynamic programming algorithm for predicting nucleic acid secondary structures.

## Showcase

```julia
julia> seq = "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT";

julia> # Get the optimal secondary structure as a FoldResult

julia> folded = fold(seq) # calculated at 37°C by default, Julia uses 1-based indexing
FoldResult("GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT", 12 elements)

julia> folded.elements # 12-element Vector{SeqFold.FoldElement}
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

julia> folded_hot.elements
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

julia> dg(seq, temp=4) # folds at 4°C; n >= 5 uses the energy-only traceback
-16.2
```

## Folding model

SeqFold uses a Zuker-style dynamic programme with nearest-neighbour
thermodynamics (SantaLucia & Hicks 2004 for DNA, Turner et al. 2009 for RNA).
Hairpins, stacks, bulges, internal loops and multibranch loops are scored from
the corresponding parameter tables; `fold` returns the optimal motif list, `dg`
sums its energies.

An isolated base pair `(i,j)` — one where neither `(i-1,j+1)` nor `(i+1,j-1)`
is complementary — is assigned a 1600.0 kcal/mol penalty to prune such
unphysical pairs during the DP. This optimization applies to all sequence
lengths.

## MFE, ensembles, and short sequences

`fold` and `dg` compute the minimum-free-energy (MFE) structure and its energy;
they do not compute a partition function, ensemble free energy, or base-pair
probabilities. In particular, the MFE is not `-RT log Z`, and a two-state
estimate such as `1 / (1 + exp(-ΔG / RT))` built from an MFE is an approximation,
not a thermal-equilibrium partition-function probability.

### Short sequences and the `-Inf` sentinel

- Length 0 or 1: `fold`/`dg` throw `ArgumentError` because a sequence must have at
  least 2 nucleotides.
- Length 2–4: a hairpin cannot close; `fold` returns a single placeholder
  `FoldElement` with energy `-Inf` (do not interpret its pair metadata as a
  valid structure), and `dg` returns `-Inf`. Batch functions preserve this
  behavior for short entries; an empty input vector returns an empty result.
- Length ≥ 5: the Zuker-style MFE dynamic programme is used. Sequences that
  cannot form any structure in the model can still produce a placeholder
  `-Inf` result.

Downstream consumers should check `isfinite(ΔG)` before applying Boltzmann or
two-state formulas. A non-empty sequence that cannot form a hairpin in the
SeqFold model can be treated as having no folded population (for example,
unfolded fraction `1.0`); empty or undefined inputs need a separate
not-applicable sentinel.

### Partition-function/ensemble API status

A partition-function/pair-probability API (and derived ensemble free-energy or
helix-fraction helpers) is not implemented in the current 1.x line. It would
require new Z/Zb/Zm recurrences, numerically stable log-space handling, output
contracts for pairing probabilities, and validation against experimental or
established reference data. Existing `fold`/`dg` defaults remain MFE-only until
such an API is designed and validated.

## Ionic folding conditions

`fold`, `dg`, the batch wrappers, and `FoldWorkspace` accept an optional
`conditions` keyword for opt-in ionic folding calculations. `conditions` can be
a [`FoldingConditions`](@ref) or a [`MeltingConditions`](@ref) (only its `Na`,
`K`, `Tris`, `Mg`, and `dNTPs` fields are used; duplex strand concentrations are
ignored). It is mutually exclusive with the DNA-only `salt` keyword.

The current ionic folding model:
- computes total monovalent cation concentration as `Na + K + Tris/2` and keeps
the SantaLucia & Hicks (2004) DNA stacked-pair correction when that total lies
in the validated 50–1100 mM range;
- computes free Mg²⁺ from total `Mg` and `dNTPs` using the Mg–dNTP chelation
  equilibrium already used by [`tm`](@ref) (the dNTP effect on folding is
  therefore treated as a free-Mg²⁺ approximation extrapolated from the
  duplex-Tm chemistry, not separately validated);
- treats `K` and `Tris/2` as monovalent-cation equivalents in the same
  convention as [`tm`](@ref); Tan & Chen (2008) discuss K⁺/Na⁺ similarity but
  do not validate Tris for folding, so this is an explicit modelling
  approximation;
- applies the Tan & Chen (2008), *Biophys. J.* 95:738–752 (DOI
  `10.1529/biophysj.108.131524`), empirical Na⁺/Mg²⁺/mixed correction to
  hairpin loops relative to 1 M Na⁺ for loop sizes up to 18 nt (`N <= 20`);
  experimental validation against Kuznetsov et al. (2008) RNA loop-4/loop-9
  Mg²⁺ hairpins gives MAE 0.63 kcal/mol and a loop-size ΔΔG(loop9−loop4)
  error of 0.67 kcal/mol (see `test/gold/layer4_ionic/`); those experimental
  hairpins use a stem 2-aminopurine substitution and the absolute ΔG check is
  therefore a composite sanity check, while the ΔΔG check isolates the
  loop-size dependence;
- uses the Tan & Chen (2008) empirical relation over its published ranges
  `[Na⁺] = 0.001–1 M` (1–1000 mM total monovalent cation equivalent) and
  `[Mg²⁺] = 0.0001–0.1 M` (0.1–100 mM free Mg²⁺). `FoldingConditions` validates
  finite, non-negative concentrations and at least one cation, but does not
  enforce these empirical ranges; values outside them are extrapolation and
  should not be treated as validated;
- is parameterized at 37 °C (310.15 K) and currently applies the Tan & Chen
  hairpin term as a temperature-independent ΔG offset relative to the 1 M Na⁺
  reference. `fold`/`dg` may accept other temperatures, but the ionic loop
  term is not a temperature-dependent enthalpy/entropy model outside 37 °C;
- does **not yet** apply ionic corrections to bulge/internal loops or helix
  Mg²⁺ corrections beyond the monovalent DNA stack correction. Sequence-
  independent bulge/internal formulas from Tan & Chen (2008) are documented
  as future work because initial comparisons with Strom et al. (2015) and
  O'Connell et al. (2019) showed significant underestimation of Mg²⁺
  stabilization. Long-loop extrapolation beyond the published validation range
  is intentionally disabled.

`conditions = nothing` (default) remains the 1 M Na⁺ reference and is
byte-identical to the pre-ionic behavior. Experimental validation data are
being curated in `test/gold/layer4_ionic/` (initial source: Kuznetsov et al.
2008, DOI `10.1093/nar/gkm1083`).

## Molecule selection

`fold` and `dg` accept `molecule=:auto` (default), `:dna` or `:rna`.
With `:auto` the molecule is detected from the alphabet: a sequence containing `T`
uses DNA parameters (SantaLucia & Hicks 2004), one containing `U` uses RNA
parameters (Turner et al. 2009), and a sequence of only `A`, `C` and `G` is treated
as RNA. Pass `molecule=:dna` explicitly for T-less DNA sequences (e.g. GC-rich
primers), where auto-detection would silently apply RNA parameters; this
`molecule=:auto` rule is part of the 1.0 API contract. By default,
energy parameters are 1 M NaCl reference values and no salt correction is
applied to folding energies.

### Folding salt correction

For DNA, `fold` and `dg` accept an opt-in keyword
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

## Types

`FoldResult` wraps `sequence` and `elements`. `FoldElement` exposes `energy`,
`kind`, `pairs` and `_detail` (implementation metadata);
`FoldElementKind` is its motif tag. Access these fields directly. The struct
bindings are immutable, but `elements` and `pairs` are mutable vectors; treat
them as read-only because mutating them changes `dg` and `dot_bracket` output.

```@docs
SeqFold.FoldResult
SeqFold.FoldElement
SeqFold.FoldElementKind
```

Ionic folding conditions share the abstract interface used by
[`MeltingConditions`](@ref):

```@docs
SeqFold.AbstractIonConditions
FoldingConditions
```

## Functions

`fold` computes the optimal motif list wrapped in a `FoldResult`; `dot_bracket`
renders its dot-bracket notation; `dg` sums the element energies.

```@docs
fold
dot_bracket
dg
```

For batch calculations, see [`fold_batch`](@ref), [`dg_batch`](@ref) and
[`SeqFold.batch!`](@ref) with [`SeqFold.FoldWorkspace`](@ref); see also
[Batch API](batch.md).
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
