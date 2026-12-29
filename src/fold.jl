"""
    fold(seq; temp = 37.0, molecule = :auto, salt = nothing, conditions = nothing) -> FoldResult

Predict the minimum free energy secondary structure of a nucleic acid sequence using a
dynamic programming algorithm based on the [Zuker and Stiegler (1981) approach](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC326673/pdf/nar00394-0137.pdf).

Predict the minimum free energy secondary structure of a single-stranded DNA or
RNA sequence. The result is a [`FoldResult`](@ref) containing the normalized
sequence and a vector of [`SeqFold.FoldElement`](@ref) objects, one per
structural motif (stack, hairpin, bulge, internal loop or multibranch loop).

This function returns the optimal minimum-free-energy (MFE) structure only; it
does not compute a partition function, ensemble free energy, or base-pair
probabilities.

Energy parameters are the 1 M NaCl reference values (SantaLucia & Hicks 2004
for DNA, Turner et al. 2009 for RNA). For DNA, an opt-in monovalent salt
correction is available through `salt` (`50`–`1100` mM); see
[Sequence Folding](fold.md) for the model, isolated-pair optimization and salt
details. RNA salt is rejected with `ArgumentError`.

Sequences must have length at least 2; length 0 or 1 throws `ArgumentError`.
Lengths 2–4 cannot form a hairpin; `fold` returns a single placeholder structure
with energy `-Inf` and `dg` returns `-Inf`.

# Arguments
- `seq::AbstractString`: DNA/RNA sequence
- `temp::Real`: The temperature (°C) at which the folding is performed (default: `37.0`).
- `molecule`: `:dna`, `:rna`, or `:auto` (default), as a `Symbol` or a `String`
  (`"dna"`, `"rna"`, `"auto"` — for juliacall/JuliaCall callers). With `:auto` the
  molecule type is detected from the alphabet: a sequence containing `T` uses DNA
  parameters, one containing `U` uses RNA parameters, and a sequence of only `A`, `C`
  and `G` is treated as RNA. Pass `molecule=:dna` explicitly for T-less DNA sequences
  (e.g. GC-rich primers) so that DNA parameters are used.
- `salt`: `nothing` (default, 1 M NaCl reference, no correction) or a `Real` total
  monovalent cation concentration in mM (`50`–`1100`) for DNA. Explicit salt on
  RNA throws `ArgumentError`; unsupported values throw `ArgumentError`.
- `conditions`: `nothing` (default) or a [`FoldingConditions`](@ref) /
  [`MeltingConditions`](@ref) ionic specification (`Na`, `K`, `Tris`, `Mg`,
  `dNTPs`; strand concentrations in `MeltingConditions` are ignored). Mutually
  exclusive with `salt`. The current opt-in ionic model applies Tan & Chen
  (2008) Na⁺/Mg²⁺/mixed corrections to hairpin loops up to loop size 18
  (N <= 20) and free-Mg²⁺ dNTP chelation; monovalent DNA stack correction is
  kept when supported. Bulge/internal-loop and helix Mg²⁺ corrections are not
  yet applied.

The salt correction is applied per canonical stacked base-pair step; see
[Sequence Folding](fold.md) for the model and limitations.

# Throws
- `ArgumentError`: invalid or too-short sequence, `temp` outside `[-50, 150]` °C,
  invalid `molecule`, invalid `salt`, or explicit `salt` with RNA.
- `TypeError`: `molecule` is neither a `Symbol` nor a `String`.

# Examples
```jldoctest
julia> fold("CCAACCGGTTGG")
FoldResult("CCAACCGGTTGG", 4 elements)

julia> fold("CCAACCGGTTGG", temp=70).elements
2-element Vector{SeqFold.FoldElement}:
    5   12   -1.6  STACK_DE:CC/GG 
    6   11    3.2  HAIRPIN:CG/GT  
```

# See also
[`dg`](@ref), [`dot_bracket`](@ref), [`fold_batch`](@ref),
[`dg_batch`](@ref), [`batch!`](@ref), [`FoldWorkspace`](@ref),
[`SeqFold.FoldElement`](@ref)
"""
function fold(seq::AbstractString; temp::Real = 37.0,
              molecule::Union{Symbol, AbstractString} = :auto,
              salt = nothing, conditions = nothing)::FoldResult
    v_cache, w_cache, seq_norm, n = _cache_with_sequence(seq, temp; molecule=molecule,
                                                         salt=salt, conditions=conditions)
    return FoldResult(seq_norm, _traceback(1, n, v_cache, w_cache))
end

"""
    dg(seq; temp = 37.0, molecule = :auto, salt = nothing, conditions = nothing) -> Float64
    dg(result::FoldResult) -> Float64

Compute the minimum free energy (`ΔG`, kcal/mol⁻¹) of a single-stranded
nucleic acid sequence at a specified temperature. This returns the MFE of the
predicted structure, not a partition-function or ensemble free energy.

For sequences of at least 5 nucleotides, `dg(seq)` performs the same DP fill as
`fold` but uses the energy-only traceback (`_traceback_energy_sum`) and does
not materialize the full `FoldElement` list. Shorter sequences use the regular
traceback path. `dg(result::FoldResult)` sums the energies of
`result.elements`. The result is rounded to two decimal places. Length 0 or 1
throws `ArgumentError`; sequences of length 2–4 cannot form a hairpin and give
`dg == -Inf` via the placeholder structure.

# Arguments
- `seq::AbstractString` – the nucleotide sequence to be folded;
- `temp::Real` – the temperature (°C) at which to perform the folding
  (default: `37.0`);
- `molecule` – `:dna`, `:rna`, or `:auto` (default), as a `Symbol` or `String`;
  see [`fold`](@ref)
  for the auto-detection rule. Energy parameters are 1 M NaCl reference values
  unless `salt` is supplied.
- `salt` – `nothing` (default, reference) or total monovalent cation
  concentration in mM (`50`–`1100`) for DNA; explicit RNA salt conditions are
  not supported and throw `ArgumentError` (see [`fold`](@ref));
- `conditions` – optional [`FoldingConditions`](@ref) / [`MeltingConditions`](@ref)
  ionic specification, mutually exclusive with `salt` (same ionic model and
  limitations as [`fold`](@ref));
- `result::FoldResult` – result of [`fold`](@ref) function.

# Returns
- `ΔG::Float64` – the total free energy of the predicted structure,
  rounded to two decimal places.

# Throws
- `ArgumentError`, `TypeError` for invalid sequence/temperature/molecule/salt
  combinations, same as [`fold`](@ref).

# Examples
```jldoctest
julia> seq = "GCGCGCGCGCG";

julia> dg(seq)
-3.0

julia> dg(seq, temp=20)
-4.9

julia> result = fold(seq);

julia> dg(result)
-3.0

julia> dg("GCGCGCGCGCG", molecule=:dna) # T-less: :auto would use RNA tables
-1.6
```

# See also
[`fold`](@ref), [`dg_batch`](@ref), [`fold_batch`](@ref), [`batch!`](@ref),
[`FoldWorkspace`](@ref)
"""
function dg(seq::AbstractString; temp::Real = 37.0,
            molecule::Union{Symbol, AbstractString} = :auto,
            salt = nothing, conditions = nothing)::Float64
    v_cache, w_cache = _cache(seq, temp; molecule=molecule, salt=salt,
                              conditions=conditions)
    n = length(seq)
    if n < 5
        structs = _traceback(1, n, v_cache, w_cache)
        return round(sum(s.energy for s in structs), digits=2)
    end
    ΔG, _, _ = _traceback_energy_sum(1, n, v_cache, w_cache)
    return round(ΔG, digits=2)
end

function dg(result::FoldResult)::Float64
    ΔG = sum(s.energy for s in result.elements)
    return round(ΔG, digits=2)
end

"""
    dot_bracket(folded::FoldResult) -> String

Generate the dot-bracket notation representation of a predicted nucleic acid secondary structure.

# Arguments
- `folded::FoldResult`: Result of [`fold`](@ref), containing the normalized
  sequence and its `FoldElement` list.

# Examples
```jldoctest
julia> folded = fold("AATTACGTTAC");

julia> dot_bracket(folded)
"((.....)).."

julia> seq2 = "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT";

julia> folded2 = fold(seq2);

julia> dbn = dot_bracket(folded2)
"..((.((((.((...((.((....)).)).)).)))).)).........."

julia> length(dbn) == length(folded2.sequence)
true

julia> count(==('('), dbn)  # Count base pairs
12
```

# Notes
- The function uses `folded.sequence` and the pairs in each element's `pairs` field.
- It does not validate that the structures are consistent or physically possible.
- Pseudoknots (non-nested base pairs) are not represented correctly.

# See also
[`fold`](@ref), [`SeqFold.FoldElement`](@ref)
"""
function dot_bracket(folded::FoldResult)
    n = length(folded.sequence)
    result = fill('.', n)
    for s in folded.elements
        pairs_list = s.pairs
        if length(pairs_list) == 1
            i, j = only(pairs_list)
            result[i] = '('
            result[j] = ')'
        end
    end
    return String(result)
end
