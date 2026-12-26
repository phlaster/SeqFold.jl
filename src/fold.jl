"""
    fold(seq; temp = 37.0, molecule = :auto, salt = nothing) -> FoldResult

Predict the minimum free energy secondary structure of a nucleic acid sequence using a
dynamic programming algorithm based on the [Zuker and Stiegler (1981) approach](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC326673/pdf/nar00394-0137.pdf).

Predict the minimum free energy secondary structure of a single-stranded DNA or
RNA sequence. The result is a vector of [`SeqFold.FoldElement`](@ref) objects,
one per structural motif (stack, hairpin, bulge, internal loop or multibranch
loop).

Energy parameters are the 1 M NaCl reference values (SantaLucia & Hicks 2004
for DNA, Turner et al. 2009 for RNA). For DNA, an opt-in monovalent salt
correction is available through `salt` (`50`–`1100` mM); see
[Sequence Folding](fold.md) for the model, isolated-pair optimization and salt
details. RNA salt is rejected with `ArgumentError`.

Sequences shorter than 5 nucleotides cannot form a hairpin; `fold` returns a
single placeholder structure with energy `-Inf` and `dg` returns `-Inf`.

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

julia> SeqFold.get_elements(fold("CCAACCGGTTGG", temp=70))
2-element Vector{SeqFold.FoldElement}:
    5   12   -1.6  STACK_DE:CC/GG 
    6   11    3.2  HAIRPIN:CG/GT  
```

# See also
[`dg`](@ref), [`dot_bracket`](@ref), [`SeqFold.FoldElement`](@ref)
"""
function fold(seq::AbstractString; temp::Real = 37.0, molecule::Union{Symbol, AbstractString} = :auto, salt = nothing)::FoldResult
    v_cache, w_cache, seq_norm, n = _cache_with_sequence(seq, temp; molecule=molecule, salt=salt)
    return FoldResult(seq_norm, _traceback(1, n, v_cache, w_cache))
end

"""
    dg(seq; temp = 37.0, molecule = :auto, salt = nothing) -> Float64
    dg(result::FoldResult) -> Float64

Compute the minimum free energy (`ΔG`, kcal/mol⁻¹) of a single-stranded
nucleic acid sequence at a specified temperature.

The function is a thin wrapper around the more general `fold` routine, which
generates all energetically feasible secondary structures for the sequence.  
Only the sum of the free-energy contributions of the returned structures is
reported, rounded to two decimal places. Sequences shorter than 5 nucleotides
cannot form a hairpin and give `dg == -Inf`.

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
[`fold`](@ref), [`SeqFold.dg_cache`](@ref)
"""
function dg(seq::AbstractString; temp::Real = 37.0, molecule::Union{Symbol, AbstractString} = :auto, salt = nothing)::Float64
    v_cache, w_cache = _cache(seq, temp; molecule=molecule, salt=salt)
    n = length(seq)
    if n < 5
        structs = _traceback(1, n, v_cache, w_cache)
        return round(sum(get_energy(s) for s in structs), digits=2)
    end
    ΔG, _, _ = _traceback_energy_sum(1, n, v_cache, w_cache)
    return round(ΔG, digits=2)
end

function dg(result::FoldResult)::Float64
    ΔG = sum(get_energy(s) for s in get_elements(result))
    return round(ΔG, digits=2)
end

"""
    SeqFold.dg_cache(seq; temp = 37.0, molecule = :auto, salt = nothing) -> Matrix{Float64}

Compute a matrix of free energy values for all possible subsequences of a nucleic acid sequence.

The resulting matrix has element `[i, j]` representing the minimum free energy (ΔG) of the 
subsequence from position `i` to position `j`. This cache enables efficient energy calculations 
for various subsequences without redundant computations.

# Arguments
- `seq::AbstractString`: The nucleic acid sequence to analyze
- `temp::Real`: The temperature (°C) at which to perform the energy calculation (default: `37.0`).
- `molecule`: `:dna`, `:rna`, or `:auto` (default), as a `Symbol` or `String`;
  see [`fold`](@ref)
  for the auto-detection rule. Energy parameters are 1 M NaCl reference values
  unless `salt` is supplied.
- `salt`: `nothing` (default, reference) or total monovalent cation
  concentration in mM (`50`–`1100`) for DNA; explicit RNA salt conditions are
  not supported and throw `ArgumentError`.

# Returns
A `Matrix{Float64}` where element `[i, j]` contains the free energy (in kcal/mol) of the subsequence 
from position `i` to position `j`, inclusive. Elements where `j < i` contain `NaN` as they represent 
invalid ranges, and single-nucleotide subsequences also have `NaN` as they don't have meaningful energy values.

# Throws
- `ArgumentError`, `TypeError` for invalid sequence/temperature/molecule/salt
  combinations, same as [`fold`](@ref).

# Examples
```jldoctest
julia> SeqFold.dg_cache("ATCAT")
5×5 Matrix{Float64}:
 NaN   Inf   Inf   Inf    4.0
 NaN  NaN    Inf   Inf   Inf
 NaN  NaN   NaN    Inf   Inf
 NaN  NaN   NaN   NaN    Inf
 NaN  NaN   NaN   NaN   NaN

julia> SeqFold.dg_cache("ATCAT", temp=4)
5×5 Matrix{Float64}:
 NaN   Inf   Inf   Inf    3.6
 NaN  NaN    Inf   Inf   Inf
 NaN  NaN   NaN    Inf   Inf
 NaN  NaN   NaN   NaN    Inf
 NaN  NaN   NaN   NaN   NaN
```

# Implementation
The function uses dynamic programming to build a cache of free energy values for all subsequences.
The algorithm has `O(n²)` time and space complexity, where `n` is the sequence length.
This approach avoids redundant calculations when multiple energy values for different subsequences are needed.

!!! note
    The matrix is computed from the DP caches of the full sequence with its boundary
    conditions. Therefore `cache[1, end]` agrees with `dg(seq; temp)`, but arbitrary
    `cache[i, j]` values can differ from folding the isolated subsequence `seq[i:j]`
    (where positions `i` and `j` are treated as sequence ends). For exact standalone
    subinterval energies, call `dg(seq[i:j]; temp)` directly; this behaviour was also
    observed in the original Python implementation
    ([seqfold#20](https://github.com/Lattice-Automation/seqfold/issues/20)).

# See also
[`fold`](@ref), [`SeqFold.tm_cache`](@ref), [`SeqFold.gc_cache`](@ref)
"""
function dg_cache(seq::AbstractString; temp::Real = 37.0, molecule::Union{Symbol, AbstractString} = :auto, salt = nothing)::Matrix{Float64}
    v_cache, w_cache = _cache(seq, temp; molecule=molecule, salt=salt)
    n = length(seq)
    cache = fill(NaN64, n,n)
    
    for i in 1:n
        for j in i+1:n
            if j - i < 4
                cache[i, j] = Inf
            else
                ΔG, _, _ = _traceback_energy_sum(i, j, v_cache, w_cache)
                cache[i, j] = ΔG
            end
        end
    end
    
    return cache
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

julia> length(dbn) == length(SeqFold.get_sequence(folded2))
true

julia> count(==('('), dbn)  # Count base pairs
12
```

# Notes
- The function uses `get_sequence(folded)` and the pairs returned by `get_pairs(st)`.
- It does not validate that the structures are consistent or physically possible.
- Pseudoknots (non-nested base pairs) are not represented correctly.

# See also
[`fold`](@ref), [`SeqFold.FoldElement`](@ref)
"""
function dot_bracket(folded::FoldResult)
    n = length(get_sequence(folded))
    result = fill('.', n)
    for s in get_elements(folded)
        pairs_list = get_pairs(s)
        if length(pairs_list) == 1
            i, j = only(pairs_list)
            result[i] = '('
            result[j] = ')'
        end
    end
    return String(result)
end
