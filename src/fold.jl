"""
    fold(seq; temp = 37.0, molecule = :auto, salt = nothing) -> Vector{FoldElement}

Predict the minimum free energy secondary structure of a nucleic acid sequence using a
dynamic programming algorithm based on the [Zuker and Stiegler (1981) approach](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC326673/pdf/nar00394-0137.pdf).

Implements the core of the nucleic acid folding algorithm. It calculates the
thermodynamically most stable secondary structure for a given single-stranded
DNA or RNA sequence. The result is a vector of  [`SeqFold.FoldElement`](@ref) objects, each element representing a
distinct secondary structure (e.g., hairpin loop, stacked pair, bulge, interior loop, multibranch loop)
that contributes to the overall folded structure.

    An optimization is applied where "isolated" base pairs (those not adjacent to other base pairs)
    are penalized with a high energy cost (1600.0 kcal/mol) to speed up computation. A base pair `(i,j)`
    is considered isolated if neither the pair `(i-1, j+1)` nor the pair `(i+1, j-1)` are complementary
    according to the sequence's complementarity rules. This optimization is applied regardless of
    sequence length.

    Energy parameters are the 1 M NaCl reference values (SantaLucia & Hicks 2004 for DNA,
    Turner et al. 2009 for RNA). By default no salt correction is applied. For DNA,
    an opt-in monovalent salt correction is available via `salt` (mM total
    monovalent cations, `50 ≤ salt ≤ 1100`), using SantaLucia & Hicks (2004)
    Eqs. 4–5 per canonical helix stack (`ΔS += 0.368 ln[Mon+]` cal/K/mol).
    Explicit salt conditions are not supported for RNA folding and throw an
    `ArgumentError`; Mg²⁺/dNTP terms are not included.
    Sequences shorter than 5 nucleotides cannot form a hairpin (two closing pairs plus a
    minimum 3-nt loop); `fold` then returns a single placeholder structure with energy `-Inf`
    and `dg` returns `-Inf`.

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

The salt correction is applied per canonical stacked base-pair step; loops,
bulges, hairpins and multibranch penalties are not directly corrected. See
`docs/src/fold.md` for the model and limitations.

# Throws
- `ArgumentError`: invalid or too-short sequence, `temp` outside `[-50, 150]` °C,
  invalid `molecule`, invalid `salt`, or explicit `salt` with RNA.
- `TypeError`: `molecule` is neither a `Symbol` nor a `String`.

# Examples
```jldoctest
julia> fold("CCAACCGGTTGG")
4-element Vector{SeqFold.FoldElement}:
    1   12   -1.8  STACK:CC/GG    
    2   11   -1.5  STACK:CA/GT    
    3   10   -1.0  STACK:AA/TT    
    4    9    3.5  HAIRPIN:AC/TG  

julia> fold("CCAACCGGTTGG", temp=70)
2-element Vector{SeqFold.FoldElement}:
    5   12   -1.6  STACK_DE:CC/GG 
    6   11    3.2  HAIRPIN:CG/GT  
```

# See also
[`dg`](@ref), [`dot_bracket`](@ref), [`SeqFold.FoldElement`](@ref)
"""
function fold(seq::AbstractString; temp::Real = 37.0, molecule::Union{Symbol, AbstractString} = :auto, salt = nothing)::Vector{FoldElement}
    v_cache, w_cache = _cache(seq, temp; molecule=molecule, salt=salt)
    n = length(seq)
    return _traceback(1, n, v_cache, w_cache)
end

"""
    dg(seq; temp = 37.0, molecule = :auto, salt = nothing) -> Float64
    dg(structures) -> Float64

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
- `structures::AbstractVector{<:FoldElement}` – result of [`fold`](@ref) function.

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

julia> structures = fold(seq);

julia> dg(structures)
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

function dg(structures::AbstractVector{<:FoldElement})::Float64
    ΔG = sum(get_energy(s) for s in structures)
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
    dot_bracket(seq, structs) -> String

Generate the dot-bracket notation representation of a predicted nucleic acid secondary structure.

# Arguments
- `seq::AbstractString`: The original nucleotide sequence that was folded.
- `structs::Vector{FoldElement}`: A vector of `FoldElement` objects describing the folded structure,
  typically obtained from the [`fold`](@ref) function.

# Examples
```jldoctest
julia> s = "AATTACGTTAC";

julia> dot_bracket(s, fold(s))
"((.....)).."

julia> seq2 = "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT";

julia> structs2 = fold(seq2)
12-element Vector{SeqFold.FoldElement}:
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

julia> dbn = dot_bracket(seq2, structs2)
"..((.((((.((...((.((....)).)).)).)))).)).........."

julia> length(dbn) == length(seq2)
true

julia> count(==('('), dbn)  # Count base pairs
12
```

# Notes
- The function only considers the base pairs returned by `get_pairs(st)` for each `FoldElement`.
- It does not validate that the input structures are consistent or represent a physically possible configuration.
- Pseudoknots (non-nested base pairs) are not handled by this simple representation and will not be correctly shown
  if present in the input structures.

# See also
[`fold`](@ref), [`SeqFold.FoldElement`](@ref)
"""
function dot_bracket(seq::AbstractString, structs::Vector{FoldElement})
    n = length(seq)
    result = fill('.', n)
    for s in structs
        pairs_list = get_pairs(s)
        if length(pairs_list) == 1
            i, j = only(pairs_list)
            result[i] = '('
            result[j] = ')'
        end
    end
    return String(result)
end
