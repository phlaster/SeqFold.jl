"""
    fold(seq; temp = 37.0) -> Vector{Structure}

Predict the minimum free energy secondary structure of a nucleic acid sequence using a
dynamic programming algorithm based on the [Zuker and Stiegler (1981) approach](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC326673/pdf/nar00394-0137.pdf).

Implements the core of the nucleic acid folding algorithm. It calculates the
thermodynamically most stable secondary structure for a given single-stranded
DNA or RNA sequence. The result is a vector of  [`SeqFold.Structure`](@ref) objects, each element representing a
distinct secondary structure (e.g., hairpin loop, stacked pair, bulge, interior loop, multibranch loop)
that contributes to the overall folded structure.

An optimization is applied where "isolated" base pairs (those not adjacent to other base pairs)
are penalized with a high energy cost (1600.0 kcal/mol) to speed up computation. A base pair `(i,j)`
is considered isolated if neither the pair `(i-1, j+1)` nor the pair `(i+1, j-1)` are complementary
according to the sequence's complementarity rules. This optimization is applied regardless of
sequence length.

# Arguments
- `seq::AbstractString`: DNA/RNA sequence
- `temp::Real`: The temperature (°C) at which the folding is performed (default: `37.0`).

# Examples
```jldoctest
julia> fold("CCAACCGGTTGG")
4-element Vector{SeqFold.Structure}:
    1   12   -1.8  STACK:CC/GG    
    2   11   -1.5  STACK:CA/GT    
    3   10   -1.0  STACK:AA/TT    
    4    9    3.5  HAIRPIN:AC/TG  

julia> fold("CCAACCGGTTGG", temp=70)
2-element Vector{SeqFold.Structure}:
    5   12   -1.6  STACK_DE:CC/GG 
    6   11    3.2  HAIRPIN:CG/GT  
```

# See also
[`dg`](@ref), [`dot_bracket`](@ref), [`SeqFold.Structure`](@ref)
"""
function fold(seq::AbstractString; temp::Real = 37.0)::Vector{Structure}    
    v_cache, w_cache = _cache(seq, temp)
    n = length(seq)
    return _traceback(1, n, v_cache, w_cache)
end

"""
    dg(seq; temp = 37.0) -> Float64
    dg(structures) -> Float64

Compute the minimum free energy (`ΔG`, kcal/mol⁻¹) of a single-stranded
nucleic acid sequence at a specified temperature.

The function is a thin wrapper around the more general `fold` routine, which
generates all energetically feasible secondary structures for the sequence.  
Only the sum of the free-energy contributions of the returned structures is
reported, rounded to two decimal places.

# Arguments
- `seq::AbstractString` – the nucleotide sequence to be folded;
- `temp::Real` – the temperature (°C) at which to perform the folding
  (default: `37.0`);
- `structures::Vector{Structure}` – result of [`fold`](@ref) function.

# Returns
- `ΔG::Float64` – the total free energy of the predicted structure,
  rounded to two decimal places.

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
```

# See also
[`fold`](@ref), [`SeqFold.dg_cache`](@ref)
"""
function dg(seq::AbstractString; temp::Real = 37.0)::Float64
    structs = fold(seq, temp=temp)
    ΔG = sum(s.e for s in structs)
    return round(ΔG, digits=2)
end

function dg(structures::Vector{SeqFold.Structure})::Float64
    ΔG = sum(s.e for s in structures)
    return round(ΔG, digits=2)
end

"""
    SeqFold.dg_cache(seq; temp = 37.0) -> Matrix{Float64}

Compute a matrix of free energy values for all possible subsequences of a nucleic acid sequence.

The resulting matrix has element `[i, j]` representing the minimum free energy (ΔG) of the 
subsequence from position `i` to position `j`. This cache enables efficient energy calculations 
for various subsequences without redundant computations.

# Arguments
- `seq::AbstractString`: The nucleic acid sequence to analyze
- `temp::Real`: The temperature (°C) at which to perform the energy calculation (default: `37.0`).

# Returns
A `Matrix{Float64}` where element `[i, j]` contains the free energy (in kcal/mol) of the subsequence 
from position `i` to position `j`, inclusive. Elements where `j < i` contain `NaN` as they represent 
invalid ranges, and single-nucleotide subsequences also have `NaN` as they don't have meaningful energy values.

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
    The reliability of this function is questionable. For given `SeqFold.dg_cache(seq)` its `[1, end]`-th element
    always equals to the `dg(seq)` called for the same `temp` value, but other `[i, j]` values
    oftentimes fail to represent exact `dg(seq[i:j])`. The flaw may be with the original algorithm, as
    [was shown](https://github.com/Lattice-Automation/seqfold/issues/20).

# See also
[`fold`](@ref), [`SeqFold.tm_cache`](@ref), [`SeqFold.gc_cache`](@ref)
"""
function dg_cache(seq::AbstractString; temp::Real = 37.0)::Matrix{Float64}
    v_cache, w_cache = _cache(seq, temp)
    n = length(seq)
    cache = fill(NaN64, n,n)
    
    for i in 1:n
        for j in i+1:n
            if j - i < 4
                cache[i, j] = Inf
            else
                structs = _traceback(i, j, v_cache, w_cache)
                ΔG = sum(s.e for s in structs)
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
- `structs::Vector{Structure}`: A vector of `Structure` objects describing the folded structure,
  typically obtained from the [`fold`](@ref) function.

# Examples
```jldoctest
julia> s = "AATTACGTTAC";

julia> dot_bracket(s, fold(s))
"((.....)).."

julia> seq2 = "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT";

julia> structs2 = fold(seq2)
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

julia> dbn = dot_bracket(seq2, structs2)
"..((.((((.((...((.((....)).)).)).)))).)).........."

julia> length(dbn) == length(seq2)
true

julia> count(==('('), dbn)  # Count base pairs
12
```

# Notes
- The function only considers the base pairs explicitly listed in the `.ij` field of each `Structure`.
- It does not validate that the input structures are consistent or represent a physically possible configuration.
- Pseudoknots (non-nested base pairs) are not handled by this simple representation and will not be correctly shown
  if present in the input structures.

# See also
[`fold`](@ref), [`SeqFold.Structure`](@ref)
"""
function dot_bracket(seq::AbstractString, structs::Vector{Structure})
    n = length(seq)
    result = fill('.', n)
    for s in structs
        if length(s.ij) == 1
            i, j = only(s.ij)
            result[i] = '('
            result[j] = ')'
        end
    end
    return String(result)
end

mutable struct FoldWorkspace
    depth::Int
    bufs::Vector{Vector{Tuple{Int,Int}}}
    mb_a::Float64
    mb_b::Float64
    mb_c::Float64
    mb_strain::Float64
    temp::Float64
    emap::Energies
    nn_e::Vector{Float64}
    tmm_e::Vector{Float64}
    imm_e::Vector{Float64}
    de_e::Vector{Float64}
    int_loop_e::Vector{Float64}
    bulge_loop_e::Vector{Float64}
    hairpin_loop_e::Vector{Float64}
    asym_e::Float64
    closure_e::Float64
    mm_ag_e::Float64
    mm_ga_e::Float64
    mm_gg_e::Float64
    mm_uu_e::Float64
    mm23_ry_ag_e::Float64
    mm23_yr_ag_e::Float64
    mm23_ry_ga_e::Float64
    mm23_yr_ga_e::Float64
    mm23_gg_e::Float64
    mm23_uu_e::Float64
end

function _fill_energy_lut!(dest::Vector{Float64}, lut::BpLookup, temp::Float64)
    @inbounds for i in eachindex(dest)
        h = lut.dh[i]
        dest[i] = isnan(h) ? NaN : (h - temp * lut.ds[i] / 1000.0)
    end
    return dest
end

@inline function _init_ws!(ws::FoldWorkspace, temp::Float64, emap::Energies=RNA_ENERGIES)
    ws.mb_a = _d_g(RNA_MULTIBRANCH_A[1], RNA_MULTIBRANCH_A[2], temp)
    ws.mb_b = _d_g(RNA_MULTIBRANCH_B[1], RNA_MULTIBRANCH_B[2], temp)
    ws.mb_c = _d_g(RNA_MULTIBRANCH_C[1], RNA_MULTIBRANCH_C[2], temp)
    ws.mb_strain = _d_g(RNA_MULTIBRANCH_STRAIN[1], RNA_MULTIBRANCH_STRAIN[2], temp)
    ws.temp = temp
    ws.emap = emap
    if emap === RNA_ENERGIES
        _fill_energy_lut!(ws.nn_e, RNA_NN_LUT, temp)
        _fill_energy_lut!(ws.tmm_e, RNA_TMM_LUT, temp)
        _fill_energy_lut!(ws.imm_e, RNA_IMM_LUT, temp)
        _fill_energy_lut!(ws.de_e, RNA_DE_LUT, temp)
        ws.asym_e = _d_g(RNA_INTERNAL_ASYMMETRY[1], RNA_INTERNAL_ASYMMETRY[2], temp)
        ws.closure_e = _d_g(RNA_INTERNAL_AU_GU_CLOSURE[1], RNA_INTERNAL_AU_GU_CLOSURE[2], temp)
        ws.mm_ag_e = _d_g(RNA_INTERNAL_MM_AG[1], RNA_INTERNAL_MM_AG[2], temp)
        ws.mm_ga_e = _d_g(RNA_INTERNAL_MM_GA[1], RNA_INTERNAL_MM_GA[2], temp)
        ws.mm_gg_e = _d_g(RNA_INTERNAL_MM_GG[1], RNA_INTERNAL_MM_GG[2], temp)
        ws.mm_uu_e = _d_g(RNA_INTERNAL_MM_UU[1], RNA_INTERNAL_MM_UU[2], temp)
        ws.mm23_ry_ag_e = _d_g(RNA_INTERNAL_MM_2X3_RY_AG[1], RNA_INTERNAL_MM_2X3_RY_AG[2], temp)
        ws.mm23_yr_ag_e = _d_g(RNA_INTERNAL_MM_2X3_YR_AG[1], RNA_INTERNAL_MM_2X3_YR_AG[2], temp)
        ws.mm23_ry_ga_e = _d_g(RNA_INTERNAL_MM_2X3_RY_GA[1], RNA_INTERNAL_MM_2X3_RY_GA[2], temp)
        ws.mm23_yr_ga_e = _d_g(RNA_INTERNAL_MM_2X3_YR_GA[1], RNA_INTERNAL_MM_2X3_YR_GA[2], temp)
        ws.mm23_gg_e = _d_g(RNA_INTERNAL_MM_2X3_GG[1], RNA_INTERNAL_MM_2X3_GG[2], temp)
        ws.mm23_uu_e = _d_g(RNA_INTERNAL_MM_2X3_UU[1], RNA_INTERNAL_MM_2X3_UU[2], temp)
    elseif emap === DNA_ENERGIES
        _fill_energy_lut!(ws.nn_e, DNA_NN_LUT, temp)
        _fill_energy_lut!(ws.tmm_e, DNA_TMM_LUT, temp)
        _fill_energy_lut!(ws.imm_e, DNA_IMM_LUT, temp)
        _fill_energy_lut!(ws.de_e, DNA_DE_LUT, temp)
    end
    for k in 1:30
        d_h, d_s = emap.INTERNAL_LOOPS[k]
        ws.int_loop_e[k] = _d_g(d_h, d_s, temp)
        d_h, d_s = emap.BULGE_LOOPS[k]
        ws.bulge_loop_e[k] = _d_g(d_h, d_s, temp)
        d_h, d_s = emap.HAIRPIN_LOOPS[k]
        ws.hairpin_loop_e[k] = _d_g(d_h, d_s, temp)
    end
    return ws
end

struct SeqData
    s::String
    code::Vector{UInt8}
    pos::NTuple{4,Vector{Int}}
    ws::FoldWorkspace
end

@inline function _acquire_branch_buf!(ws::FoldWorkspace)
    d = ws.depth + 1
    ws.depth = d
    if d > length(ws.bufs)
        push!(ws.bufs, Tuple{Int,Int}[])
    end
    buf = ws.bufs[d]
    empty!(buf)
    return buf
end

@inline function _release_branch_buf!(ws::FoldWorkspace)
    ws.depth -= 1
    return nothing
end

Base.length(sd::SeqData) = length(sd.s)
Base.getindex(sd::SeqData, i::Int) = sd.s[i]
_seqstring(seq::SeqData) = seq.s
_seqstring(seq::AbstractString) = String(seq)

function _seqdata(seq::AbstractString)
    st = String(seq)
    code = Vector{UInt8}(undef, length(st))
    pos = (Int[], Int[], Int[], Int[])
    for (i, c) in enumerate(st)
        b = _base4(c)
        code[i] = b
        push!(pos[b], i)
    end
    ws = FoldWorkspace(0, [Tuple{Int,Int}[] for _ in 1:(length(st) + 4)], 0.0, 0.0, 0.0, 0.0,
                       310.15, RNA_ENERGIES, fill(NaN, 625), fill(NaN, 625), fill(NaN, 625), fill(NaN, 625),
                       zeros(30), zeros(30), zeros(30), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                       0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    return SeqData(st, code, pos, ws)
end

@inline function _comp_code(b::Integer)::UInt8
    return b == 1 ? 4 : b == 2 ? 3 : b == 3 ? 2 : 1
end

"""Create caches for the w_cache and v_cache

The Structs is useful for gathering many possible energies
between a series of `(i,j)` combinations.

Args:
    seq: The sequence to fold

Keyword Args:
    temp: The temperature to fold at

Returns:
    `(w_cache, v_cache)` tuple
"""
function _cache(seq, temp)
    if !(-50 ≤ temp ≤ 150)
        throw(ArgumentError("Temperature in °C is outside reasonable [-50, 150] range"))
    end
    temp_K = temp + 273.15

    seq, n, _, is_dna = _parse_input(seq, is_dna=nothing)

    emap = is_dna ? DNA_ENERGIES : RNA_ENERGIES

    sd = _seqdata(seq)
    _init_ws!(sd.ws, temp_K, emap)
    v_cache = [fill(STRUCT_DEFAULT, n) for _ in 1:n]
    w_cache = [fill(STRUCT_DEFAULT, n) for _ in 1:n]

    _fill_caches!(sd, n, temp_K, v_cache, w_cache, emap)

    return v_cache, w_cache
end

"""
Find and return the lowest free energy structure in Sij subsequence (1-based indices).
This function calculates and stores results in `w_cache` to avoid recomputation.
Figure 2B in Zuker and Stiegler, 1981.

Args:
    seq: The sequence being folded.
    i: The start index.
    j: The end index (1-based, inclusive).
    temp: The temperature in Kelvin.
    v_cache: Free energy cache for if `i` and `j` base pair. Stores `Structure`.
    w_cache: Free energy cache for lowest energy structure from `i` to `j`. Stores `Structure`.
    emap: Energy map for DNA/RNA (`Energies` struct).

Returns:
    Structure: The minimum free energy structure for the subsequence from `i` to `j`.
"""
function _w!(seq::SeqData, i, j, temp, v_cache, w_cache, emap)::Structure

    
    if w_cache[i][j] !== STRUCT_DEFAULT
        return w_cache[i][j]
    end

    if j - i < 4
        w_cache[i][j] = STRUCT_NULL
        return w_cache[i][j]
    end


    w1 = w_cache[i + 1][j]
    if w1 === STRUCT_DEFAULT
        w1 = _w!(seq, i + 1, j, temp, v_cache, w_cache, emap)
    end
    w2 = w_cache[i][j - 1]
    if w2 === STRUCT_DEFAULT
        w2 = _w!(seq, i, j - 1, temp, v_cache, w_cache, emap)
    end
    w3 = v_cache[i][j]
    if w3 === STRUCT_DEFAULT
        w3 = _v!(seq, i, j, temp, v_cache, w_cache, emap)
    end

    best123 = _min_struct(w1, w2, w3)
    branches_buf = _acquire_branch_buf!(seq.ws)
    best_w4_e = Inf
    best_w4_k = 0
    best_w4_unpaired::Int = 0
    @inbounds for k in (i + 1):(j - 2)
        left = w_cache[i][k]
        right = w_cache[k + 1][j]
        if left === STRUCT_DEFAULT
            left = _w!(seq, i, k, temp, v_cache, w_cache, emap)
        end
        if right === STRUCT_DEFAULT
            right = _w!(seq, k + 1, j, temp, v_cache, w_cache, emap)
        end
        if !isfinite(left.e) || !isfinite(right.e) ||
           isempty(left.ij) || isempty(right.ij)
            continue
        end
        e, unpaired = _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                         temp, v_cache, w_cache, emap, false)
        if e < best_w4_e
            best_w4_e = e
            best_w4_k = k
            best_w4_unpaired = unpaired
        end
    end
    if best_w4_k != 0 && best_w4_e < best123.e
        left = w_cache[i][best_w4_k]
        right = w_cache[best_w4_k + 1][j]
        if left === STRUCT_DEFAULT
            left = _w!(seq, i, best_w4_k, temp, v_cache, w_cache, emap)
        end
        if right === STRUCT_DEFAULT
            right = _w!(seq, best_w4_k + 1, j, temp, v_cache, w_cache, emap)
        end
        _multi_branch_from!(branches_buf, left, right, seq, i, j,
                            temp, v_cache, w_cache, emap, false)
        best_w4_count = length(branches_buf)
        w4 = Structure(
            best_w4_e,
            "BIFURCATION:" * string(best_w4_unpaired) * "n/" * string(best_w4_count) * "h",
            branches_buf,
        )
        # Transfer ownership of branches_buf to the structure and give the
        # workspace a fresh empty buffer for future reuse.
        seq.ws.bufs[seq.ws.depth] = Tuple{Int,Int}[]
        _release_branch_buf!(seq.ws)
        return w_cache[i][j] = w4
    end
    _release_branch_buf!(seq.ws)
    return w_cache[i][j] = best123
end

function _w!(seq::AbstractString, i, j, temp, v_cache, w_cache, emap)::Structure
    sd = _seqdata(seq)
    _init_ws!(sd.ws, temp, emap)
    return _w!(sd, i, j, temp, v_cache, w_cache, emap)
end

"""
Find, store and return the minimum free energy of the structure between i and j.
If i and j don't base pair, store and return INF.
See: Figure 2B of Zuker, 1981

Args:
    seq: The sequence being folded (uppercase).
    i: The start index.
    j: The end index (1-based, inclusive).
    temp: The temperature in Kelvin.
    v_cache: Free energy cache for if i and j base pair. Stores `Structure`.
    w_cache: Free energy cache for lowest energy structure from i to j. Stores `Structure`.
    emap: Energy map for DNA/RNA (`Energies` struct).

Returns:
    Structure: The minimum free energy structure possible between i and j.
"""
function _v!(seq::SeqData, i, j, temp, v_cache, w_cache, emap)::Structure
    if v_cache[i][j] !== STRUCT_DEFAULT
        return v_cache[i][j]
    end

    s = seq.s
    code = seq.code
    bi = Int(code[i])
    bj = Int(code[j])
    if _comp_code(bi) != bj
        v_cache[i][j] = STRUCT_NULL
        return v_cache[i][j]
    end

    n = length(code)

    isolated_outer = true
    if i > 1 && j < n
        isolated_outer = _comp_code(Int(code[i - 1])) != Int(code[j + 1])
    end
    isolated_inner = _comp_code(Int(code[i + 1])) != Int(code[j - 1])

    if isolated_outer && isolated_inner
        v_cache[i][j] = Structure(1600.0) # kcal/mol
        return v_cache[i][j]
    end

    # --- Energy E1: Hairpin Loop ---
    e1_energy = _hairpin(s, i, j, temp, emap)
    if j - i == 4
        pair_hairpin = _pair(s, i, i + 1, j, j - 1)
        e1 = Structure(e1_energy, "HAIRPIN:" * pair_hairpin)
        v_cache[i][j] = e1
        w_cache[i][j] = e1
        return v_cache[i][j]
    end

    # --- Energy E2: Stacking/Bulge/Interior Loop ---
    is_rna = emap === RNA_ENERGIES
    nn_lut = is_rna ? RNA_NN_LUT : DNA_NN_LUT
    pair_left_idx = _bp_index(bi, Int(code[i + 1]), bj, Int(code[j - 1]))
    pair_left_present = !isnan(nn_lut.dh[pair_left_idx])

    best_e2_e = Inf
    best_kind = 0
    best_i1 = 0
    best_j1 = 0
    # E2: stack / bulge / internal loop candidates.
    # Treat the first i1 (stack or right bulge) separately so the remaining
    # loop has bulge_left=true.  Within each i1, j1=j-1 is the last sorted
    # candidate, so process it after earlier j1 values to preserve tie order.
    if i + 1 <= j - 3
        i1 = i + 1
        bi1 = Int(code[i1])
        pos = seq.pos[Int(_comp_code(bi1))]
        kstart = searchsortedfirst(pos, i1 + 4)
        kend = searchsortedlast(pos, j - 1)
        if kstart <= kend
            has_end = @inbounds pos[kend] == j - 1
            last = kend - (has_end ? 1 : 0)
            for kk in kstart:last
                j1 = @inbounds pos[kk]
                e2_test_energy = _bulge(seq, i, i1, j, j1, temp, emap)
                kind = 4
                inner = @inbounds v_cache[i1][j1]
                if inner === STRUCT_DEFAULT
                    inner = _v!(seq, i1, j1, temp, v_cache, w_cache, emap)
                end
                e2_test_energy += inner.e
                if e2_test_energy < best_e2_e
                    best_e2_e = e2_test_energy
                    best_kind = kind
                    best_i1 = i1
                    best_j1 = j1
                end
            end
            if has_end
                j1 = j - 1
                e2_test_energy = _stack_internal4(seq, i, i1, j, j1, temp, emap)
                inner = @inbounds v_cache[i1][j1]
                if inner === STRUCT_DEFAULT
                    inner = _v!(seq, i1, j1, temp, v_cache, w_cache, emap)
                end
                e2_test_energy += inner.e
                if e2_test_energy < best_e2_e
                    best_e2_e = e2_test_energy
                    best_kind = 1
                    best_i1 = i1
                    best_j1 = j1
                end
            end
        end
    end

    for i1 in (i + 2):(j - 3)
        bi1 = Int(code[i1])
        pos = seq.pos[Int(_comp_code(bi1))]
        kstart = searchsortedfirst(pos, i1 + 4)
        kend = searchsortedlast(pos, j - 1)
        kstart > kend && continue
        has_end = @inbounds pos[kend] == j - 1
        last = kend - (has_end ? 1 : 0)
        if !pair_left_present
            @inbounds for kk in kstart:last
                j1 = pos[kk]
                pair_right_idx = _bp_index(Int(code[i1 - 1]), bi1, Int(code[j1 + 1]), Int(code[j1]))
                !isnan(nn_lut.dh[pair_right_idx]) && continue
                if is_rna
                    e2_test_energy = _internal_loop_rna_code(seq.code, seq.ws, i, i1, j, j1,
                                                             temp, emap, i1 - i - 1, j - j1 - 1)
                else
                    e2_test_energy = _internal_loop(seq, i, i1, j, j1, temp, emap)
                end
                inner = @inbounds v_cache[i1][j1]
                if inner === STRUCT_DEFAULT
                    inner = _v!(seq, i1, j1, temp, v_cache, w_cache, emap)
                end
                e2_test_energy += inner.e
                if e2_test_energy < best_e2_e
                    best_e2_e = e2_test_energy
                    best_kind = 2
                    best_i1 = i1
                    best_j1 = j1
                end
            end
        end
        if has_end
            j1 = j - 1
            e2_test_energy = _bulge(seq, i, i1, j, j1, temp, emap)
            inner = @inbounds v_cache[i1][j1]
            if inner === STRUCT_DEFAULT
                inner = _v!(seq, i1, j1, temp, v_cache, w_cache, emap)
            end
            e2_test_energy += inner.e
            if e2_test_energy < best_e2_e
                best_e2_e = e2_test_energy
                best_kind = 3
                best_i1 = i1
                best_j1 = j1
            end
        end
    end
    best12 = 1
    best12_e = e1_energy
    if best_kind != 0 && best_e2_e < best12_e
        best12 = 2
        best12_e = best_e2_e
    end

    # --- Energy E3: Multibranch Loop ---
    if !isolated_outer || i == 1 || j == n
        branches_buf = _acquire_branch_buf!(seq.ws)
        best_e3_e = Inf
        best_e3_k = 0
        best_e3_unpaired::Int = 0
        @inbounds for k in (i + 1):(j - 2)
            left = w_cache[i + 1][k]
            right = w_cache[k + 1][j - 1]
            if left === STRUCT_DEFAULT
                left = _w!(seq, i + 1, k, temp, v_cache, w_cache, emap)
            end
            if right === STRUCT_DEFAULT
                right = _w!(seq, k + 1, j - 1, temp, v_cache, w_cache, emap)
            end
            if !isfinite(left.e) || !isfinite(right.e) ||
               isempty(left.ij) || isempty(right.ij)
                continue
            end
            e, unpaired = _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                             temp, v_cache, w_cache, emap, true)
            if e < best_e3_e
                best_e3_e = e
                best_e3_k = k
                best_e3_unpaired = unpaired
            end
        end
        if best_e3_k != 0 && best_e3_e < best12_e
            left = w_cache[i + 1][best_e3_k]
            right = w_cache[best_e3_k + 1][j - 1]
            if left === STRUCT_DEFAULT
                left = _w!(seq, i + 1, best_e3_k, temp, v_cache, w_cache, emap)
            end
            if right === STRUCT_DEFAULT
                right = _w!(seq, best_e3_k + 1, j - 1, temp, v_cache, w_cache, emap)
            end
            _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                temp, v_cache, w_cache, emap, true)
            e3_count = length(branches_buf) + 1
            e3 = Structure(
                best_e3_e,
                "BIFURCATION:" * string(best_e3_unpaired) * "n/" * string(e3_count) * "h",
                branches_buf,
            )
            seq.ws.bufs[seq.ws.depth] = Tuple{Int,Int}[]
            _release_branch_buf!(seq.ws)
            return v_cache[i][j] = e3
        end
        _release_branch_buf!(seq.ws)
    end

    if best12 == 2
        if best_kind == 1
            pair = _pair(s, i, best_i1, j, best_j1)
            e2_test_type = "STACK:" * pair
            if (i > 1 && j == n) || (i == 1 && j < n)
                e2_test_type = "STACK_DE:" * pair
            end
        elseif best_kind == 2
            loop_size_left = best_i1 - i
            loop_size_right = j - best_j1
            e2_test_type = string("INTERIOR_LOOP:", loop_size_left, '/', loop_size_right)
            if loop_size_left == 2 && loop_size_right == 2
                e2_test_type = string("STACK:", s[i:best_i1], '/', reverse(s[best_j1:j]))
            end
        elseif best_kind == 3
            e2_test_type = string("BULGE:", best_i1 - i)
        else
            e2_test_type = string("BULGE:", j - best_j1)
        end
        return v_cache[i][j] = Structure(best_e2_e, e2_test_type, [(best_i1, best_j1)])
    end

    pair_hairpin = _pair(s, i, i + 1, j, j - 1)
    return v_cache[i][j] = Structure(e1_energy, "HAIRPIN:" * pair_hairpin)
end

function _v!(seq::AbstractString, i, j, temp, v_cache, w_cache, emap)::Structure
    sd = _seqdata(seq)
    _init_ws!(sd.ws, temp, emap)
    return _v!(sd, i, j, temp, v_cache, w_cache, emap)
end

function _fill_caches!(seq::SeqData, n, temp, v_cache, w_cache, emap)
    v_energy = [fill(Inf, n) for _ in 1:n]
    w_energy = [fill(Inf, n) for _ in 1:n]
    if n >= 4
        @inbounds for i in 1:(n - 3)
            w_cache[i][i + 3] = STRUCT_NULL
        end
    elseif n >= 1
        w_cache[1][n] = STRUCT_NULL
    end
    for span in 4:(n - 1)
        @inbounds for i in 1:(n - span)
            j = i + span
            vst = _v_core!(seq, i, j, temp, v_cache, w_cache, emap, v_energy, w_energy)
            v_energy[i][j] = vst.e
            wst = _w_core!(seq, i, j, temp, v_cache, w_cache, emap, v_energy, w_energy)
            w_energy[i][j] = wst.e
        end
    end
    return nothing
end

function _w_core!(seq::SeqData, i, j, temp, v_cache, w_cache, emap, v_energy, w_energy)::Structure


    w1 = w_cache[i + 1][j]
    w2 = w_cache[i][j - 1]
    w3 = v_cache[i][j]

    best123 = _min_struct(w1, w2, w3)
    branches_buf = _acquire_branch_buf!(seq.ws)
    best_w4_e = Inf
    best_w4_k = 0
    best_w4_unpaired::Int = 0
    is_rna = emap === RNA_ENERGIES
    mb_a = seq.ws.mb_a
    mb_b = seq.ws.mb_b
    mb_c = seq.ws.mb_c
    ma, mb, mc, md = is_rna ? (0.0, 0.0, 0.0, 0.0) : emap.MULTIBRANCH
    @inbounds for k in (i + 1):(j - 2)
        le = w_energy[i][k]
        re = w_energy[k + 1][j]
        if !isfinite(le) || !isfinite(re)
            continue
        end
        left = w_cache[i][k]
        right = w_cache[k + 1][j]
        if isempty(left.ij) || isempty(right.ij)
            continue
        end
        if length(left.ij) == 1 && length(right.ij) == 1
            i1, j1 = left.ij[1]
            i2, j2 = right.ij[1]
            ur = i2 - j1 - 1
            de = ur != 0 ? _stack_internal4(seq, i1 - 1, i1, j1 + 1, j1, temp, emap) : 0.0
            e_sum = de + w_energy[i1][j1] + w_energy[i2][j2]
            if is_rna
                asym = abs((i1 - j2 - 1) - ur)
                avg_asym = min(2.0, asym / 2)
                e_mb = mb_a + avg_asym * mb_b + 2 * mb_c
            else
                e_mb = ur == 0 ? ma + md : ma + 2 * mb + mc * ur
            end
            e = e_mb + e_sum
            unpaired = ur
        else
            e, unpaired = _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                             temp, v_cache, w_cache, emap, false)
        end
        if e < best_w4_e
            best_w4_e = e
            best_w4_k = k
            best_w4_unpaired = unpaired
        end
    end
    if best_w4_k != 0 && best_w4_e < best123.e
        left = w_cache[i][best_w4_k]
        right = w_cache[best_w4_k + 1][j]
        _multi_branch_from!(branches_buf, left, right, seq, i, j,
                            temp, v_cache, w_cache, emap, false)
        best_w4_count = length(branches_buf)
        w4 = Structure(
            best_w4_e,
            "BIFURCATION:" * string(best_w4_unpaired) * "n/" * string(best_w4_count) * "h",
            branches_buf,
        )
        # Transfer ownership of branches_buf to the structure and give the
        # workspace a fresh empty buffer for future reuse.
        seq.ws.bufs[seq.ws.depth] = Tuple{Int,Int}[]
        _release_branch_buf!(seq.ws)
        return w_cache[i][j] = w4
    end
    _release_branch_buf!(seq.ws)
    return w_cache[i][j] = best123
end


function _v_core!(seq::SeqData, i, j, temp, v_cache, w_cache, emap, v_energy, w_energy)::Structure
    s = seq.s
    code = seq.code
    bi = Int(code[i])
    bj = Int(code[j])
    if _comp_code(bi) != bj
        v_cache[i][j] = STRUCT_NULL
        return v_cache[i][j]
    end

    n = length(code)

    isolated_outer = true
    if i > 1 && j < n
        isolated_outer = _comp_code(Int(code[i - 1])) != Int(code[j + 1])
    end
    isolated_inner = _comp_code(Int(code[i + 1])) != Int(code[j - 1])

    if isolated_outer && isolated_inner
        v_cache[i][j] = Structure(1600.0) # kcal/mol
        return v_cache[i][j]
    end

    # --- Energy E1: Hairpin Loop ---
    e1_energy = _hairpin(s, i, j, temp, emap)
    if j - i == 4
        pair_hairpin = _pair(s, i, i + 1, j, j - 1)
        e1 = Structure(e1_energy, "HAIRPIN:" * pair_hairpin)
        v_cache[i][j] = e1
        w_cache[i][j] = e1
        return v_cache[i][j]
    end

    # --- Energy E2: Stacking/Bulge/Interior Loop ---
    is_rna = emap === RNA_ENERGIES
    nn_lut = is_rna ? RNA_NN_LUT : DNA_NN_LUT
    pair_left_idx = _bp_index(bi, Int(code[i + 1]), bj, Int(code[j - 1]))
    pair_left_present = !isnan(nn_lut.dh[pair_left_idx])

    best_e2_e = Inf
    best_kind = 0
    best_i1 = 0
    best_j1 = 0
    kends = (searchsortedlast(seq.pos[1], j - 1),
             searchsortedlast(seq.pos[2], j - 1),
             searchsortedlast(seq.pos[3], j - 1),
             searchsortedlast(seq.pos[4], j - 1))
    # E2: stack / bulge / internal loop candidates.
    # Treat the first i1 (stack or right bulge) separately so the remaining
    # loop has bulge_left=true.  Within each i1, j1=j-1 is the last sorted
    # candidate, so process it after earlier j1 values to preserve tie order.
    if i + 1 <= j - 3
        i1 = i + 1
        bi1 = Int(code[i1])
        pos = seq.pos[Int(_comp_code(bi1))]
        kstart = searchsortedfirst(pos, i1 + 4)
        kend = @inbounds kends[Int(_comp_code(bi1))]
        if kstart <= kend
            has_end = @inbounds pos[kend] == j - 1
            last = kend - (has_end ? 1 : 0)
            for kk in kstart:last
                j1 = @inbounds pos[kk]
                e2_test_energy = _bulge(seq, i, i1, j, j1, temp, emap)
                kind = 4
                e2_test_energy += @inbounds v_energy[i1][j1]
                if e2_test_energy < best_e2_e
                    best_e2_e = e2_test_energy
                    best_kind = kind
                    best_i1 = i1
                    best_j1 = j1
                end
            end
            if has_end
                j1 = j - 1
                e2_test_energy = _stack_internal4(seq, i, i1, j, j1, temp, emap)
                e2_test_energy += @inbounds v_energy[i1][j1]
                if e2_test_energy < best_e2_e
                    best_e2_e = e2_test_energy
                    best_kind = 1
                    best_i1 = i1
                    best_j1 = j1
                end
            end
        end
    end

    for i1 in (i + 2):(j - 3)
        bi1 = Int(code[i1])
        pos = seq.pos[Int(_comp_code(bi1))]
        kstart = searchsortedfirst(pos, i1 + 4)
        kend = @inbounds kends[Int(_comp_code(bi1))]
        kstart > kend && continue
        has_end = @inbounds pos[kend] == j - 1
        last = kend - (has_end ? 1 : 0)
        if !pair_left_present
            @inbounds for kk in kstart:last
                j1 = pos[kk]
                pair_right_idx = _bp_index(Int(code[i1 - 1]), bi1, Int(code[j1 + 1]), Int(code[j1]))
                !isnan(nn_lut.dh[pair_right_idx]) && continue
                if is_rna
                    e2_test_energy = _internal_loop_rna_code(seq.code, seq.ws, i, i1, j, j1,
                                                             temp, emap, i1 - i - 1, j - j1 - 1)
                else
                    e2_test_energy = _internal_loop(seq, i, i1, j, j1, temp, emap)
                end
                e2_test_energy += @inbounds v_energy[i1][j1]
                if e2_test_energy < best_e2_e
                    best_e2_e = e2_test_energy
                    best_kind = 2
                    best_i1 = i1
                    best_j1 = j1
                end
            end
        end
        if has_end
            j1 = j - 1
            e2_test_energy = _bulge(seq, i, i1, j, j1, temp, emap)
            e2_test_energy += @inbounds v_energy[i1][j1]
            if e2_test_energy < best_e2_e
                best_e2_e = e2_test_energy
                best_kind = 3
                best_i1 = i1
                best_j1 = j1
            end
        end
    end
    best12 = 1
    best12_e = e1_energy
    if best_kind != 0 && best_e2_e < best12_e
        best12 = 2
        best12_e = best_e2_e
    end

    # --- Energy E3: Multibranch Loop ---
    if !isolated_outer || i == 1 || j == n
        branches_buf = _acquire_branch_buf!(seq.ws)
        best_e3_e = Inf
        best_e3_k = 0
        best_e3_unpaired::Int = 0
        mb_a = seq.ws.mb_a
        mb_b = seq.ws.mb_b
        mb_c = seq.ws.mb_c
        mb_strain = seq.ws.mb_strain
        ma, mb, mc, md = is_rna ? (0.0, 0.0, 0.0, 0.0) : emap.MULTIBRANCH
        @inbounds for k in (i + 1):(j - 2)
            le = w_energy[i + 1][k]
            re = w_energy[k + 1][j - 1]
            if !isfinite(le) || !isfinite(re)
                continue
            end
            left = w_cache[i + 1][k]
            right = w_cache[k + 1][j - 1]
            if isempty(left.ij) || isempty(right.ij)
                continue
            end
            if length(left.ij) == 1 && length(right.ij) == 1
                i1, j1 = left.ij[1]
                i2, j2 = right.ij[1]
                ul1 = i1 - j - 1
                ur1 = i2 - j1 - 1
                de1 = ur1 != 0 ? _stack_internal4(seq, i1 - 1, i1, j1 + 1, j1, temp, emap) : 0.0
                e_sum = de1
                unpaired = ur1
                asym_sum = abs(ul1 - ur1)
                e_sum += w_energy[i1][j1]
                ul2 = i2 - j1 - 1
                ur2 = j - j2 - 1
                if ul2 != 0 && ur2 != 0
                    de2 = _stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap)
                elseif ur2 != 0
                    de2 = _stack(seq, -1, i2, j2 + 1, j2, temp, emap)
                    if ur2 == 1
                        de2 = min(_stack(seq, i, -1, j, j - 1, temp, emap), de2)
                    end
                else
                    de2 = 0.0
                end
                e_sum += de2
                unpaired += ur2
                asym_sum += abs(ul2 - ur2)
                e_sum += w_energy[i2][j2]
                ul3 = j - j2 - 1
                ur3 = i1 - i - 1
                if ul3 != 0 && ur3 != 0
                    de3 = _stack_internal4(seq, i - 1, i, j + 1, j, temp, emap)
                elseif ur3 != 0
                    de3 = _stack(seq, i, i + 1, j, -1, temp, emap)
                    if ur3 == 1
                        de3 = min(_stack(seq, i1 - 1, i1, -1, j1, temp, emap), de3)
                    end
                else
                    de3 = 0.0
                end
                e_sum += de3
                unpaired += ur3
                asym_sum += abs(ul3 - ur3)
                if is_rna
                    avg_asym = min(2.0, asym_sum / 3)
                    e_mb = mb_a + avg_asym * mb_b + 3 * mb_c
                    if unpaired < 2
                        e_mb += mb_strain
                    end
                else
                    e_mb = unpaired == 0 ? ma + md : ma + 3 * mb + mc * unpaired
                end
                e = e_mb + e_sum
            else
                e, unpaired = _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                                 temp, v_cache, w_cache, emap, true)
            end
            if e < best_e3_e
                best_e3_e = e
                best_e3_k = k
                best_e3_unpaired = unpaired
            end
        end
        if best_e3_k != 0 && best_e3_e < best12_e
            left = w_cache[i + 1][best_e3_k]
            right = w_cache[best_e3_k + 1][j - 1]
            _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                temp, v_cache, w_cache, emap, true)
            e3_count = length(branches_buf) + 1
            e3 = Structure(
                best_e3_e,
                "BIFURCATION:" * string(best_e3_unpaired) * "n/" * string(e3_count) * "h",
                branches_buf,
            )
            seq.ws.bufs[seq.ws.depth] = Tuple{Int,Int}[]
            _release_branch_buf!(seq.ws)
            return v_cache[i][j] = e3
        end
        _release_branch_buf!(seq.ws)
    end

    if best12 == 2
        if best_kind == 1
            pair = _pair(s, i, best_i1, j, best_j1)
            e2_test_type = "STACK:" * pair
            if (i > 1 && j == n) || (i == 1 && j < n)
                e2_test_type = "STACK_DE:" * pair
            end
        elseif best_kind == 2
            loop_size_left = best_i1 - i
            loop_size_right = j - best_j1
            e2_test_type = string("INTERIOR_LOOP:", loop_size_left, '/', loop_size_right)
            if loop_size_left == 2 && loop_size_right == 2
                e2_test_type = string("STACK:", s[i:best_i1], '/', reverse(s[best_j1:j]))
            end
        elseif best_kind == 3
            e2_test_type = string("BULGE:", best_i1 - i)
        else
            e2_test_type = string("BULGE:", j - best_j1)
        end
        return v_cache[i][j] = Structure(best_e2_e, e2_test_type, [(best_i1, best_j1)])
    end

    pair_hairpin = _pair(s, i, i + 1, j, j - 1)
    return v_cache[i][j] = Structure(e1_energy, "HAIRPIN:" * pair_hairpin)
end


"""Return a stack representation, a key for the NN maps

Args:
    s: Sequence being folded
    i: leftmost index
    i1: index to right of i
    j: rightmost index
    j1: index to left of j

Returns:
    string representation of the pair
"""
function _pair(s, i, i1, j, j1)::String
    ss = _seqstring(s)
    g(k) = get(ss, k, '.')
    return string(g(i), g(i1), '/', g(j), g(j1))
end

"""Return the struct with the lowest free energy that isn't -inf (undef)

Args:
    structs: Structures being compared

Returns:
    struct: The min free energy structure
"""
@inline function _min_struct(structs...)
    str = STRUCT_NULL
    for s in structs
        if s.e < str.e
            str = s
        end
    end
    return str
end

"""Find the free energy given delta h, s and temp

Args:
    `d_h`: The enthalpy increment in kcal / mol
    `d_s`: The entropy increment in cal / mol
    `temp_K`: The temperature in Kelvin

Returns:
    The free energy increment in kcal / (mol x K)
"""
@inline function _d_g(d_h, d_s, temp_K)
    d_h - temp_K * d_s / 1000.0
end

"""Estimate the free energy of length `query_len` based on one of length `known_len`.

The Jacobson-Stockmayer entry extrapolation formula is used
for bulges, hairpins, etc that fall outside the 30nt upper limit
for pre-calculated free-energies. See SantaLucia and Hicks (2004).

Args:
    query_len: Length of element without known free energy value
    known_len: Length of element with known free energy value (d_g_x)
    d_g_x: The free energy of the element known_len
    temp_K: Temperature in Kelvin

Returns:
    Free energy for a structure of length `query_len`
"""
const _JS_COEF = 2.44 * 1.9872e-3  # kcal/mol·K
const _LOG_RATIO_30 = [log(i / 30.0) for i in 0:4096]

@inline function _j_s(query_len, known_len, d_g_x, temp_K)::Float64
    if known_len == 30 && query_len <= 4096
        return d_g_x + _JS_COEF * temp_K * _LOG_RATIO_30[query_len + 1]
    end
    return d_g_x + _JS_COEF * temp_K * log(query_len / known_len)
end

"""
Get the free energy for a stack.
Using the indexes i and j, check whether it's at the end of
the sequence or internal. Then check whether it's a match
or mismatch, and return.
Two edge-cases are terminal mismatches and dangling ends.
The energy of a dangling end is added to the energy of a pair
where i XOR j is at the sequence's end.

Args:
    seq: The full folding sequence (uppercase).
    i: The start index on left side of the pair/stack.
    i1: The index to the right of i.
    j: The end index on right side of the pair/stack.
    j1: The index to the left of j.
    temp: Temperature in Kelvin.
    emap: Energy map for DNA/RNA (`Energies` struct).

Returns:
    Float64: The free energy of the NN pairing.
"""
function _stack(seq::SeqData, i, i1, j, j1, temp, emap)::Float64
    code = seq.code
    n = length(code)
    if i > n || i1 > n || j > n || j1 > n
        return 0.0
    end
    b1 = i < 1 ? 0 : Int(code[i])
    b2 = i1 < 1 ? 0 : Int(code[i1])
    b3 = j < 1 ? 0 : Int(code[j])
    b4 = j1 < 1 ? 0 : Int(code[j1])
    idx = _bp_index(b1, b2, b3, b4)
    ws = seq.ws
    use_ws = (emap === ws.emap) && (temp == ws.temp)
    is_rna = emap === RNA_ENERGIES

    if b1 == 0 || b2 == 0 || b3 == 0 || b4 == 0
        if use_ws
            e = ws.de_e[idx]
            isnan(e) && error("missing dangling-end energy entry")
            return e
        end
        lut = is_rna ? RNA_DE_LUT : DNA_DE_LUT
        h = @inbounds lut.dh[idx]
        isnan(h) && error("missing dangling-end energy entry")
        return _d_g(h, @inbounds(lut.ds[idx]), temp)
    end

    if use_ws
        if i > 1 && j < n
            e = @inbounds ws.nn_e[idx]
            if isnan(e)
                e = @inbounds ws.imm_e[idx]
                isnan(e) && error("missing internal-mismatch energy entry")
            end
            return e
        elseif i == 1 && j == n
            e = @inbounds ws.nn_e[idx]
            if isnan(e)
                e = @inbounds ws.tmm_e[idx]
                isnan(e) && error("missing terminal-mismatch energy entry")
            end
            return e
        elseif i > 1 && j == n
            e = @inbounds ws.nn_e[idx]
            if isnan(e)
                e = @inbounds ws.tmm_e[idx]
                isnan(e) && error("missing terminal-mismatch energy entry")
            end
            d_g = e
            de_idx = _bp_index(Int(code[i - 1]), b1, 0, b3)
            e_de = @inbounds ws.de_e[de_idx]
            if !isnan(e_de)
                d_g += e_de
            end
            return d_g
        elseif i == 1 && j < n
            e = @inbounds ws.nn_e[idx]
            if isnan(e)
                e = @inbounds ws.tmm_e[idx]
                isnan(e) && error("missing terminal-mismatch energy entry")
            end
            d_g = e
            de_idx = _bp_index(0, b1, Int(code[j + 1]), b3)
            e_de = @inbounds ws.de_e[de_idx]
            if !isnan(e_de)
                d_g += e_de
            end
            return d_g
        end
        return 0.0
    end

    nn = is_rna ? RNA_NN_LUT : DNA_NN_LUT
    tmm = is_rna ? RNA_TMM_LUT : DNA_TMM_LUT
    imm = is_rna ? RNA_IMM_LUT : DNA_IMM_LUT

    if i > 1 && j < n
        h = nn.dh[idx]
        if isnan(h)
            h = imm.dh[idx]
            isnan(h) && error("missing internal-mismatch energy entry")
            return _d_g(h, imm.ds[idx], temp)
        end
        return _d_g(h, nn.ds[idx], temp)
    elseif i == 1 && j == n
        h = nn.dh[idx]
        if isnan(h)
            h = tmm.dh[idx]
            isnan(h) && error("missing terminal-mismatch energy entry")
            return _d_g(h, tmm.ds[idx], temp)
        end
        return _d_g(h, nn.ds[idx], temp)
    elseif i > 1 && j == n
        h = nn.dh[idx]
        if isnan(h)
            h = tmm.dh[idx]
            isnan(h) && error("missing terminal-mismatch energy entry")
            d_g = _d_g(h, tmm.ds[idx], temp)
        else
            d_g = _d_g(h, nn.ds[idx], temp)
        end
        de_idx = _bp_index(Int(code[i - 1]), b1, 0, b3)
        de_lut = is_rna ? RNA_DE_LUT : DNA_DE_LUT
        h_de = de_lut.dh[de_idx]
        if !isnan(h_de)
            d_g += _d_g(h_de, de_lut.ds[de_idx], temp)
        end
        return d_g
    elseif i == 1 && j < n
        h = nn.dh[idx]
        if isnan(h)
            h = tmm.dh[idx]
            isnan(h) && error("missing terminal-mismatch energy entry")
            d_g = _d_g(h, tmm.ds[idx], temp)
        else
            d_g = _d_g(h, nn.ds[idx], temp)
        end
        de_idx = _bp_index(0, b1, Int(code[j + 1]), b3)
        de_lut = is_rna ? RNA_DE_LUT : DNA_DE_LUT
        h_de = de_lut.dh[de_idx]
        if !isnan(h_de)
            d_g += _d_g(h_de, de_lut.ds[de_idx], temp)
        end
        return d_g
    end
    return 0.0
end

@inline function _stack_internal4(seq::SeqData, i, i1, j, j1, temp, emap)::Float64
    n = length(seq.code)
    if i > 1 && j < n && i <= n && i1 >= 1 && i1 <= n && j1 >= 1 && j1 <= n
        code = seq.code
        b1 = Int(@inbounds code[i])
        b2 = Int(@inbounds code[i1])
        b3 = Int(@inbounds code[j])
        b4 = Int(@inbounds code[j1])
        if b1 != 0 && b2 != 0 && b3 != 0 && b4 != 0
            ws = seq.ws
            if emap === ws.emap && temp == ws.temp
                idx = _bp_index(b1, b2, b3, b4)
                e = @inbounds ws.nn_e[idx]
                if isnan(e)
                    e = @inbounds ws.imm_e[idx]
                    isnan(e) && error("missing internal-mismatch energy entry")
                end
                return e
            end
            idx = _bp_index(b1, b2, b3, b4)
            is_rna = emap === RNA_ENERGIES
            nn = is_rna ? RNA_NN_LUT : DNA_NN_LUT
            imm = is_rna ? RNA_IMM_LUT : DNA_IMM_LUT
            h = @inbounds nn.dh[idx]
            if isnan(h)
                h = @inbounds imm.dh[idx]
                isnan(h) && error("missing internal-mismatch energy entry")
                return _d_g(h, @inbounds(imm.ds[idx]), temp)
            end
            return _d_g(h, @inbounds(nn.ds[idx]), temp)
        end
    end
    return _stack(seq, i, i1, j, j1, temp, emap)
end

function _stack(seq::AbstractString, i, i1, j, j1, temp, emap)::Float64
    sd = _seqdata(seq)
    _init_ws!(sd.ws, temp, emap)
    return _stack(sd, i, i1, j, j1, temp, emap)
end

"""
Calculate the free energy of a hairpin.

Args:
    seq: The sequence we're folding (uppercase).
    i: The index of the start of hairpin.
    j: The index of the end of hairpin (1-based, inclusive).
    temp: Temperature in Kelvin.
    emap: Energy map for DNA/RNA (`Energies` struct).

Returns:
    Float64: The free energy increment from the hairpin structure.
"""
function _hairpin(seq, i, j, temp, emap)::Float64
    # --- Length Check ---
    if j - i < 4
        return Inf
    end

    hairpin = SubString(seq, i, j)
    hairpin_len = length(hairpin) - 2
    pair = _pair(seq, i, i + 1, j, j - 1)

    # --- Terminal Pair Check ---
    if emap.COMPLEMENT[first(hairpin)] != last(hairpin)
        # not known terminal pair, nothing to close "hairpin"
        throw(ErrorException("Hairpin terminal pair does not match complement rules."))
    end

    # --- Special tabulated hairpin loop (total loop stability) ---
    if !isempty(emap.SPECIAL_HAIRPIN_LOOPS) && haskey(emap.SPECIAL_HAIRPIN_LOOPS, hairpin)
        d_h, d_s = emap.SPECIAL_HAIRPIN_LOOPS[hairpin]
        return _d_g(d_h, d_s, temp)
    end

    is_rna = emap === RNA_ENERGIES

    # --- Initialize Energy ---
    d_g::Float64 = 0.0

    if !isempty(emap.TRI_TETRA_LOOPS) && haskey(emap.TRI_TETRA_LOOPS, hairpin)
        # it's a pre-known hairpin with known value (DNA additive correction)
        d_h, d_s = emap.TRI_TETRA_LOOPS[hairpin]
        d_g = _d_g(d_h, d_s, temp)
    end

    # --- Size-Based Penalty ---
    if 1 <= hairpin_len <= 30
        d_h, d_s = emap.HAIRPIN_LOOPS[hairpin_len]
        d_g += _d_g(d_h, d_s, temp)
    else
        # Access the 30th element of the tuple for extrapolation
        d_h, d_s = emap.HAIRPIN_LOOPS[30]
        d_g_inc = _d_g(d_h, d_s, temp)
        d_g += _j_s(hairpin_len, 30, d_g_inc, temp)
    end

    # Add penalty if loop is long enough (> 3 unpaired bases) and pair exists
    if hairpin_len > 3 && haskey(emap.TERMINAL_MM, pair)
         d_h, d_s = emap.TERMINAL_MM[pair]
         d_g += _d_g(d_h, d_s, temp)
    end

    if is_rna
        first_base = first(hairpin)
        last_base = last(hairpin)
        loop_seq = SubString(hairpin, 2, length(hairpin) - 1)

        # AU/GU closing-pair end penalty (NNDB per AU/GU end: +0.45 kcal/mol)
        closes_au_gu = (first_base == 'A' && last_base == 'U') ||
                       (first_base == 'U' && last_base == 'A') ||
                       (first_base == 'G' && last_base == 'U') ||
                       (first_base == 'U' && last_base == 'G')
        if closes_au_gu
            d_h, d_s = RNA_HAIRPIN_AU_GU_END_PENALTY
            d_g += _d_g(d_h, d_s, temp)
        end

        if hairpin_len == 3
            if all(==('C'), loop_seq)
                d_h, d_s = RNA_HAIRPIN_C3_PENALTY
                d_g += _d_g(d_h, d_s, temp)
            end
        elseif hairpin_len > 3
            first_mismatch = string(hairpin[2], hairpin[end - 1])
            if first_mismatch == "UU" || first_mismatch == "GA"
                d_h, d_s = RNA_HAIRPIN_MISMATCH_UU_GA
                d_g += _d_g(d_h, d_s, temp)
            elseif first_mismatch == "GG"
                d_h, d_s = RNA_HAIRPIN_MISMATCH_GG
                d_g += _d_g(d_h, d_s, temp)
            end

            if first_base == 'G' && last_base == 'U' && first_mismatch == "GG"
                d_h, d_s = RNA_HAIRPIN_SPECIAL_GU_CLOSURE
                d_g += _d_g(d_h, d_s, temp)
            end

            if all(==('C'), loop_seq)
                na, sa = RNA_HAIRPIN_ALL_C_A
                nb, sb = RNA_HAIRPIN_ALL_C_B
                d_h = na * hairpin_len + nb
                d_s = sa * hairpin_len + sb
                d_g += _d_g(d_h, d_s, temp)
            end
        end
    else
        # --- Special AT Closing Penalty (SantaLucia 2004, DNA) ---
        # Add penalty if loop length is exactly 3 and closing pair involves 'A'
        if hairpin_len == 3 && (first(hairpin) == 'A' || last(hairpin) == 'A')
            d_g += 0.5 # kcal/mol
        end
    end

    return d_g
end

"""
Calculate the free energy associated with a bulge.

Args:
    seq: The full folding DNA/RNA sequence (uppercase).
    i: The start index of the bulge.
    i1: The index to the right of i.
    j: The end index of the bulge.
    j1: The index to the left of j.
    temp: Temperature in Kelvin.
    emap: Map to DNA/RNA energies (`Energies` struct).

Returns:
    Float64: The increment in free energy from the bulge.
"""
function _bulge(seq, i, i1, j, j1, temp, emap)::Float64
    # --- Calculate Bulge Loop Length ---
    loop_len = max(i1 - i - 1, j - j1 - 1)
    if loop_len <= 0
       throw(ErrorException("Bulge loop length must be positive."))
    end

    # --- Initialize Energy ---
    d_g = 0.0

    # add penalty based on size
    if 1 <= loop_len <= 30
        d_h, d_s = emap.BULGE_LOOPS[loop_len]
        d_g = _d_g(d_h, d_s, temp)
    else
        # it's too large for pre-calculated list, extrapolate
        d_h, d_s = emap.BULGE_LOOPS[30]
        d_g = _d_g(d_h, d_s, temp)
        d_g = _j_s(loop_len, 30, d_g, temp)
    end

    is_rna = emap === RNA_ENERGIES
    if loop_len == 1
        # if len 1, include the delta G of intervening NN (SantaLucia 2004)
        pair = _pair(seq, i, i1, j, j1)
        @assert pair in keys(emap.NN)
        d_g += _stack(seq, i, i1, j, j1, temp, emap)
        if is_rna
            if i1 > i + 1
                bulged = seq[i + 1]
                adjacent = seq[i] == 'C' || seq[i1] == 'C'
            else
                bulged = seq[j - 1]
                adjacent = seq[j] == 'C' || seq[j1] == 'C'
            end
            if bulged == 'C' && adjacent
                d_g += _d_g(RNA_BULGE_SPECIAL_C[1], RNA_BULGE_SPECIAL_C[2], temp)
            end
            p = i1 > i + 1 ? i + 1 : j - 1
            nstates = 1
            q = p - 1
            while q >= 1 && seq[q] == seq[p]
                nstates += 1; q -= 1
            end
            q = p + 1
            while q <= length(seq) && seq[q] == seq[p]
                nstates += 1; q += 1
            end
            if nstates > 1
                d_g -= 1.9872e-3 * temp * log(nstates)
            end
        end
    end
    if is_rna
        if loop_len > 1
            # NNDB Turner 2004: bulges of 2+ nt carry the terminal AU/GU
            # end penalty on each flanking helix end; single-nt bulges do not.
            for (a, b) in ((seq[i], seq[j]), (seq[i1], seq[j1]))
                if (a == 'A' && b == 'U') || (a == 'U' && b == 'A') ||
                   (a == 'G' && b == 'U') || (a == 'U' && b == 'G')
                    d_g += _d_g(RNA_HAIRPIN_AU_GU_END_PENALTY[1],
                                RNA_HAIRPIN_AU_GU_END_PENALTY[2], temp)
                end
            end
        end
    elseif any(k->(seq[k]=='A'), (i, i1, j, j1))
        # Legacy DNA AT terminal-bond penalty.
        d_g += 0.5
    end
    return d_g
end

"""
Calculate the free energy of an internal loop.

The first and last bp of both left and right sequences
are not themselves parts of the loop, but are the terminal
bp on either side of it. They are needed for when there's
a single internal looping bp (where just the mismatching
free energies are used).

Note that both left and right sequences are in 5' to 3' direction.

This is adapted from the "Internal Loops" section of SantaLucia/Hicks, 2004.

Args:
    seq: The sequence we're folding (uppercase).
    i: The index of the start of structure on left side.
    i1: The index to the right of i.
    j: The index of the end of structure on right side.
    j1: The index to the left of j.
    temp: Temperature in Kelvin.
    emap: Dictionary mapping to energies for DNA/RNA (`Energies` struct).

Returns:
    Float64: The free energy associated with the internal loop.
"""
@inline function _rna_base_idx(c::AbstractChar)
    return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3
end

@inline function _rna_pair_idx(a::AbstractChar, b::AbstractChar)
    if a == 'A' && b == 'U'
        return 0
    elseif a == 'U' && b == 'A'
        return 1
    elseif a == 'C' && b == 'G'
        return 2
    elseif a == 'G' && b == 'C'
        return 3
    elseif a == 'G' && b == 'U'
        return 4
    elseif a == 'U' && b == 'G'
        return 5
    end
    throw(ArgumentError("invalid RNA base pair $(a)$(b)"))
end

@inline function _dg37_from_table(dg37::Float64, dh::Float64, temp::Float64)
    return dg37 + (dh - dg37) * (310.15 - temp) / 310.15
end

@inline function _rna_mm_other(c1::AbstractChar, c2::AbstractChar, temp::Float64)
    if c1 == 'A' && c2 == 'G'
        h, s = RNA_INTERNAL_MM_AG
    elseif c1 == 'G' && c2 == 'A'
        h, s = RNA_INTERNAL_MM_GA
    elseif c1 == 'G' && c2 == 'G'
        h, s = RNA_INTERNAL_MM_GG
    elseif c1 == 'U' && c2 == 'U'
        h, s = RNA_INTERNAL_MM_UU
    else
        return 0.0
    end
    return _d_g(h, s, temp)
end

@inline function _rna_mm_2x3(ct::AbstractChar, cb::AbstractChar, mt::AbstractChar, mb::AbstractChar, temp::Float64)
    closing_purine = ct == 'A' || ct == 'G'
    closing_pyrimidine = cb == 'C' || cb == 'U'
    rY = closing_purine && closing_pyrimidine
    yR = (ct == 'C' || ct == 'U') && (cb == 'A' || cb == 'G')
    if mt == 'G' && mb == 'G'
        h, s = RNA_INTERNAL_MM_2X3_GG
    elseif mt == 'U' && mb == 'U'
        h, s = RNA_INTERNAL_MM_2X3_UU
    elseif mt == 'A' && mb == 'G'
        if rY
            h, s = RNA_INTERNAL_MM_2X3_RY_AG
        elseif yR
            h, s = RNA_INTERNAL_MM_2X3_YR_AG
        else
            return 0.0
        end
    elseif mt == 'G' && mb == 'A'
        if rY
            h, s = RNA_INTERNAL_MM_2X3_RY_GA
        elseif yR
            h, s = RNA_INTERNAL_MM_2X3_YR_GA
        else
            return 0.0
        end
    else
        return 0.0
    end
    return _d_g(h, s, temp)
end

const _RNA_PAIR_IDX_CODE = (
    -1, -1, -1, 0,
    -1, -1, 2, -1,
    -1, 3, -1, 4,
    1, -1, 5, -1,
)
const _CODE_TO_CHAR = ('A', 'C', 'G', 'U')

@inline function _rna_pair_idx_code(a::Int, b::Int)
    v = @inbounds _RNA_PAIR_IDX_CODE[((a - 1) << 2) + b]
    v < 0 && throw(ArgumentError("invalid RNA base pair $(a),$(b)"))
    return v
end

@inline function _rna_mm_other_code(c1::Int, c2::Int, ws::FoldWorkspace)
    if c1 == 1 && c2 == 3
        return ws.mm_ag_e
    elseif c1 == 3 && c2 == 1
        return ws.mm_ga_e
    elseif c1 == 3 && c2 == 3
        return ws.mm_gg_e
    elseif c1 == 4 && c2 == 4
        return ws.mm_uu_e
    end
    return 0.0
end

@inline function _rna_mm_2x3_code(ct::Int, cb::Int, mt::Int, mb::Int, ws::FoldWorkspace)
    closing_purine = ct == 1 || ct == 3
    closing_pyrimidine = cb == 2 || cb == 4
    rY = closing_purine && closing_pyrimidine
    yR = (ct == 2 || ct == 4) && (cb == 1 || cb == 3)
    if mt == 3 && mb == 3
        return ws.mm23_gg_e
    elseif mt == 4 && mb == 4
        return ws.mm23_uu_e
    elseif mt == 1 && mb == 3
        return rY ? ws.mm23_ry_ag_e : (yR ? ws.mm23_yr_ag_e : 0.0)
    elseif mt == 3 && mb == 1
        return rY ? ws.mm23_ry_ga_e : (yR ? ws.mm23_yr_ga_e : 0.0)
    end
    return 0.0
end

@inline function _is_au_gu_code(a::Int, b::Int)
    return (a == 1 && b == 4) || (a == 4 && b == 1) ||
           (a == 3 && b == 4) || (a == 4 && b == 3)
end

function _internal_loop_rna_code(code::Vector{UInt8}, ws::FoldWorkspace, i, i1, j, j1,
                                 temp, emap, loop_left, loop_right)
    if loop_left == 1 && loop_right == 1
        p1 = _rna_pair_idx_code(Int(code[i]), Int(code[j]))
        p2 = _rna_pair_idx_code(Int(code[i1]), Int(code[j1]))
        x = Int(code[i + 1]) - 1
        y = Int(code[j - 1]) - 1
        idx = (((p1 * 6 + p2) * 4 + x) * 4 + y) + 1
        dg = @inbounds RNA_INT11_DG[idx] / 10.0
        dh = @inbounds RNA_INT11_DH[idx] / 10.0
        return _dg37_from_table(dg, dh, temp)
    elseif loop_left == 1 && loop_right == 2
        p1 = _rna_pair_idx_code(Int(code[i]), Int(code[j]))
        p2 = _rna_pair_idx_code(Int(code[i1]), Int(code[j1]))
        x = Int(code[i + 1]) - 1
        y = Int(code[j - 1]) - 1
        z = Int(code[j - 2]) - 1
        idx = ((((p1 * 6 + p2) * 4 + x) * 4 + y) * 4 + z) + 1
        dg = @inbounds RNA_INT21_DG[idx] / 10.0
        dh = @inbounds RNA_INT21_DH[idx] / 10.0
        return _dg37_from_table(dg, dh, temp)
    elseif loop_left == 2 && loop_right == 1
        # Rotate the 2x1 loop 180 degrees to match the 1x2 table layout.
        q1 = _rna_pair_idx_code(Int(code[j1]), Int(code[i1]))
        q2 = _rna_pair_idx_code(Int(code[j]), Int(code[i]))
        x = Int(code[j - 1]) - 1
        y = Int(code[i + 2]) - 1
        z = Int(code[i + 1]) - 1
        idx = ((((q1 * 6 + q2) * 4 + x) * 4 + y) * 4 + z) + 1
        dg = @inbounds RNA_INT21_DG[idx] / 10.0
        dh = @inbounds RNA_INT21_DH[idx] / 10.0
        return _dg37_from_table(dg, dh, temp)
    elseif loop_left == 2 && loop_right == 2
        p1 = _rna_pair_idx_code(Int(code[i]), Int(code[j]))
        p2 = _rna_pair_idx_code(Int(code[i1]), Int(code[j1]))
        x1 = Int(code[i + 1]) - 1
        y1 = Int(code[i + 2]) - 1
        x2 = Int(code[j - 1]) - 1
        y2 = Int(code[j - 2]) - 1
        idx = (((((p1 * 6 + p2) * 4 + x1) * 4 + y1) * 4 + x2) * 4 + y2) + 1
        dg = @inbounds RNA_INT22_DG[idx] / 10.0
        dh = @inbounds RNA_INT22_DH[idx] / 10.0
        return _dg37_from_table(dg, dh, temp)
    end

    loop_len = loop_left + loop_right
    d_g = 0.0
    if 1 <= loop_len <= 30
        d_g += ws.int_loop_e[loop_len]
    else
        d_g += _j_s(loop_len, 30, ws.int_loop_e[30], temp)
    end

    asym = abs(loop_left - loop_right)
    if asym > 0
        d_g += asym * ws.asym_e
    end

    if _is_au_gu_code(Int(code[i]), Int(code[j]))
        d_g += ws.closure_e
    end
    if _is_au_gu_code(Int(code[i1]), Int(code[j1]))
        d_g += ws.closure_e
    end

    if loop_left > 1 && loop_right > 1
        is_2x3 = (loop_left == 2 && loop_right == 3) ||
                 (loop_left == 3 && loop_right == 2)
        if is_2x3
            d_g += _rna_mm_2x3_code(Int(code[i]), Int(code[j]),
                                    Int(code[i + 1]), Int(code[j - 1]), ws)
            d_g += _rna_mm_2x3_code(Int(code[j1]), Int(code[i1]),
                                    Int(code[j1 + 1]), Int(code[i1 - 1]), ws)
        else
            d_g += _rna_mm_other_code(Int(code[i + 1]), Int(code[j - 1]), ws)
            d_g += _rna_mm_other_code(Int(code[j1 + 1]), Int(code[i1 - 1]), ws)
        end
    end
    return d_g
end

function _internal_loop_rna(seq::SeqData, i, i1, j, j1, temp, emap, loop_left, loop_right)
    return _internal_loop_rna_code(seq.code, seq.ws, i, i1, j, j1, temp, emap, loop_left, loop_right)
end

function _internal_loop_rna(seq, i, i1, j, j1, temp, emap, loop_left, loop_right)
    sd = _seqdata(seq)
    _init_ws!(sd.ws, temp, emap)
    return _internal_loop_rna_code(sd.code, sd.ws, i, i1, j, j1, temp, emap, loop_left, loop_right)
end

function _internal_loop(seq, i, i1, j, j1, temp, emap)::Float64
    # --- Calculate Loop Sizes ---
    loop_left = i1 - i - 1
    loop_right = j - j1 - 1
    loop_len = loop_left + loop_right

    # --- Validate Loop Sizes ---
    if loop_left < 1 || loop_right < 1
        throw(ErrorException("Internal loop sides must each have at least one unpaired base."))
    end

    if emap === RNA_ENERGIES
        return _internal_loop_rna(seq, i, i1, j, j1, temp, emap, loop_left, loop_right)
    end

    # --- Special Case: Single Base Mismatch (1x1 Internal Loop) ---
    if loop_left == 1 && loop_right == 1
        # single bp mismatch, sum up the two single mismatch pairs
        mm_left = _stack(seq, i, i1, j, j1, temp, emap)
        mm_right = _stack(seq, i1 - 1, i1, j1 + 1, j1, temp, emap)
        return mm_left + mm_right
    end

    # --- Initialize Energy ---
    d_g::Float64 = 0.0

    if 1 <= loop_len <= 30
        d_h, d_s = emap.INTERNAL_LOOPS[loop_len]
        d_g = _d_g(d_h, d_s, temp)
    else
        # Access the 30th element of the tuple for extrapolation
        d_h, d_s = emap.INTERNAL_LOOPS[30]
        d_g_base = _d_g(d_h, d_s, temp)
        d_g = _j_s(loop_len, 30, d_g_base, temp)
    end

    # --- Asymmetry Penalty ---
    loop_asymmetry = abs(loop_left - loop_right)
    d_g += 0.3 * loop_asymmetry # kcal/mol penalty per asymmetric base

    # --- Terminal Mismatch Penalties ---
    # Apply penalty based on the mismatching pairs on either side of the loop

    # Left side
    pair_left_mm = _pair(seq, i, i + 1, j, j - 1)
    d_h, d_s = emap.TERMINAL_MM[pair_left_mm]
    d_g += _d_g(d_h, d_s, temp)

    # Right side
    pair_right_mm = _pair(seq, i1 - 1, i1, j1 + 1, j1)
    d_h, d_s = emap.TERMINAL_MM[pair_right_mm]
    d_g += _d_g(d_h, d_s, temp)

    return d_g
end

"""
Calculate a multi-branch energy penalty using a linear formula.

From Jaeger, Turner, and Zuker, 1989.
Found to be better than logarithmic in Ward, et al. 2017.

Args:
    seq: The sequence being folded (uppercase).
    i: The left starting index.
    k: The mid-point in the search.
    j: The right ending index.
    temp: Folding temp in Kelvin.
    v_cache: Cache of energies where V(i,j) bond. Stores `Structure`.
    w_cache: Cache of min energy of substructures between W(i,j). Stores `Structure`.
    emap: Map to DNA/RNA energies (`Energies` struct).
    helix: Whether this multibranch is enclosed by a helix (V(i,j) forms a base pair).

Returns:
    Structure: A multi-branch structure.
"""
function _add_branch!(branches, s::Structure, seq, temp, v_cache, w_cache, emap)
    if !isfinite(s.e) || isempty(s.ij)
        return
    end
    if length(s.ij) == 1
        push!(branches, s.ij[1])
        return
    end
    for (i1, j1) in s.ij
        sub_struct = w_cache[i1][j1]
        if sub_struct === STRUCT_DEFAULT
            sub_struct = _w!(seq, i1, j1, temp, v_cache, w_cache, emap)
        end
        _add_branch!(branches, sub_struct, seq, temp, v_cache, w_cache, emap)
    end
    return
end

function _multi_branch_from!(branches::Vector{Tuple{Int,Int}}, left::Structure, right::Structure,
                             seq::SeqData, i, j, temp, v_cache, w_cache, emap, helix)::Tuple{Float64,Int}
    empty!(branches)
    if !isfinite(left.e) || !isfinite(right.e)
        return (Inf, 0)
    end

    if length(left.ij) == 1
        push!(branches, left.ij[1])
    else
        _add_branch!(branches, left, seq, temp, v_cache, w_cache, emap)
    end
    if length(right.ij) == 1
        push!(branches, right.ij[1])
    else
        _add_branch!(branches, right, seq, temp, v_cache, w_cache, emap)
    end

    if length(branches) < 2
        return (Inf, 0)
    end

    if helix
        push!(branches, (i, j))
    end

    branches_count = length(branches)
    unpaired = 0
    asym_sum = 0
    e_sum = 0.0

    loop_count = helix ? branches_count : branches_count - 1
    @inbounds for index in 1:loop_count
        i2, j2 = branches[index]
        prev_idx = index == 1 ? branches_count : index - 1
        next_idx = index == branches_count ? 1 : index + 1
        j1 = branches[prev_idx][2]
        i3, j3 = branches[next_idx]

        unpaired_left = 0
        unpaired_right = 0
        de = 0.0
        is_enclosing = helix && (index == branches_count)
        next_is_enclosing = helix && (index == branches_count - 1)

        if next_is_enclosing
            unpaired_left = i2 - j1 - 1
            unpaired_right = j3 - j2 - 1

            if unpaired_left != 0 && unpaired_right != 0
                de = _stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap)
            elseif unpaired_right != 0
                de = _stack(seq, -1, i2, j2 + 1, j2, temp, emap)
                if unpaired_right == 1
                    de = min(_stack(seq, i3, -1, j3, j3 - 1, temp, emap), de)
                end
            end
        elseif is_enclosing
            unpaired_left = j2 - j1 - 1
            unpaired_right = i3 - i2 - 1

            if unpaired_left != 0 && unpaired_right != 0
                de = _stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap)
            elseif unpaired_right != 0
                de = _stack(seq, i2, i2 + 1, j2, -1, temp, emap)
                if unpaired_right == 1
                    de = min(_stack(seq, i3 - 1, i3, -1, j3, temp, emap), de)
                end
            end
        else
            unpaired_left = i2 - j1 - 1
            unpaired_right = i3 - j2 - 1

            if unpaired_left != 0 && unpaired_right != 0
                de = _stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap)
            elseif unpaired_right != 0
                de = _stack(seq, -1, i2, j2 + 1, j2, temp, emap)
                if unpaired_right == 1
                    de = min(_stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap), de)
                end
            end
        end

        e_sum += de
        unpaired += unpaired_right
        asym_sum += abs(unpaired_left - unpaired_right)

        if !is_enclosing
            bs = w_cache[i2][j2]
            if bs === STRUCT_DEFAULT
                bs = _w!(seq, i2, j2, temp, v_cache, w_cache, emap)
            end
            e_sum += bs.e
        end
    end
    if !helix
        @inbounds i2, j2 = branches[branches_count]
        if !((i2 == i) && (j2 == j))
            bs = w_cache[i2][j2]
            if bs === STRUCT_DEFAULT
                bs = _w!(seq, i2, j2, temp, v_cache, w_cache, emap)
            end
            e_sum += bs.e
        end
    end

    if emap === RNA_ENERGIES
        avg_asym = min(2.0, asym_sum / branches_count)
        e_multibranch = seq.ws.mb_a + avg_asym * seq.ws.mb_b + branches_count * seq.ws.mb_c
        if branches_count == 3 && unpaired < 2
            e_multibranch += seq.ws.mb_strain
        end
    else
        a, b, c, d = emap.MULTIBRANCH
        e_multibranch = unpaired == 0 ? a + d : a + b * length(branches) + c * unpaired
    end
    e = e_multibranch + e_sum

    if helix
        pop!(branches)
    end

    return (e, unpaired)
end

function _multi_branch_raw!(branches::Vector{Tuple{Int,Int}}, seq::SeqData, i, k, j,
                             temp, v_cache, w_cache, emap, helix)::Tuple{Float64,Int}
    left = helix ?
        _w!(seq, i + 1, k, temp, v_cache, w_cache, emap) :
        _w!(seq, i, k, temp, v_cache, w_cache, emap)
    right = helix ?
        _w!(seq, k + 1, j - 1, temp, v_cache, w_cache, emap) :
        _w!(seq, k + 1, j, temp, v_cache, w_cache, emap)
    return _multi_branch_from!(branches, left, right, seq, i, j, temp,
                               v_cache, w_cache, emap, helix)
end

function _multi_branch(seq, i, k, j, temp, v_cache, w_cache, emap, helix=false)::Structure
    branches = Tuple{Int,Int}[]
    e, unpaired = _multi_branch_raw!(branches, seq, i, k, j, temp, v_cache, w_cache, emap, helix)
    isfinite(e) || return STRUCT_NULL
    branches_count = length(branches) + (helix ? 1 : 0)
    return Structure(
        e,
        "BIFURCATION:" * string(unpaired) * "n/" * string(branches_count) * "h",
        branches,
    )
end

"""
Traceback thru the V(i,j) and W(i,j) caches to find the structure.

For each step, get to the lowest energy W(i,j) within that block.
Store the structure in W(i,j).
Inc i and j.
If the next structure is viable according to V(i,j), store as well.
Repeat.

Args:
    i: The leftmost index to start searching in.
    j: The rightmost index to start searching in.
    v_cache: Cache of energies where i and j bond. Stores `Structure`.
    w_cache: Cache of energies/sub-structures between or with i and j. Stores `Structure`.

Returns:
    Vector{Structure}: A list of Structs in the final secondary structure.
"""
function _traceback( i, j, v_cache, w_cache)::Vector{Structure}
    s_w = w_cache[i][j]
    if !occursin("HAIRPIN", s_w.desc)
        while w_cache[i + 1][j] == s_w
            i += 1
        end
        while w_cache[i][j - 1] == s_w
            j -= 1
        end
    end

    structs::Vector{Structure} = Structure[]
    while true
        s_v = v_cache[i][j]

        # --- Handle Multibranch Structures ---
        if length(s_w.ij) > 1
            s_v = s_w
        end

        push!(structs, with_ij(s_v, [(i, j)]))

        # --- Case 1: Multibranch ---
        if length(s_v.ij) > 1
            e_sum = 0.0
            structs = _trackback_energy(structs)
            branches = Structure[]
            for (i1, j1) in s_v.ij
                tb = _traceback(i1, j1, v_cache, w_cache)
                if !isempty(tb) && !isempty(tb[1].ij)
                    i2, j2 = tb[1].ij[1]
                    e_sum += w_cache[i2][j2].e
                    append!(branches, tb)
                end
            end
            last_struct = last(structs)
            corrected_energy = round(last_struct.e - e_sum, digits=1)
            structs[end] = Structure(corrected_energy, last_struct.desc, collect(last_struct.ij))
            return vcat(structs, branches)
        end

        # --- Case 2: Single Structure (Stack, Bulge, etc.) ---
        if length(s_v.ij) == 1
            i, j = only(s_v.ij)
            continue
        end

        # --- Case 3: Hairpin (End of Structure) ---
        return _trackback_energy(structs)
    end
end

"""
Add energy to each structure, based on how it's W(i,j) differs from the one after.

Args:
    structs: The structures for whom energy is being calculated.

Returns:
    Vector{Structure}: Structures in the folded DNA with energy.
"""
function _trackback_energy(structs)::Vector{Structure}
    n = length(structs)
    structs_e = Vector{Structure}(undef, n)

    @inbounds for (i, str) in enumerate(structs)
        e_next = i == n ? 0.0 : structs[i+1].e
        e_corrected = round(str.e - e_next, digits=1)
        corrected_struct = Structure(e_corrected, str.desc, copy(str.ij))
        structs_e[i] = corrected_struct
    end

    return structs_e
end