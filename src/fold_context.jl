# Folding context: workspace, sequence metadata and energy helpers.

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
const _JS_COEF = 1.9872e-3  # kcal/mol·K (gas constant)
const _LOG_RATIO_30 = [log(i / 30.0) for i in 0:4096]

@inline function _j_s(query_len, known_len, d_g_x, temp_K, coef::Float64=2.44)::Float64
    c = coef * _JS_COEF
    if known_len == 30 && query_len <= 4096
        return d_g_x + c * temp_K * _LOG_RATIO_30[query_len + 1]
    end
    return d_g_x + c * temp_K * log(query_len / known_len)
end
