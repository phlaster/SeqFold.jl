
struct FoldThermoContext
    temp::Float64
    emap::Energies
    mb_a::Float64
    mb_b::Float64
    mb_c::Float64
    mb_strain::Float64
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
    salt_dg_step::Float64
    conditions::Union{Nothing, FoldingConditions}
end

mutable struct FoldScratch
    depth::Int
    bufs::Vector{Vector{Tuple{Int,Int}}}
    v_cache::Union{Nothing, DPCache}
    w_cache::Union{Nothing, DPCache}
end

FoldScratch(n::Int) = FoldScratch(0, [Tuple{Int,Int}[]], nothing, nothing)

function _scratch_caches!(scratch::FoldScratch, n::Int)
    vc = scratch.v_cache
    wc = scratch.w_cache
    if vc === nothing || wc === nothing || vc.n != n
        vc, wc = _new_caches(n)
        scratch.v_cache = vc
        scratch.w_cache = wc
        return vc, wc
    end
    fill!(vc.cells, STRUCT_DEFAULT)
    fill!(wc.cells, STRUCT_DEFAULT)
    empty!(vc.store.branches)
    return vc, wc
end

function _fill_energy_lut!(dest::Vector{Float64}, lut::BpLookup, temp::Float64)
    @inbounds for i in eachindex(dest)
        h = lut.dh[i]
        dest[i] = isnan(h) ? NaN : (h - temp * lut.ds[i] / 1000.0)
    end
    return dest
end

const _THERMO_CONTEXT_LOCK = ReentrantLock()
const _ThermoContextKey = Tuple{Bool, Float64, Float64, Union{Nothing, NTuple{5, Float64}}}
const _THERMO_CONTEXT_CACHE = Dict{_ThermoContextKey, FoldThermoContext}()
const _THERMO_CONTEXT_CAP = 32

# Tan & Chen (2008), Biophys. J. 95:738-752, DOI 10.1529/biophysj.108.131524.
# Empirical loop free-energy formulas (Eqs. 7-15) are parameterized at 37 °C,
# with [Na+] and [Mg2+] in M and x/d on the paper's discrete virtual-bond
# coordinate; k_B T therefore uses T = 310.15 K here.
const _TC2008_D = 6.4
const _TC2008_HAIRPIN_X = 17.0
const _TC2008_KBT = 1.9872e-3 * 310.15

function _tc2008_loop_g_na(N::Int, x::Float64, na_M::Float64)::Float64
    ln_na = log(na_M)
    y = N - x / _TC2008_D + 1.0
    a = (0.02 * N - 0.026) * ln_na + 0.54 * N + 0.78
    b = (-0.01 / (N + 1) + 0.006) * ln_na - 7.0 / (N + 1)^2 - 0.01
    c = 0.07 * ln_na + 1.8
    d = 0.21 * ln_na + 1.5
    log_zloop = a * log(y) + b * y^2 - b
    log_zcoil = c * N - d
    return -_TC2008_KBT * (log_zloop - log_zcoil)
end

function _tc2008_loop_g_mg(N::Int, x::Float64, mg_M::Float64)::Float64
    ln_mg = log(mg_M)
    y = N - x / _TC2008_D + 1.0
    a = (-1.0 / (N + 1) + 0.32) * ln_mg + 0.7 * N + 0.43
    b = 0.0002 * (N + 1) * ln_mg - 5.9 / (N + 1)^2 - 0.003
    c = 0.067 * ln_mg + 2.2
    d = 0.163 * ln_mg + 2.53
    log_zloop = a * log(y) + b * y^2 - b
    log_zcoil = c * N - d
    return -_TC2008_KBT * (log_zloop - log_zcoil)
end

function _tc2008_loop_g(N::Int, x::Float64, na_M::Float64, mg_M::Float64)::Float64
    if mg_M <= 0.0
        return na_M > 0.0 ? _tc2008_loop_g_na(N, x, na_M) : 0.0
    elseif na_M <= 0.0
        return _tc2008_loop_g_mg(N, x, mg_M)
    end
    g_na = _tc2008_loop_g_na(N, x, na_M)
    g_mg = _tc2008_loop_g_mg(N, x, mg_M)
    x1 = na_M / (na_M + (7.2 - 20.0 / N) * (40.0 - log(na_M)) * mg_M)
    return x1 * g_na + (1.0 - x1) * g_mg
end

function _hairpin_ion_correction(
    conditions::Union{Nothing, FoldingConditions},
    hairpin_len::Int,
)::Float64
    conditions === nothing && return 0.0
    # Tan & Chen (2008) Eq. 15: N is the chain length (loop size N-2); the
    # hairpin end-to-end distance is x ≈ 17 Å. The correction is the difference
    # from the 1 M Na+ reference state already embedded in NN loop parameters.
    # The published validation/figures cover loop sizes up to 18 (N ≤ 20); do
    # not extrapolate the empirical fit beyond that range without new data.
    N = hairpin_len + 2
    N <= 20 || return 0.0
    na_M = _monovalent_mM(conditions) * 1e-3
    mg_M = _free_mg_M(conditions)
    return _tc2008_loop_g(N, _TC2008_HAIRPIN_X, na_M, mg_M) -
           _tc2008_loop_g(N, _TC2008_HAIRPIN_X, 1.0, 0.0)
end

function _build_thermo_context(temp::Float64, emap::Energies=RNA_ENERGIES,
                                salt_mM::Union{Nothing, Float64}=nothing,
                                conditions::Union{Nothing, FoldingConditions}=nothing)
    mb_a = _d_g(RNA_MULTIBRANCH_A[1], RNA_MULTIBRANCH_A[2], temp)
    mb_b = _d_g(RNA_MULTIBRANCH_B[1], RNA_MULTIBRANCH_B[2], temp)
    mb_c = _d_g(RNA_MULTIBRANCH_C[1], RNA_MULTIBRANCH_C[2], temp)
    mb_strain = _d_g(RNA_MULTIBRANCH_STRAIN[1], RNA_MULTIBRANCH_STRAIN[2], temp)
    nn_e = fill(NaN, 625)
    tmm_e = fill(NaN, 625)
    imm_e = fill(NaN, 625)
    de_e = fill(NaN, 625)
    int_loop_e = zeros(30)
    bulge_loop_e = zeros(30)
    hairpin_loop_e = zeros(30)
    asym_e = 0.0
    closure_e = 0.0
    mm_ag_e = 0.0
    mm_ga_e = 0.0
    mm_gg_e = 0.0
    mm_uu_e = 0.0
    mm23_ry_ag_e = 0.0
    mm23_yr_ag_e = 0.0
    mm23_ry_ga_e = 0.0
    mm23_yr_ga_e = 0.0
    mm23_gg_e = 0.0
    mm23_uu_e = 0.0
    if emap === RNA_ENERGIES
        _fill_energy_lut!(nn_e, RNA_NN_LUT, temp)
        _fill_energy_lut!(tmm_e, RNA_TMM_LUT, temp)
        _fill_energy_lut!(imm_e, RNA_IMM_LUT, temp)
        _fill_energy_lut!(de_e, RNA_DE_LUT, temp)
        asym_e = _d_g(RNA_INTERNAL_ASYMMETRY[1], RNA_INTERNAL_ASYMMETRY[2], temp)
        closure_e = _d_g(RNA_INTERNAL_AU_GU_CLOSURE[1], RNA_INTERNAL_AU_GU_CLOSURE[2], temp)
        mm_ag_e = _d_g(RNA_INTERNAL_MM_AG[1], RNA_INTERNAL_MM_AG[2], temp)
        mm_ga_e = _d_g(RNA_INTERNAL_MM_GA[1], RNA_INTERNAL_MM_GA[2], temp)
        mm_gg_e = _d_g(RNA_INTERNAL_MM_GG[1], RNA_INTERNAL_MM_GG[2], temp)
        mm_uu_e = _d_g(RNA_INTERNAL_MM_UU[1], RNA_INTERNAL_MM_UU[2], temp)
        mm23_ry_ag_e = _d_g(RNA_INTERNAL_MM_2X3_RY_AG[1], RNA_INTERNAL_MM_2X3_RY_AG[2], temp)
        mm23_yr_ag_e = _d_g(RNA_INTERNAL_MM_2X3_YR_AG[1], RNA_INTERNAL_MM_2X3_YR_AG[2], temp)
        mm23_ry_ga_e = _d_g(RNA_INTERNAL_MM_2X3_RY_GA[1], RNA_INTERNAL_MM_2X3_RY_GA[2], temp)
        mm23_yr_ga_e = _d_g(RNA_INTERNAL_MM_2X3_YR_GA[1], RNA_INTERNAL_MM_2X3_YR_GA[2], temp)
        mm23_gg_e = _d_g(RNA_INTERNAL_MM_2X3_GG[1], RNA_INTERNAL_MM_2X3_GG[2], temp)
        mm23_uu_e = _d_g(RNA_INTERNAL_MM_2X3_UU[1], RNA_INTERNAL_MM_2X3_UU[2], temp)
    elseif emap === DNA_ENERGIES
        _fill_energy_lut!(nn_e, DNA_NN_LUT, temp)
        _fill_energy_lut!(tmm_e, DNA_TMM_LUT, temp)
        _fill_energy_lut!(imm_e, DNA_IMM_LUT, temp)
        _fill_energy_lut!(de_e, DNA_DE_LUT, temp)
    end
    @inbounds for k in 1:30
        d_h, d_s = emap.INTERNAL_LOOPS[k]
        int_loop_e[k] = _d_g(d_h, d_s, temp)
        d_h, d_s = emap.BULGE_LOOPS[k]
        bulge_loop_e[k] = _d_g(d_h, d_s, temp)
        d_h, d_s = emap.HAIRPIN_LOOPS[k]
        hairpin_loop_e[k] = _d_g(d_h, d_s, temp)
    end
    salt_dg_step = 0.0
    if salt_mM !== nothing
        mon = salt_mM / 1000.0
        salt_dg_step = -temp * 0.368 * log(mon) / 1000.0
        salt_dg_step == 0.0 && (salt_dg_step = 0.0)
    elseif conditions !== nothing && emap === DNA_ENERGIES
        # Keep the existing SantaLucia monovalent stack correction when the
        # folding conditions provide a monovalent concentration in the validated
        # 50-1100 mM range. Mg-only (or low-monovalent) conditions do not use
        # the unsupported monovalent stack extrapolation.
        mon_mM = _monovalent_mM(conditions)
        if 50.0 <= mon_mM <= 1100.0
            mon = mon_mM / 1000.0
            salt_dg_step = -temp * 0.368 * log(mon) / 1000.0
            salt_dg_step == 0.0 && (salt_dg_step = 0.0)
        end
    end
    return FoldThermoContext(temp, emap, mb_a, mb_b, mb_c, mb_strain,
                             nn_e, tmm_e, imm_e, de_e,
                             int_loop_e, bulge_loop_e, hairpin_loop_e,
                             asym_e, closure_e, mm_ag_e, mm_ga_e, mm_gg_e, mm_uu_e,
                             mm23_ry_ag_e, mm23_yr_ag_e, mm23_ry_ga_e,
                             mm23_yr_ga_e, mm23_gg_e, mm23_uu_e, salt_dg_step,
                             conditions)
end

function _thermo_context(temp::Float64, emap::Energies=RNA_ENERGIES;
                         salt=nothing, conditions::Union{Nothing, FoldingConditions}=nothing)
    salt_mM = salt === nothing ? nothing : Float64(salt)
    if emap !== DNA_ENERGIES && emap !== RNA_ENERGIES
        return _build_thermo_context(temp, emap, salt_mM, conditions)
    end
    cond_key = conditions === nothing ? nothing :
               (conditions.Na, conditions.K, conditions.Tris, conditions.Mg, conditions.dNTPs)
    key = (emap === DNA_ENERGIES, temp,
           salt_mM === nothing ? 0.0 : salt_mM, cond_key)
    lock(_THERMO_CONTEXT_LOCK)
    try
        ctx = get(_THERMO_CONTEXT_CACHE, key, nothing)
        ctx !== nothing && return ctx
        ctx = _build_thermo_context(temp, emap, salt_mM, conditions)
        if length(_THERMO_CONTEXT_CACHE) >= _THERMO_CONTEXT_CAP
            empty!(_THERMO_CONTEXT_CACHE)
        end
        _THERMO_CONTEXT_CACHE[key] = ctx
        return ctx
    finally
        unlock(_THERMO_CONTEXT_LOCK)
    end
end

struct SeqData
    s::String
    code::Vector{UInt8}
    pos::NTuple{4,Vector{Int}}
    inner_pos::Vector{Int}
    ctx::FoldThermoContext
    scratch::FoldScratch
end

@inline function _acquire_branch_buf!(scratch::FoldScratch)
    d = scratch.depth + 1
    scratch.depth = d
    if d > length(scratch.bufs)
        push!(scratch.bufs, Tuple{Int,Int}[])
    end
    buf = scratch.bufs[d]
    empty!(buf)
    return buf
end

@inline function _release_branch_buf!(scratch::FoldScratch)
    scratch.depth -= 1
    return nothing
end

Base.length(sd::SeqData) = length(sd.s)
Base.getindex(sd::SeqData, i::Int) = sd.s[i]
_seqstring(seq::SeqData) = seq.s
_seqstring(seq::AbstractString) = String(seq)

function _seqdata(seq::AbstractString, ctx::FoldThermoContext, scratch::FoldScratch)
    st = String(seq)
    n = length(st)
    code = Vector{UInt8}(undef, n)
    pos = (Int[], Int[], Int[], Int[])
    for (i, c) in enumerate(st)
        b = _base4(c)
        code[i] = b
        push!(pos[b], i)
    end
    # Pre-filter internal-loop partner positions once per sequence:
    # `_v_core!` skips pairs that are isolated on both sides (1600 penalty) and
    # pairs whose inner stack is present in the NN table.  Both conditions
    # depend only on the inner pair, so filtering here avoids repeating them
    # for every enclosing (i, j).  The first n+1 entries of `inner_pos` hold
    # absolute slice start offsets; filtered positions follow them.
    inner_pos = Vector{Int}(undef, n + 1)
    nn_lut = ctx.emap === RNA_ENERGIES ? RNA_NN_LUT : DNA_NN_LUT
    @inbounds for i in 1:n
        inner_pos[i] = length(inner_pos) + 1
        if 1 < i < n
            target = pos[Int(_comp_code(code[i]))]
            start = searchsortedfirst(target, i + 4)
            bi = Int(code[i])
            bim1 = Int(code[i - 1])
            for kk in start:length(target)
                j1 = target[kk]
                j1 <= n - 1 || break
                outer_comp = _comp_code(Int(code[i - 1])) == Int(code[j1 + 1])
                inner_comp = _comp_code(Int(code[i + 1])) == Int(code[j1 - 1])
                (outer_comp || inner_comp) || continue
                pair_right_idx = _bp_index(bim1, bi, Int(code[j1 + 1]), Int(code[j1]))
                isnan(nn_lut.dh[pair_right_idx]) || continue
                push!(inner_pos, j1)
            end
        end
    end
    inner_pos[n + 1] = length(inner_pos) + 1
    return SeqData(st, code, pos, inner_pos, ctx, scratch)
end

function _seqdata(seq::AbstractString, ctx::FoldThermoContext)
    return _seqdata(seq, ctx, FoldScratch(length(seq)))
end

function _seqdata(seq::AbstractString)
    return _seqdata(seq, _thermo_context(310.15, RNA_ENERGIES))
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

@noinline function _missing_terminal_mm_error(seq, i, i1, j, j1)
    throw(KeyError(_pair(seq, i, i1, j, j1)))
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
        if get_energy(s) < get_energy(str)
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
