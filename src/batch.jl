# Batch API: reusable workspaces and mutating batch functions.

abstract type AbstractBatchWorkspace end

"""
    TmWorkspace(; conditions = :pcr, kwargs...)
    TmWorkspace(conditions; kwargs...)

Reusable workspace for [`tm_batch`](@ref) and [`batch!`](@ref) melting-temperature
calculations. It stores the validated [`MeltingConditions`](@ref) built once from
`conditions` and optional override `kwargs...`; the workspace is not
thread-safe for concurrent external calls.
"""
struct TmWorkspace <: AbstractBatchWorkspace
    conditions::MeltingConditions

    function TmWorkspace(conditions::MeltingConditions)
        return new(conditions)
    end
end

function _tm_workspace_conditions(conditions, kwargs)
    base = MeltingConditions(conditions)
    return isempty(kwargs) ? base : MeltingConditions(base; kwargs...)
end

TmWorkspace(conditions; kwargs...) = TmWorkspace(_tm_workspace_conditions(conditions, kwargs))
TmWorkspace(; conditions = :pcr, kwargs...) = TmWorkspace(_tm_workspace_conditions(conditions, kwargs))

"""
    FoldWorkspace(; temp = 37.0, molecule = :auto)
    FoldWorkspace(temp, molecule = :auto)

Reusable workspace for [`dg_batch`](@ref), [`fold_batch`](@ref) and [`batch!`](@ref)
folding calculations. It caches `FoldThermoContext` LUTs per molecule type
(lazily for `molecule = :auto`) and a reusable `FoldScratch` buffer pool.
`temp` is in °C and `molecule` accepts `:auto`, `:dna`, `:rna` (or strings).
The workspace is not thread-safe for concurrent external calls.
"""
mutable struct FoldWorkspace <: AbstractBatchWorkspace
    temp::Float64
    molecule::Symbol
    ctx_rna::Union{Nothing, FoldThermoContext}
    ctx_dna::Union{Nothing, FoldThermoContext}
    scratch::FoldScratch
end

function FoldWorkspace(; temp::Real = 37.0, molecule = :auto)
    t = Float64(temp)
    if !(-50 ≤ t ≤ 150)
        throw(ArgumentError("Temperature in °C is outside reasonable [-50, 150] range"))
    end
    return FoldWorkspace(t, _normalize_molecule(molecule), nothing, nothing, FoldScratch(0))
end

FoldWorkspace(temp::Real, molecule = :auto) = FoldWorkspace(; temp = temp, molecule = molecule)

function _resolve_ntasks(ntasks)
    if ntasks isa Integer
        n = Int(ntasks)
        n >= 1 || throw(ArgumentError("ntasks must be >= 1, got $n"))
        n <= Threads.nthreads() ||
            throw(ArgumentError("ntasks=$n exceeds Threads.nthreads()=$(Threads.nthreads()); start Julia with --threads=N"))
        return n
    elseif ntasks isa Symbol || ntasks isa AbstractString
        s = ntasks isa Symbol ? ntasks : Symbol(ntasks)
        s === :half && return max(1, Threads.nthreads() ÷ 2)
        s === :all && return Threads.nthreads()
        throw(ArgumentError("ntasks must be an integer >= 1, :half or :all, got $ntasks"))
    end
    throw(ArgumentError("ntasks must be an integer >= 1, :half or :all, got $ntasks"))
end

function _get_context!(ws::FoldWorkspace, is_dna::Bool)
    if is_dna
        if ws.ctx_dna === nothing
            ws.ctx_dna = _thermo_context(ws.temp + 273.15, DNA_ENERGIES)
        end
        return ws.ctx_dna::FoldThermoContext
    else
        if ws.ctx_rna === nothing
            ws.ctx_rna = _thermo_context(ws.temp + 273.15, RNA_ENERGIES)
        end
        return ws.ctx_rna::FoldThermoContext
    end
end

function _fold_workspace_caches!(seq::AbstractString, ws::FoldWorkspace)
    is_dna = ws.molecule === :dna ? true : ws.molecule === :rna ? false : nothing
    seq_norm, n, _, detected = _parse_input(seq, is_dna = is_dna)
    ctx = _get_context!(ws, detected::Bool)
    ws.scratch.depth = 0
    sd = _seqdata(seq_norm, ctx, ws.scratch)
    v_cache = [fill(STRUCT_DEFAULT, n) for _ in 1:n]
    w_cache = [fill(STRUCT_DEFAULT, n) for _ in 1:n]
    _fill_caches!(sd, n, ws.temp + 273.15, v_cache, w_cache, ctx.emap)
    return v_cache, w_cache, n
end

function _batch_out_length(out, n)
    length(out) == n ||
        throw(DimensionMismatch("output has length $(length(out)), expected $n"))
    return nothing
end

"""
    batch!(out, ws::TmWorkspace, seqs; ntasks = 1) -> out
    batch!(out, ws::TmWorkspace, seq1s, seq2s; ntasks = 1) -> out
    batch!(out, ws::FoldWorkspace, seqs; ntasks = 1) -> out
    batch!(out, ws::FoldWorkspace, seqs; ntasks = 1) -> out

Mutating batch entry point. `out` has the same length as `seqs` (or `seq1s`);
for `TmWorkspace` it is an `AbstractVector{<:Real}`, for `FoldWorkspace` a
numeric `out` computes `dg_batch` values while an
`AbstractVector{<:AbstractVector{FoldElement}}` computes `fold_batch` results.
`ntasks` defaults to 1; integer values must not exceed `Threads.nthreads()`,
and `:half`/`:all` (or strings) select available workers.
"""
function batch!(out::AbstractVector{<:Real}, ws::TmWorkspace,
                seqs::AbstractVector{<:AbstractString}; ntasks = 1)
    _resolve_ntasks(ntasks)
    n = length(seqs)
    _batch_out_length(out, n)
    @inbounds for i in 1:n
        s = seqs[i]::AbstractString
        comp = complement(s)::String
        out[i] = _tm_with_conditions(s, comp, ws.conditions)
    end
    return out
end

function batch!(out::AbstractVector{<:Real}, ws::TmWorkspace,
                seq1s::AbstractVector{<:AbstractString},
                seq2s::AbstractVector{<:AbstractString}; ntasks = 1)
    _resolve_ntasks(ntasks)
    length(seq1s) == length(seq2s) ||
        throw(DimensionMismatch("seq1s has length $(length(seq1s)), seq2s has length $(length(seq2s))"))
    n = length(seq1s)
    _batch_out_length(out, n)
    @inbounds for i in 1:n
        s1 = seq1s[i]::AbstractString
        s2 = seq2s[i]::AbstractString
        out[i] = _tm_with_conditions(s1, s2, ws.conditions)
    end
    return out
end

function batch!(out::AbstractVector{<:Real}, ws::FoldWorkspace,
                seqs::AbstractVector{<:AbstractString}; ntasks = 1)
    _resolve_ntasks(ntasks)
    n = length(seqs)
    _batch_out_length(out, n)
    @inbounds for i in 1:n
        s = seqs[i]::AbstractString
        v_cache, w_cache, len = _fold_workspace_caches!(s, ws)
        structs = _traceback(1, len, v_cache, w_cache)
        out[i] = round(sum(el -> el.energy, structs), digits = 2)
    end
    return out
end

function batch!(out::AbstractVector{<:AbstractVector{FoldElement}}, ws::FoldWorkspace,
                seqs::AbstractVector{<:AbstractString}; ntasks = 1)
    _resolve_ntasks(ntasks)
    n = length(seqs)
    _batch_out_length(out, n)
    @inbounds for i in 1:n
        s = seqs[i]::AbstractString
        v_cache, w_cache, len = _fold_workspace_caches!(s, ws)
        out[i] = _traceback(1, len, v_cache, w_cache)
    end
    return out
end

"""
    tm_batch(seqs; conditions = :pcr, ntasks = 1, kwargs...) -> Vector{Float64}
    tm_batch(seq1s, seq2s; conditions = :pcr, ntasks = 1, kwargs...) -> Vector{Float64}

Compute `tm` for each sequence (or pairwise for equal-length `seq1s`/`seq2s`)
using one temporary [`TmWorkspace`](@ref). Results preserve input order.
"""
function tm_batch(seqs::AbstractVector{<:AbstractString};
                  conditions = :pcr, ntasks = 1, kwargs...)
    ws = TmWorkspace(; conditions = conditions, kwargs...)
    out = Vector{Float64}(undef, length(seqs))
    return batch!(out, ws, seqs; ntasks = ntasks)
end

function tm_batch(seq1s::AbstractVector{<:AbstractString},
                  seq2s::AbstractVector{<:AbstractString};
                  conditions = :pcr, ntasks = 1, kwargs...)
    ws = TmWorkspace(; conditions = conditions, kwargs...)
    out = Vector{Float64}(undef, length(seq1s))
    return batch!(out, ws, seq1s, seq2s; ntasks = ntasks)
end

"""
    dg_batch(seqs; temp = 37.0, molecule = :auto, ntasks = 1) -> Vector{Float64}

Compute `dg` for each sequence using one temporary [`FoldWorkspace`](@ref).
Results preserve input order.
"""
function dg_batch(seqs::AbstractVector{<:AbstractString};
                  temp::Real = 37.0, molecule = :auto, ntasks = 1)
    ws = FoldWorkspace(; temp = temp, molecule = molecule)
    out = Vector{Float64}(undef, length(seqs))
    return batch!(out, ws, seqs; ntasks = ntasks)
end

"""
    fold_batch(seqs; temp = 37.0, molecule = :auto, ntasks = 1) -> Vector{Vector{FoldElement}}

Compute `fold` for each sequence using one temporary [`FoldWorkspace`](@ref).
Results preserve input order.
"""
function fold_batch(seqs::AbstractVector{<:AbstractString};
                    temp::Real = 37.0, molecule = :auto, ntasks = 1)
    ws = FoldWorkspace(; temp = temp, molecule = molecule)
    out = Vector{Vector{FoldElement}}(undef, length(seqs))
    return batch!(out, ws, seqs; ntasks = ntasks)
end
