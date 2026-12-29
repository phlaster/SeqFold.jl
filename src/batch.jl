
"""
    AbstractBatchWorkspace

Public marker supertype for the built-in reusable batch workspaces
([`TmWorkspace`](@ref) and [`FoldWorkspace`](@ref)). This is not a user
extension interface: [`batch!`](@ref) dispatches only on the built-in workspace
types, and custom subtypes are not supported.
"""
abstract type AbstractBatchWorkspace end

"""
    TmWorkspace(; conditions = :pcr, overhangs = false, kwargs...)
    TmWorkspace(conditions; overhangs = false, kwargs...)

Reusable workspace for [`tm_batch`](@ref) and [`batch!`](@ref) melting-temperature
calculations. It stores the validated [`MeltingConditions`](@ref), the
conditions-dependent salt/concentration cache built once from `conditions` and
optional override `kwargs...`, and whether paired calls use terminal dangling-end
parameters (`overhangs = true`, see [`tm`](@ref)). The workspace is not
thread-safe for concurrent external calls.

# Throws
- `ArgumentError`, `DomainError`, `MethodError` for invalid conditions/preset/
  overrides, as documented for [`MeltingConditions`](@ref) and [`tm`](@ref).
"""
struct TmWorkspace <: AbstractBatchWorkspace
    conditions::MeltingConditions
    _cache::TmConditionsCache
    overhangs::Bool

    function TmWorkspace(conditions::MeltingConditions, overhangs::Bool = false)
        return new(conditions, _prepare_tm_conditions(conditions), overhangs)
    end
end

function _tm_workspace_conditions(conditions, kwargs)
    base = MeltingConditions(conditions)
    return isempty(kwargs) ? base : MeltingConditions(base; kwargs...)
end

TmWorkspace(conditions; overhangs::Bool = false, kwargs...) =
    TmWorkspace(_tm_workspace_conditions(conditions, kwargs), overhangs)
TmWorkspace(; conditions = :pcr, overhangs::Bool = false, kwargs...) =
    TmWorkspace(_tm_workspace_conditions(conditions, kwargs), overhangs)

@inline _tm_conditions_cache(ws::TmWorkspace) = getfield(ws, :_cache)

mutable struct FoldWorkspaceState
    _ctx_rna::Union{Nothing, FoldThermoContext}
    _ctx_dna::Union{Nothing, FoldThermoContext}
    _scratches::Vector{FoldScratch}
end

"""
    FoldWorkspace(; temp = 37.0, molecule = :auto, salt = nothing, conditions = nothing)
    FoldWorkspace(temp, molecule = :auto, salt = nothing, conditions = nothing)

Reusable workspace for [`dg_batch`](@ref), [`fold_batch`](@ref) and [`batch!`](@ref)
folding calculations. It caches `FoldThermoContext` LUTs per molecule type
(lazily for `molecule = :auto`) and a reusable `FoldScratch` buffer pool.
`temp` is in °C and `molecule` accepts `:auto`, `:dna`, `:rna` (or strings).
`salt` is the same opt-in DNA monovalent salt concentration in mM accepted by
[`fold`](@ref)/[`dg`](@ref) (`50`–`1100`, or `nothing` for the 1 M NaCl
reference); explicit salt with `molecule = :rna` throws `ArgumentError`.
`conditions` accepts a [`FoldingConditions`](@ref) or [`MeltingConditions`](@ref)
ionic specification (mutually exclusive with `salt`); the same opt-in ionic
model/limitations as [`fold`](@ref) apply.
Configuration fields are immutable after construction; create a new workspace
to change settings. Internal cached contexts and scratch buffers live in a
mutable internal state object. The workspace is not thread-safe for concurrent
external calls.

# Throws
- `ArgumentError`: invalid `temp`, `molecule`, or `salt` (including explicit
  salt on `molecule = :rna`).
"""
struct FoldWorkspace <: AbstractBatchWorkspace
    temp::Float64
    molecule::Symbol
    salt::Union{Nothing, Float64}
    conditions::Union{Nothing, FoldingConditions}
    _state::FoldWorkspaceState
end

function FoldWorkspace(; temp::Real = 37.0, molecule = :auto, salt = nothing,
                       conditions = nothing)
    t = Float64(temp)
    if !(-50 ≤ t ≤ 150)
        throw(ArgumentError("Temperature in °C is outside reasonable [-50, 150] range"))
    end
    mol = _normalize_molecule(molecule)
    salt_mM, cond = _resolve_folding_conditions(salt, conditions, mol !== :rna)
    return FoldWorkspace(t, mol, salt_mM, cond,
                         FoldWorkspaceState(nothing, nothing, [FoldScratch(0)]))
end

FoldWorkspace(temp::Real, molecule = :auto, salt = nothing, conditions = nothing) =
    FoldWorkspace(; temp = temp, molecule = molecule, salt = salt, conditions = conditions)

@inline _fold_ctx_rna(ws::FoldWorkspace) = getfield(ws._state, :_ctx_rna)
@inline _fold_ctx_dna(ws::FoldWorkspace) = getfield(ws._state, :_ctx_dna)
@inline _fold_scratches(ws::FoldWorkspace) = getfield(ws._state, :_scratches)

function _print_block_indented(io::IO, x; prefix = "  ")
    buf = IOBuffer()
    ctx = IOContext(buf, :color => get(io, :color, false))
    show(ctx, MIME("text/plain"), x)
    lines = split(String(take!(buf)), '\n')
    for (k, line) in enumerate(lines)
        print(io, prefix, line)
        k < length(lines) && print(io, '\n')
    end
    return nothing
end

function Base.show(io::IO, ws::TmWorkspace)
    printstyled(io, "TmWorkspace"; bold = true)
    conds = ws.conditions
    if conds == PCR_CONDITIONS
        print(io, "(:pcr")
    elseif conds == STD_CONDITIONS
        print(io, "(:std")
    else
        print(io, "(custom")
    end
    ws.overhangs && print(io, ", overhangs=true")
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", ws::TmWorkspace)
    printstyled(io, "TmWorkspace"; bold = true)
    print(io, "\n  conditions:\n")
    _print_block_indented(io, ws.conditions; prefix = "    ")
    ws.overhangs && print(io, "\n  overhangs: true")
end

function _cached_contexts_label(ws::FoldWorkspace)::String
    has_rna = _fold_ctx_rna(ws) !== nothing
    has_dna = _fold_ctx_dna(ws) !== nothing
    has_rna && has_dna && return "dna, rna"
    has_rna && return "rna"
    has_dna && return "dna"
    return "none"
end

function Base.show(io::IO, ws::FoldWorkspace)
    printstyled(io, "FoldWorkspace"; bold = true)
    print(io, "(temp=", ws.temp, ", molecule=:", ws.molecule)
    ws.salt !== nothing && print(io, ", salt=", ws.salt)
    ws.conditions !== nothing && print(io, ", conditions=", ws.conditions)
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", ws::FoldWorkspace)
    printstyled(io, "FoldWorkspace"; bold = true)
    print(io, "\n  temperature: ", ws.temp, " °C")
    print(io, "\n  molecule: :", ws.molecule)
    print(io, "\n  salt: ", ws.salt === nothing ? "nothing (1 M NaCl reference)" : string(ws.salt, " mM"))
    if ws.conditions !== nothing
        print(io, "\n  conditions: ")
        show(io, ws.conditions)
    end
    print(io, "\n  cached contexts: ", _cached_contexts_label(ws))
    print(io, "\n  scratch buffers: ", length(_fold_scratches(ws)))
end

function _resolve_nthreads(nthreads)
    if nthreads isa Real && isinteger(nthreads)
        n = Int(nthreads)
        n >= 1 || throw(ArgumentError("nthreads must be >= 1, got $n"))
        n <= Threads.nthreads() ||
            throw(ArgumentError("nthreads=$n exceeds Threads.nthreads()=$(Threads.nthreads()); start Julia with --threads=N"))
        return n
    elseif nthreads isa Symbol || nthreads isa AbstractString
        s = nthreads isa Symbol ? nthreads : Symbol(nthreads)
        s === :half && return max(1, Threads.nthreads() ÷ 2)
        s === :all && return Threads.nthreads()
        throw(ArgumentError("nthreads must be an integer >= 1, :half or :all, got $nthreads"))
    end
    throw(ArgumentError("nthreads must be an integer >= 1, :half or :all, got $nthreads"))
end

function _get_context!(ws::FoldWorkspace, is_dna::Bool)
    if is_dna
        ctx = _fold_ctx_dna(ws)
        if ctx === nothing
            ctx = _thermo_context(ws.temp + 273.15, DNA_ENERGIES;
                                  salt=ws.salt, conditions=ws.conditions)
            setfield!(ws._state, :_ctx_dna, ctx)
        end
        return ctx::FoldThermoContext
    else
        ws.salt === nothing ||
            throw(ArgumentError("salt correction is not supported for RNA folding"))
        ctx = _fold_ctx_rna(ws)
        if ctx === nothing
            ctx = _thermo_context(ws.temp + 273.15, RNA_ENERGIES;
                                  conditions=ws.conditions)
            setfield!(ws._state, :_ctx_rna, ctx)
        end
        return ctx::FoldThermoContext
    end
end

function _workspace_scratch!(ws::FoldWorkspace, k::Int)
    scratches = _fold_scratches(ws)
    while length(scratches) < k
        push!(scratches, FoldScratch(0))
    end
    return scratches[k]
end

function _prepare_workspace_threads!(ws::FoldWorkspace, nworkers::Int)
    if nworkers <= 1
        _workspace_scratch!(ws, 1)
        return nothing
    end
    mol = ws.molecule
    mol in (:auto, :dna) && _get_context!(ws, true)
    (ws.salt === nothing || ws.conditions !== nothing) && mol in (:auto, :rna) &&
        _get_context!(ws, false)
    _workspace_scratch!(ws, nworkers)
    return nothing
end

function _fold_workspace_caches!(seq::AbstractString, ws::FoldWorkspace, scratch::FoldScratch)
    mol = ws.molecule
    is_dna = mol === :dna ? true : mol === :rna ? false : nothing
    seq_norm, n, _, detected = _parse_input(seq, is_dna = is_dna)
    ctx = _get_context!(ws, detected::Bool)
    scratch.depth = 0
    sd = _seqdata(seq_norm, ctx, scratch)
    v_cache, w_cache = _scratch_caches!(scratch, n)
    _fill_caches!(sd, n, ws.temp + 273.15, v_cache, w_cache, ctx.emap)
    return v_cache, w_cache, seq_norm, n
end

function _batch_foreach_task(f, n::Int, nthreads::Int)
    n == 0 && return nothing
    if nthreads <= 1
        for i in 1:n
            f(1, i)
        end
        return nothing
    end
    m = min(nthreads, n)
    errors = Vector{Any}(undef, m)
    fill!(errors, nothing)
    @sync for t in 1:m
        Threads.@spawn begin
            try
                for i in t:m:n
                    f(t, i)
                end
            catch err
                errors[t] = err
            end
        end
    end
    for err in errors
        err === nothing || throw(err)
    end
    return nothing
end

function _batch_out_length(out, n)
    length(out) == n ||
        throw(DimensionMismatch("output has length $(length(out)), expected $n"))
    return nothing
end

"""
    batch!(out, ws::TmWorkspace, seqs; nthreads = 1) -> out
    batch!(out, ws::TmWorkspace, seq1s, seq2s; nthreads = 1) -> out
    batch!(out, ws::FoldWorkspace, seqs; nthreads = 1) -> out

Mutating batch entry point. `batch!` writes results into the preallocated `out`
and returns it; `out` must have the same length as `seqs` (or `seq1s`). Results
preserve input order. For `TmWorkspace`, `out` is an `AbstractVector{<:Real}`);
for `FoldWorkspace`, a numeric `out` computes `dg_batch` values while an
`AbstractVector{<:FoldResult}` computes `fold_batch` results. The workspace
reuses its cached conditions/LUTs across calls; treat it as not thread-safe for
concurrent external calls. `nthreads` defaults to 1; integer values must not
exceed `Threads.nthreads()`, and `:half`/`:all` (or strings) select available
workers for that call.

# Examples
```jldoctest
julia> ws = SeqFold.TmWorkspace();

julia> out = zeros(2);

julia> SeqFold.batch!(out, ws, ["GGGAAACCC", "ACGTACGTACGTACGTACGT"])
2-element Vector{Float64}:
 30.9
 60.3
```

# Throws
- `ArgumentError`: invalid `nthreads`, non-string batch element, invalid sequence/
  conditions, or `overhangs=true` with the single-sequence `TmWorkspace` call.
- `DimensionMismatch`: output or paired input vector length mismatch.

# See also
[`tm_batch`](@ref), [`dg_batch`](@ref), [`fold_batch`](@ref), [`tm`](@ref),
[`dg`](@ref), [`fold`](@ref), [`TmWorkspace`](@ref), [`FoldWorkspace`](@ref)
"""
function batch!(out::AbstractVector{<:Real}, ws::TmWorkspace,
                seqs::AbstractVector{<:AbstractString}; nthreads = 1)
    nworkers = _resolve_nthreads(nthreads)
    n = length(seqs)
    _batch_out_length(out, n)
    ws.overhangs &&
        throw(ArgumentError("overhangs=true requires paired sequences (tm_batch(seq1s, seq2s))"))
    cache = _tm_conditions_cache(ws)
    _batch_foreach_task(n, nworkers) do _, i
        s = seqs[i]::AbstractString
        out[i] = _tm_with_conditions_single(s, cache)
    end
    return out
end

function batch!(out::AbstractVector{<:Real}, ws::TmWorkspace,
                seq1s::AbstractVector{<:AbstractString},
                seq2s::AbstractVector{<:AbstractString}; nthreads = 1)
    nworkers = _resolve_nthreads(nthreads)
    length(seq1s) == length(seq2s) ||
        throw(DimensionMismatch("seq1s has length $(length(seq1s)), seq2s has length $(length(seq2s))"))
    n = length(seq1s)
    _batch_out_length(out, n)
    cache = _tm_conditions_cache(ws)
    use_overhangs = ws.overhangs
    _batch_foreach_task(n, nworkers) do _, i
        s1 = seq1s[i]::AbstractString
        s2 = seq2s[i]::AbstractString
        out[i] = use_overhangs ? _tm_overhang_with_conditions(s1, s2, cache) :
                                 _tm_with_conditions(s1, s2, cache)
    end
    return out
end

function batch!(out::AbstractVector{<:Real}, ws::FoldWorkspace,
                seqs::AbstractVector{<:AbstractString}; nthreads = 1)
    nworkers = _resolve_nthreads(nthreads)
    n = length(seqs)
    _batch_out_length(out, n)
    _prepare_workspace_threads!(ws, nworkers)
    _batch_foreach_task(n, nworkers) do t, i
        s = seqs[i]::AbstractString
        scratch = _fold_scratches(ws)[t]
        v_cache, w_cache, _, len = _fold_workspace_caches!(s, ws, scratch)
        structs = _traceback(1, len, v_cache, w_cache)
        out[i] = round(sum(el -> el.energy, structs), digits = 2)
    end
    return out
end

function batch!(out::AbstractVector{<:FoldResult}, ws::FoldWorkspace,
                seqs::AbstractVector{<:AbstractString}; nthreads = 1)
    nworkers = _resolve_nthreads(nthreads)
    n = length(seqs)
    _batch_out_length(out, n)
    _prepare_workspace_threads!(ws, nworkers)
    _batch_foreach_task(n, nworkers) do t, i
        s = seqs[i]::AbstractString
        scratch = _fold_scratches(ws)[t]
        v_cache, w_cache, seq_norm, len = _fold_workspace_caches!(s, ws, scratch)
        out[i] = FoldResult(seq_norm, _traceback(1, len, v_cache, w_cache))
    end
    return out
end

batch!(out::AbstractVector{<:Real}, ws::TmWorkspace, seqs; nthreads = 1) =
    batch!(out, ws, _to_seqvector(seqs); nthreads = nthreads)
batch!(out::AbstractVector{<:Real}, ws::TmWorkspace, seq1s, seq2s; nthreads = 1) =
    batch!(out, ws, _to_seqvector(seq1s), _to_seqvector(seq2s); nthreads = nthreads)
batch!(out::AbstractVector{<:Real}, ws::FoldWorkspace, seqs; nthreads = 1) =
    batch!(out, ws, _to_seqvector(seqs); nthreads = nthreads)
batch!(out::AbstractVector{<:FoldResult}, ws::FoldWorkspace, seqs; nthreads = 1) =
    batch!(out, ws, _to_seqvector(seqs); nthreads = nthreads)

_to_seqvector(seq::AbstractString) = String[String(seq)]

function _to_seqvector(seqs)
    out = String[]
    for s in seqs
        s isa AbstractString || throw(ArgumentError("batch sequences must be strings, got $(typeof(s))"))
        push!(out, String(s))
    end
    return out
end

"""
    tm_batch(seqs; conditions = :pcr, overhangs = false, nthreads = 1, kwargs...) -> Vector{Float64}
    tm_batch(seq1s, seq2s; conditions = :pcr, overhangs = false, nthreads = 1, kwargs...) -> Vector{Float64}

Compute `tm` for each sequence (or pairwise for equal-length `seq1s`/`seq2s`)
using one temporary [`TmWorkspace`](@ref). `conditions` and keyword overrides
have the same meaning as in [`tm`](@ref); results preserve input order. The
single-sequence form computes each oligo against its exact complement, while
the paired form computes the supplied duplexes. `overhangs = true` enables
terminal dangling-end parameters for the paired form (see [`tm`](@ref)); the
single-sequence form rejects it with `ArgumentError`. The non-mutating wrapper
allocates a `Vector{Float64}`; reuse a [`TmWorkspace`](@ref) with [`batch!`](@ref)
for repeated calls. `nthreads` defaults to 1; `:half`/`:all` (or strings) select
available workers.

# Examples
```jldoctest
julia> tm_batch(["GGGAAACCC", "ACGTACGTACGTACGTACGT"])
2-element Vector{Float64}:
 30.9
 60.3
```

# Throws
- `ArgumentError`, `DimensionMismatch` for invalid sequences/condition overrides/
  overhangs alignment/input lengths; `ArgumentError` for invalid `nthreads`.

# See also
[`tm`](@ref), [`TmWorkspace`](@ref), [`batch!`](@ref)
"""
function tm_batch(seqs::AbstractVector{<:AbstractString};
                  conditions = :pcr, overhangs::Bool = false, nthreads = 1, kwargs...)
    ws = TmWorkspace(; conditions = conditions, overhangs = overhangs, kwargs...)
    out = Vector{Float64}(undef, length(seqs))
    return batch!(out, ws, seqs; nthreads = nthreads)
end

function tm_batch(seq1s::AbstractVector{<:AbstractString},
                  seq2s::AbstractVector{<:AbstractString};
                  conditions = :pcr, overhangs::Bool = false, nthreads = 1, kwargs...)
    ws = TmWorkspace(; conditions = conditions, overhangs = overhangs, kwargs...)
    out = Vector{Float64}(undef, length(seq1s))
    return batch!(out, ws, seq1s, seq2s; nthreads = nthreads)
end

"""
    dg_batch(seqs; temp = 37.0, molecule = :auto, salt = nothing, conditions = nothing, nthreads = 1) -> Vector{Float64}

Compute `dg` for each sequence using one temporary [`FoldWorkspace`](@ref).
Each result follows the same `dg(seq; temp, molecule, salt, conditions)` contract
as scalar [`dg`](@ref); results preserve input order, and invalid input fails
the whole call. The non-mutating wrapper allocates a `Vector{Float64}`; reuse a
[`FoldWorkspace`](@ref) with [`batch!`](@ref) for repeated calls. `nthreads`
defaults to 1; `:half`/`:all` (or strings) select available workers.

# Examples
```jldoctest
julia> dg_batch(["GGGAAACCC", "CCCTTTGGG"])
2-element Vector{Float64}:
 -1.2
 -0.1
```

# Throws
- `ArgumentError` for invalid sequences, `temp`, `molecule`, `salt` (including
  RNA salt), non-string elements or `nthreads`; `DimensionMismatch` for output
  length mismatch.

# See also
[`dg`](@ref), [`FoldWorkspace`](@ref), [`batch!`](@ref)
"""
function dg_batch(seqs::AbstractVector{<:AbstractString};
                  temp::Real = 37.0, molecule = :auto, salt = nothing,
                  conditions = nothing, nthreads = 1)
    ws = FoldWorkspace(; temp = temp, molecule = molecule, salt = salt,
                       conditions = conditions)
    out = Vector{Float64}(undef, length(seqs))
    return batch!(out, ws, seqs; nthreads = nthreads)
end

function dg_batch(seqs; temp::Real = 37.0, molecule = :auto, salt = nothing,
                  conditions = nothing, nthreads = 1)
    return dg_batch(_to_seqvector(seqs); temp = temp, molecule = molecule,
                    salt = salt, conditions = conditions, nthreads = nthreads)
end

"""
    fold_batch(seqs; temp = 37.0, molecule = :auto, salt = nothing, conditions = nothing, nthreads = 1) -> Vector{FoldResult}

Compute `fold` for each sequence using one temporary [`FoldWorkspace`](@ref).
Each element is the same [`FoldResult`](@ref) returned by scalar [`fold`](@ref)
(use [`dot_bracket`](@ref) or [`dg`](@ref) on it to inspect the structure or
energy); results preserve input order, and invalid input fails the whole call.
The non-mutating wrapper allocates a `Vector{FoldResult}`; reuse a
[`FoldWorkspace`](@ref) with [`batch!`](@ref) for repeated calls. `nthreads`
defaults to 1; `:half`/`:all` (or strings) select available workers.

# Examples
```jldoctest
julia> dot_bracket.(fold_batch(["GGGAAACCC", "CCCTTTGGG"]))
2-element Vector{String}:
 "(((...)))"
 "(((...)))"
```

# Throws
- `ArgumentError` for invalid sequences, `temp`, `molecule`, `salt` (including
  RNA salt), non-string elements or `nthreads`; `DimensionMismatch` for output
  length mismatch.

# See also
[`fold`](@ref), [`FoldWorkspace`](@ref), [`batch!`](@ref)
"""
function fold_batch(seqs::AbstractVector{<:AbstractString};
                    temp::Real = 37.0, molecule = :auto, salt = nothing,
                    conditions = nothing, nthreads = 1)
    ws = FoldWorkspace(; temp = temp, molecule = molecule, salt = salt,
                       conditions = conditions)
    out = Vector{FoldResult}(undef, length(seqs))
    return batch!(out, ws, seqs; nthreads = nthreads)
end

function fold_batch(seqs; temp::Real = 37.0, molecule = :auto, salt = nothing,
                    conditions = nothing, nthreads = 1)
    return fold_batch(_to_seqvector(seqs); temp = temp, molecule = molecule,
                      salt = salt, conditions = conditions, nthreads = nthreads)
end

function tm_batch(seqs; conditions = :pcr, overhangs::Bool = false, nthreads = 1, kwargs...)
    return tm_batch(_to_seqvector(seqs); conditions = conditions, overhangs = overhangs,
                    nthreads = nthreads, kwargs...)
end

function tm_batch(seq1s, seq2s; conditions = :pcr, overhangs::Bool = false, nthreads = 1, kwargs...)
    return tm_batch(_to_seqvector(seq1s), _to_seqvector(seq2s);
                    conditions = conditions, overhangs = overhangs, nthreads = nthreads, kwargs...)
end
