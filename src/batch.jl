
"""
    AbstractBatchWorkspace

Abstract supertype of reusable batch workspaces ([`TmWorkspace`](@ref) and
[`FoldWorkspace`](@ref)) accepted by [`batch!`](@ref).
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
    cache::TmConditionsCache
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

"""`get_conditions(ws::TmWorkspace) -> MeltingConditions`: workspace conditions."""
@inline get_conditions(ws::TmWorkspace) = getfield(ws, :conditions)
"""`get_overhangs(ws::TmWorkspace) -> Bool`: whether paired calls use overhangs."""
@inline get_overhangs(ws::TmWorkspace) = getfield(ws, :overhangs)
@inline _tm_conditions_cache(ws::TmWorkspace) = getfield(ws, :cache)

"""
    FoldWorkspace(; temp = 37.0, molecule = :auto, salt = nothing)
    FoldWorkspace(temp, molecule = :auto, salt = nothing)

Reusable workspace for [`dg_batch`](@ref), [`fold_batch`](@ref) and [`batch!`](@ref)
folding calculations. It caches `FoldThermoContext` LUTs per molecule type
(lazily for `molecule = :auto`) and a reusable `FoldScratch` buffer pool.
`temp` is in °C and `molecule` accepts `:auto`, `:dna`, `:rna` (or strings).
`salt` is the same opt-in DNA monovalent salt concentration in mM accepted by
[`fold`](@ref)/[`dg`](@ref) (`50`–`1100`, or `nothing` for the 1 M NaCl
reference); explicit salt with `molecule = :rna` throws `ArgumentError`. The
workspace is not thread-safe for concurrent external calls.

# Throws
- `ArgumentError`: invalid `temp`, `molecule`, or `salt` (including explicit
  salt on `molecule = :rna`).
"""
mutable struct FoldWorkspace <: AbstractBatchWorkspace
    temp::Float64
    molecule::Symbol
    salt::Union{Nothing, Float64}
    ctx_rna::Union{Nothing, FoldThermoContext}
    ctx_dna::Union{Nothing, FoldThermoContext}
    scratches::Vector{FoldScratch}
end

function FoldWorkspace(; temp::Real = 37.0, molecule = :auto, salt = nothing)
    t = Float64(temp)
    if !(-50 ≤ t ≤ 150)
        throw(ArgumentError("Temperature in °C is outside reasonable [-50, 150] range"))
    end
    mol = _normalize_molecule(molecule)
    salt_mM = _normalize_salt(salt, mol !== :rna)
    return FoldWorkspace(t, mol, salt_mM, nothing, nothing, [FoldScratch(0)])
end

FoldWorkspace(temp::Real, molecule = :auto, salt = nothing) =
    FoldWorkspace(; temp = temp, molecule = molecule, salt = salt)

"""`get_temp(ws::FoldWorkspace) -> Float64`: folding temperature (°C)."""
@inline get_temp(ws::FoldWorkspace) = getfield(ws, :temp)
"""`get_molecule(ws::FoldWorkspace) -> Symbol`: `:auto`, `:dna` or `:rna`."""
@inline get_molecule(ws::FoldWorkspace) = getfield(ws, :molecule)
"""`get_salt(ws::FoldWorkspace) -> Union{Nothing,Float64}`: opt-in salt (mM)."""
@inline get_salt(ws::FoldWorkspace) = getfield(ws, :salt)
@inline _fold_ctx_rna(ws::FoldWorkspace) = getfield(ws, :ctx_rna)
@inline _fold_ctx_dna(ws::FoldWorkspace) = getfield(ws, :ctx_dna)
@inline _fold_scratches(ws::FoldWorkspace) = getfield(ws, :scratches)

function _clear_fold_contexts!(ws::FoldWorkspace)
    setfield!(ws, :ctx_rna, nothing)
    setfield!(ws, :ctx_dna, nothing)
    return ws
end

"""`set_temp!(ws::FoldWorkspace, temp)`: update temperature and clear cached contexts."""
function set_temp!(ws::FoldWorkspace, temp::Real)
    t = Float64(temp)
    if !(-50 ≤ t ≤ 150)
        throw(ArgumentError("Temperature in °C is outside reasonable [-50, 150] range"))
    end
    setfield!(ws, :temp, t)
    _clear_fold_contexts!(ws)
    return ws
end

"""`set_molecule!(ws::FoldWorkspace, molecule)`: update molecule selector."""
function set_molecule!(ws::FoldWorkspace, molecule)
    mol = _normalize_molecule(molecule)
    if mol === :rna && get_salt(ws) !== nothing
        throw(ArgumentError("salt correction is not supported for RNA folding"))
    end
    setfield!(ws, :molecule, mol)
    return ws
end

"""`set_salt!(ws::FoldWorkspace, salt)`: update opt-in salt and clear DNA context."""
function set_salt!(ws::FoldWorkspace, salt)
    salt_mM = _normalize_salt(salt, get_molecule(ws) !== :rna)
    setfield!(ws, :salt, salt_mM)
    setfield!(ws, :ctx_dna, nothing)
    return ws
end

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
    conds = get_conditions(ws)
    if conds == PCR_CONDITIONS
        print(io, "(:pcr")
    elseif conds == STD_CONDITIONS
        print(io, "(:std")
    else
        print(io, "(custom")
    end
    get_overhangs(ws) && print(io, ", overhangs=true")
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", ws::TmWorkspace)
    printstyled(io, "TmWorkspace"; bold = true)
    print(io, "\n  conditions:\n")
    _print_block_indented(io, get_conditions(ws); prefix = "    ")
    get_overhangs(ws) && print(io, "\n  overhangs: true")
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
    print(io, "(temp=", get_temp(ws), ", molecule=:", get_molecule(ws))
    get_salt(ws) !== nothing && print(io, ", salt=", get_salt(ws))
    print(io, ")")
end

function Base.show(io::IO, ::MIME"text/plain", ws::FoldWorkspace)
    printstyled(io, "FoldWorkspace"; bold = true)
    print(io, "\n  temperature: ", get_temp(ws), " °C")
    print(io, "\n  molecule: :", get_molecule(ws))
    print(io, "\n  salt: ", get_salt(ws) === nothing ? "nothing (1 M NaCl reference)" : string(get_salt(ws), " mM"))
    print(io, "\n  cached contexts: ", _cached_contexts_label(ws))
    print(io, "\n  scratch buffers: ", length(_fold_scratches(ws)))
end

function _resolve_ntasks(ntasks)
    if ntasks isa Real && isinteger(ntasks)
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
        ctx = _fold_ctx_dna(ws)
        if ctx === nothing
            ctx = _thermo_context(get_temp(ws) + 273.15, DNA_ENERGIES; salt=get_salt(ws))
            setfield!(ws, :ctx_dna, ctx)
        end
        return ctx::FoldThermoContext
    else
        get_salt(ws) === nothing ||
            throw(ArgumentError("salt correction is not supported for RNA folding"))
        ctx = _fold_ctx_rna(ws)
        if ctx === nothing
            ctx = _thermo_context(get_temp(ws) + 273.15, RNA_ENERGIES)
            setfield!(ws, :ctx_rna, ctx)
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
    mol = get_molecule(ws)
    mol in (:auto, :dna) && _get_context!(ws, true)
    get_salt(ws) === nothing && mol in (:auto, :rna) && _get_context!(ws, false)
    _workspace_scratch!(ws, nworkers)
    return nothing
end

function _fold_workspace_caches!(seq::AbstractString, ws::FoldWorkspace, scratch::FoldScratch)
    mol = get_molecule(ws)
    is_dna = mol === :dna ? true : mol === :rna ? false : nothing
    seq_norm, n, _, detected = _parse_input(seq, is_dna = is_dna)
    ctx = _get_context!(ws, detected::Bool)
    scratch.depth = 0
    sd = _seqdata(seq_norm, ctx, scratch)
    v_cache, w_cache = _scratch_caches!(scratch, n)
    _fill_caches!(sd, n, get_temp(ws) + 273.15, v_cache, w_cache, ctx.emap)
    return v_cache, w_cache, n
end

function _batch_foreach_task(f, n::Int, ntasks::Int)
    n == 0 && return nothing
    if ntasks <= 1
        for i in 1:n
            f(1, i)
        end
        return nothing
    end
    m = min(ntasks, n)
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
    batch!(out, ws::TmWorkspace, seqs; ntasks = 1) -> out
    batch!(out, ws::TmWorkspace, seq1s, seq2s; ntasks = 1) -> out
    batch!(out, ws::FoldWorkspace, seqs; ntasks = 1) -> out

Mutating batch entry point. `out` has the same length as `seqs` (or `seq1s`);
for `TmWorkspace` it is an `AbstractVector{<:Real}`, for `FoldWorkspace` a
numeric `out` computes `dg_batch` values while an
`AbstractVector{<:AbstractVector{FoldElement}}` computes `fold_batch` results.
`ntasks` defaults to 1; integer values must not exceed `Threads.nthreads()`,
and `:half`/`:all` (or strings) select available workers.

# Throws
- `ArgumentError`: invalid `ntasks`, non-string batch element, invalid sequence/
  conditions, or `overhangs=true` with the single-sequence `TmWorkspace` call.
- `DimensionMismatch`: output or paired input vector length mismatch.
"""
function batch!(out::AbstractVector{<:Real}, ws::TmWorkspace,
                seqs::AbstractVector{<:AbstractString}; ntasks = 1)
    nworkers = _resolve_ntasks(ntasks)
    n = length(seqs)
    _batch_out_length(out, n)
    get_overhangs(ws) &&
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
                seq2s::AbstractVector{<:AbstractString}; ntasks = 1)
    nworkers = _resolve_ntasks(ntasks)
    length(seq1s) == length(seq2s) ||
        throw(DimensionMismatch("seq1s has length $(length(seq1s)), seq2s has length $(length(seq2s))"))
    n = length(seq1s)
    _batch_out_length(out, n)
    cache = _tm_conditions_cache(ws)
    use_overhangs = get_overhangs(ws)
    _batch_foreach_task(n, nworkers) do _, i
        s1 = seq1s[i]::AbstractString
        s2 = seq2s[i]::AbstractString
        out[i] = use_overhangs ? _tm_overhang_with_conditions(s1, s2, cache) :
                                 _tm_with_conditions(s1, s2, cache)
    end
    return out
end

function batch!(out::AbstractVector{<:Real}, ws::FoldWorkspace,
                seqs::AbstractVector{<:AbstractString}; ntasks = 1)
    nworkers = _resolve_ntasks(ntasks)
    n = length(seqs)
    _batch_out_length(out, n)
    _prepare_workspace_threads!(ws, nworkers)
    _batch_foreach_task(n, nworkers) do t, i
        s = seqs[i]::AbstractString
        scratch = _fold_scratches(ws)[t]
        v_cache, w_cache, len = _fold_workspace_caches!(s, ws, scratch)
        structs = _traceback(1, len, v_cache, w_cache)
        out[i] = round(sum(el -> get_energy(el), structs), digits = 2)
    end
    return out
end

function batch!(out::AbstractVector{<:AbstractVector{FoldElement}}, ws::FoldWorkspace,
                seqs::AbstractVector{<:AbstractString}; ntasks = 1)
    nworkers = _resolve_ntasks(ntasks)
    n = length(seqs)
    _batch_out_length(out, n)
    _prepare_workspace_threads!(ws, nworkers)
    _batch_foreach_task(n, nworkers) do t, i
        s = seqs[i]::AbstractString
        scratch = _fold_scratches(ws)[t]
        v_cache, w_cache, len = _fold_workspace_caches!(s, ws, scratch)
        out[i] = _traceback(1, len, v_cache, w_cache)
    end
    return out
end

batch!(out::AbstractVector{<:Real}, ws::TmWorkspace, seqs; ntasks = 1) =
    batch!(out, ws, _to_seqvector(seqs); ntasks = ntasks)
batch!(out::AbstractVector{<:Real}, ws::TmWorkspace, seq1s, seq2s; ntasks = 1) =
    batch!(out, ws, _to_seqvector(seq1s), _to_seqvector(seq2s); ntasks = ntasks)
batch!(out::AbstractVector{<:Real}, ws::FoldWorkspace, seqs; ntasks = 1) =
    batch!(out, ws, _to_seqvector(seqs); ntasks = ntasks)
batch!(out::AbstractVector{<:AbstractVector{FoldElement}}, ws::FoldWorkspace, seqs; ntasks = 1) =
    batch!(out, ws, _to_seqvector(seqs); ntasks = ntasks)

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
    tm_batch(seqs; conditions = :pcr, overhangs = false, ntasks = 1, kwargs...) -> Vector{Float64}
    tm_batch(seq1s, seq2s; conditions = :pcr, overhangs = false, ntasks = 1, kwargs...) -> Vector{Float64}

Compute `tm` for each sequence (or pairwise for equal-length `seq1s`/`seq2s`)
using one temporary [`TmWorkspace`](@ref). Results preserve input order.
`overhangs = true` enables terminal dangling-end parameters for the paired form
(see [`tm`](@ref)); the single-sequence form rejects it with `ArgumentError`.

# Throws
- `ArgumentError`, `DimensionMismatch` for invalid sequences/condition overrides/
  overhangs alignment/input lengths; `ArgumentError` for invalid `ntasks`.
"""
function tm_batch(seqs::AbstractVector{<:AbstractString};
                  conditions = :pcr, overhangs::Bool = false, ntasks = 1, kwargs...)
    ws = TmWorkspace(; conditions = conditions, overhangs = overhangs, kwargs...)
    out = Vector{Float64}(undef, length(seqs))
    return batch!(out, ws, seqs; ntasks = ntasks)
end

function tm_batch(seq1s::AbstractVector{<:AbstractString},
                  seq2s::AbstractVector{<:AbstractString};
                  conditions = :pcr, overhangs::Bool = false, ntasks = 1, kwargs...)
    ws = TmWorkspace(; conditions = conditions, overhangs = overhangs, kwargs...)
    out = Vector{Float64}(undef, length(seq1s))
    return batch!(out, ws, seq1s, seq2s; ntasks = ntasks)
end

"""
    dg_batch(seqs; temp = 37.0, molecule = :auto, salt = nothing, ntasks = 1) -> Vector{Float64}

Compute `dg` for each sequence using one temporary [`FoldWorkspace`](@ref).
Results preserve input order. `salt` has the same semantics as in [`dg`](@ref).

# Throws
- `ArgumentError` for invalid sequences, `temp`, `molecule`, `salt` (including
  RNA salt), non-string elements or `ntasks`; `DimensionMismatch` for output
  length mismatch.
"""
function dg_batch(seqs::AbstractVector{<:AbstractString};
                  temp::Real = 37.0, molecule = :auto, salt = nothing, ntasks = 1)
    ws = FoldWorkspace(; temp = temp, molecule = molecule, salt = salt)
    out = Vector{Float64}(undef, length(seqs))
    return batch!(out, ws, seqs; ntasks = ntasks)
end

function dg_batch(seqs; temp::Real = 37.0, molecule = :auto, salt = nothing, ntasks = 1)
    return dg_batch(_to_seqvector(seqs); temp = temp, molecule = molecule, salt = salt, ntasks = ntasks)
end

"""
    fold_batch(seqs; temp = 37.0, molecule = :auto, salt = nothing, ntasks = 1) -> Vector{Vector{FoldElement}}

Compute `fold` for each sequence using one temporary [`FoldWorkspace`](@ref).
Results preserve input order. `salt` has the same semantics as in [`fold`](@ref).

# Throws
- `ArgumentError` for invalid sequences, `temp`, `molecule`, `salt` (including
  RNA salt), non-string elements or `ntasks`; `DimensionMismatch` for output
  length mismatch.
"""
function fold_batch(seqs::AbstractVector{<:AbstractString};
                    temp::Real = 37.0, molecule = :auto, salt = nothing, ntasks = 1)
    ws = FoldWorkspace(; temp = temp, molecule = molecule, salt = salt)
    out = Vector{Vector{FoldElement}}(undef, length(seqs))
    return batch!(out, ws, seqs; ntasks = ntasks)
end

function fold_batch(seqs; temp::Real = 37.0, molecule = :auto, salt = nothing, ntasks = 1)
    return fold_batch(_to_seqvector(seqs); temp = temp, molecule = molecule, salt = salt, ntasks = ntasks)
end

function tm_batch(seqs; conditions = :pcr, overhangs::Bool = false, ntasks = 1, kwargs...)
    return tm_batch(_to_seqvector(seqs); conditions = conditions, overhangs = overhangs,
                    ntasks = ntasks, kwargs...)
end

function tm_batch(seq1s, seq2s; conditions = :pcr, overhangs::Bool = false, ntasks = 1, kwargs...)
    return tm_batch(_to_seqvector(seq1s), _to_seqvector(seq2s);
                    conditions = conditions, overhangs = overhangs, ntasks = ntasks, kwargs...)
end
