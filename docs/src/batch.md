# Batch API

`SeqFold.jl` provides reusable workspaces and in-place batch entry points for
mass `tm`, `dg` and `fold` calculations, for example in primer/probe screening
pipelines and in calls from Python (`juliacall`) or R (`JuliaCall`).

```julia
ws_tm = SeqFold.TmWorkspace(conditions = :pcr)
ws_fold = SeqFold.FoldWorkspace(temp = 37.0, molecule = :auto)

out_tm = Vector{Float64}(undef, length(seqs))
SeqFold.batch!(out_tm, ws_tm, seqs; nthreads = :half)

out_fold = Vector{SeqFold.FoldResult}(undef, length(seqs))
SeqFold.batch!(out_fold, ws_fold, seqs; nthreads = :all)
```

The non-mutating wrappers mirror the scalar [`tm`](@ref), [`dg`](@ref) and
[`fold`](@ref) APIs and allocate the result container and a configured
workspace internally; they return plain vectors (`Vector{Float64}` or
`Vector{FoldResult}`). See [Melting Temperature](tm.md) and
[Sequence Folding](fold.md) for the scalar contracts. `TmWorkspace` precomputes the
conditions-dependent salt/concentration terms and reuses them across the
batch; `FoldWorkspace` caches `FoldThermoContext` LUTs and reusable scratch.

Batch options mirror the scalar APIs:

- `FoldWorkspace(temp = ..., molecule = ..., salt = nothing, conditions = nothing)`,
  `dg_batch(...; salt = ..., conditions = ...)` and
  `fold_batch(...; salt = ..., conditions = ...)` accept either the opt-in DNA
  monovalent `salt` in mM (`50`–`1100`; explicit salt on RNA throws
  `ArgumentError`) or `conditions` as a [`FoldingConditions`](@ref) /
  [`MeltingConditions`](@ref) ionic specification (mutually exclusive with
  `salt`; same hairpin-loop ionic model and limitations as [`fold`](@ref)).
- `TmWorkspace(conditions = ..., overhangs = false)` and pair-form
  `tm_batch(seq1s, seq2s; overhangs = ...)` support terminal dangling-end
  alignment (`.` gaps) exactly like `tm(seq1, seq2; overhangs = true)`.
  Single-sequence `tm_batch(seqs; overhangs = true)` is rejected with
  `ArgumentError`.
- `batch!` uses the options stored in the workspace; `TmWorkspace` pair calls
  use its `overhangs` flag, and `FoldWorkspace` uses its `salt` or `conditions`
  configuration.
- `nthreads` controls parallel worker tasks: default `1`, an integer up to
  `Threads.nthreads()`, or `:half`/`:all` (strings and `Symbol`s accepted).
  Set `JULIA_NUM_THREADS` before Julia starts; results preserve input order.
- A numeric output vector for `FoldWorkspace` computes `dg` values; a
  `Vector{FoldResult}` computes folded structures. The non-mutating
  `tm_batch`/`dg_batch`/`fold_batch` wrappers allocate their workspace and
  output internally.

## Workspaces

```@docs
SeqFold.AbstractBatchWorkspace
SeqFold.TmWorkspace
SeqFold.FoldWorkspace
```

`AbstractBatchWorkspace` is a public marker supertype for the built-in
workspaces; it is not a user extension point. `batch!` supports
`TmWorkspace` and `FoldWorkspace` only.

## Workspace configuration

Workspaces expose their configuration through immutable fields: `TmWorkspace`
has `conditions` and `overhangs`; `FoldWorkspace` has `temp`, `molecule`,
`salt` and ionic `conditions` (`nothing` or [`FoldingConditions`](@ref)).
To change settings, construct a new workspace. Internal mutable state and cache
fields (`TmWorkspace._cache`, `FoldWorkspace._state`) are implementation
details and are not part of the public contract.

## Batch functions

```@docs
SeqFold.batch!
SeqFold.tm_batch
SeqFold.dg_batch
SeqFold.fold_batch
```
