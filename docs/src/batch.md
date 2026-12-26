# Batch API

`SeqFold.jl` provides reusable workspaces and in-place batch entry points for
mass `tm`, `dg` and `fold` calculations, for example in primer/probe screening
pipelines and in calls from Python (`juliacall`) or R (`JuliaCall`).

```julia
ws_tm = SeqFold.TmWorkspace(conditions = :pcr)
ws_fold = SeqFold.FoldWorkspace(temp = 37.0, molecule = :auto)

out_tm = Vector{Float64}(undef, length(seqs))
SeqFold.batch!(out_tm, ws_tm, seqs; ntasks = :half)

out_fold = Vector{SeqFold.FoldResult}(undef, length(seqs))
SeqFold.batch!(out_fold, ws_fold, seqs; ntasks = :all)
```

The non-mutating wrappers allocate the result container and a configured
workspace internally; they return plain vectors (`Vector{Float64}` or
`Vector{FoldResult}`). `TmWorkspace` precomputes the
conditions-dependent salt/concentration terms and reuses them across the
batch; `FoldWorkspace` caches `FoldThermoContext` LUTs and reusable scratch.

Batch options mirror the scalar APIs:

- `FoldWorkspace(temp = ..., molecule = ..., salt = nothing)`, `dg_batch(...; salt = ...)`
  and `fold_batch(...; salt = ...)` forward the opt-in DNA monovalent salt
  concentration in mM (`50`–`1100`); explicit salt on RNA throws
  `ArgumentError`.
- `TmWorkspace(conditions = ..., overhangs = false)` and pair-form
  `tm_batch(seq1s, seq2s; overhangs = ...)` support terminal dangling-end
  alignment (`.` gaps) exactly like `tm(seq1, seq2; overhangs = true)`.
  Single-sequence `tm_batch(seqs; overhangs = true)` is rejected with
  `ArgumentError`.
- `batch!` uses the options stored in the workspace; `TmWorkspace` pair calls
  use its `overhangs` flag, and `FoldWorkspace` uses its `salt` value.

## Workspaces

```@docs
SeqFold.AbstractBatchWorkspace
SeqFold.TmWorkspace
SeqFold.FoldWorkspace
```

## Workspace accessors

Read workspace configuration through getters; mutable `FoldWorkspace`
configuration is updated through validated setters:

```@docs
SeqFold.get_conditions
SeqFold.get_overhangs
SeqFold.get_temp
SeqFold.get_molecule
SeqFold.get_salt
SeqFold.set_temp!
SeqFold.set_molecule!
SeqFold.set_salt!
```

## Batch functions

```@docs
SeqFold.batch!
SeqFold.tm_batch
SeqFold.dg_batch
SeqFold.fold_batch
```
