# Batch API

`SeqFold.jl` provides reusable workspaces and in-place batch entry points for
mass `tm`, `dg` and `fold` calculations, for example in primer/probe screening
pipelines and in calls from Python (`juliacall`) or R (`JuliaCall`).

```julia
ws_tm = SeqFold.TmWorkspace(conditions = :pcr)
ws_fold = SeqFold.FoldWorkspace(temp = 37.0, molecule = :auto)

out_tm = Vector{Float64}(undef, length(seqs))
SeqFold.batch!(out_tm, ws_tm, seqs; ntasks = :half)

out_fold = Vector{Vector{SeqFold.FoldElement}}(undef, length(seqs))
SeqFold.batch!(out_fold, ws_fold, seqs; ntasks = :all)
```

The non-mutating wrappers allocate the result container and a configured
workspace internally; they return plain vectors (`Vector{Float64}` or
`Vector{Vector{FoldElement}}`). `TmWorkspace` precomputes the
conditions-dependent salt/concentration terms and reuses them across the
batch; `FoldWorkspace` caches `FoldThermoContext` LUTs and reusable scratch.

## Workspaces

```@docs
SeqFold.AbstractBatchWorkspace
SeqFold.TmWorkspace
SeqFold.FoldWorkspace
```

## Batch functions

```@docs
SeqFold.batch!
SeqFold.tm_batch
SeqFold.dg_batch
SeqFold.fold_batch
```
