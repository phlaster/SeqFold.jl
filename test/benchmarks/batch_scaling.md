# Batch scaling diagnostics

Script: `test/benchmarks/measure_batch_scaling.jl` (requires Chairmarks in a
scratch environment; SeqFold stays dependency-free).

Environment: `JULIA_NUM_THREADS=4`, 24 DNA sequences for `tm` and 48 mixed
DNA/RNA sequences (`molecule=:auto`) for `dg`/`fold`, lengths cycling
20/40/80 nt, `MersenneTwister(20261226)`. Each row is the median from
Chairmarks (`seconds=0.8`): scalar loop vs non-mutating `*_batch` vs
`batch!` with a reusable workspace; `ntasks` column is the requested worker
count (`1`, `2` or `all` = current thread count 4).

```bash
JULIA_NUM_THREADS=4 julia --startup-file=no --project=/tmp/sf-bench-tm \
    test/benchmarks/measure_batch_scaling.jl test/benchmarks/batch_scaling.csv
```

Results: `test/benchmarks/batch_scaling.csv`. Workspaces are reusable but
not safe for concurrent external use; `batch!`/`*_batch` preserve input order.
