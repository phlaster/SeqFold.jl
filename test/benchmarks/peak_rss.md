# Peak RSS measurement

Script: `test/benchmarks/measure_peak_rss.jl`.

Protocol: fresh Julia process per row, deterministic sequence
(`MersenneTwister(12345)`), call the operation once, `GC.gc()`, record
`Sys.maxrss()` (bytes). `baseline` records the process after loading SeqFold
without calling an operation. Peak RSS includes the Julia runtime and JIT
compilation, so absolute values are process peaks rather than incremental
operation memory.

Command (one row per invocation):

```bash
julia --startup-file=no --project=. test/benchmarks/measure_peak_rss.jl OP LENGTH MOLECULE
```

Results: `test/benchmarks/peak_rss.csv` (DNA/RNA, 40/160 nt, `fold`, `dg`,
`dg_cache`).
