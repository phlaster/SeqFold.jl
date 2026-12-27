# Comparison with `seqfold`

`SeqFold.jl` started from the algorithmic ideas of the Python
[`seqfold`](https://github.com/Lattice-Automation/seqfold) project and now
maintains an independent thermodynamic model, folding core and validation base.
`seqfold` is used as a secondary runtime comparison, not as an oracle.

## Validation base

SeqFold.jl is validated against published primary sources, independently of
`seqfold.py`/Biopython outputs:

| Source | Gold data |
|---|---|
| NNDB Turner 2004; SantaLucia & Hicks 2004 | RNA/DNA nearest-neighbour and loop tables (including supplements) |
| SantaLucia & Peyret 2001 | DNA terminal mismatches (with documented `GG/CG` Table 1 correction) |
| Owczarzy et al. 2004, 2008; Bommarito et al. 2000 | experimental `Tm` datasets, including overhang/core duplexes |
| Sloma & Mathews 2016 (ArchiveII) | structural benchmarks at three scales |

Datasets, metrics and regression floors are in
[`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md)
and [Validation and gold baseline](validation.md), including Tm accuracy and
error distributions; details are on [Melting Temperature](tm.md) and
[Sequence Folding](fold.md).

## Structural accuracy (ArchiveII)

Mean sensitivity / PPV / F1 on accepted reference structures; `seqfold`
0.10.2 uses the same subsets on the same machine.

| Subset | n | SeqFold.jl sens / PPV / F1 | seqfold 0.10.2 sens / PPV / F1 |
|---|---:|---|---|
| Routine 80-RNA | 80 | **0.465 / 0.565 / 0.506** | 0.387 / 0.433 / 0.407 |
| Heavy 125-RNA | 125 | **0.405 / 0.478 / 0.433** | 0.352 / 0.377 / 0.360 |
| Extended 234-RNA | 234 | **0.327 / 0.388 / 0.352** | 0.268 / 0.285 / 0.275 |

Routine 80-RNA floors: sensitivity/PPV/F1 ≥ 0.30; extended floors:
≥ 0.28/0.28/0.25. Extended is a standalone regression benchmark, not part of
`Pkg.test()`.

## Runtime

Wall-clock median of three warmed runs (interpreter startup excluded;
single-machine order-of-magnitude measurements, not a reproducible benchmark):

| Subset | SeqFold.jl | `seqfold` 0.10.2 |
|---|---:|---:|
| Routine 80-RNA | 0.132 s | 0.342 s |
| Heavy 125-RNA | 1.174 s | 2.033 s |
| Extended 234-RNA | 15.602 s | 21.769 s |

SeqFold.jl is faster than `seqfold` 0.10.2 on all three subsets. Values depend
on CPU and runtime versions.

## Per-call microbenchmark

Per-call runtime on random DNA sequences (5–160 nt) measured with
[Chairmarks.jl](https://github.com/oxinabox/Chairmarks.jl) on Julia 1.13.5:
100 random sequences per length, 2 s sampling, median reported. The plot
compares the current `SeqFold.jl` 0.10.0 curve, the released 0.9.0 curve and
the pure-Julia 0.4.0 baseline with `seqfold` 0.9.0/0.10.2 on Python 3.12
(per-call wall-clock after warm-up). Points are
medians on log-log axes; mean/median/p90 data are in
[`comparison_benchmark.csv`](assets/comparison_benchmark.csv).

![Runtime comparison of SeqFold.jl and seqfold](assets/comparison_benchmark.png)

SeqFold.jl 0.10.0 is faster than both `seqfold` versions for `tm` at every
measured length and for `fold` from 5 nt upward; 0.10.2 is the closest
competitor.

| Comparison | Length | Result |
|---|---:|---|
| `SeqFold.jl` 0.10.0 vs 0.4.0 `fold` | 80 nt | 22.5× faster (0.693 ms vs 15.60 ms) |
| `SeqFold.jl` 0.10.0 vs 0.4.0 `fold` | 160 nt | 36.9× faster (6.31 ms vs 232.74 ms) |
| `SeqFold.jl` 0.10.0 vs 0.4.0 `tm` | 160 nt | 20.1× faster (0.000365 ms vs 0.00734 ms) |

Benchmark protocols and optimization results are in `test/benchmarks/`;
additional diagnostics are [peak RSS](https://github.com/phlaster/SeqFold.jl/blob/master/test/benchmarks/peak_rss.md)
and [batch scaling](https://github.com/phlaster/SeqFold.jl/blob/master/test/benchmarks/batch_scaling.md).

### Long RNA per-call

Representative extended ArchiveII sequences, median of three warmed `fold`
calls (scripts:
[`measure_long_rna.jl`](https://github.com/phlaster/SeqFold.jl/blob/master/test/benchmarks/measure_long_rna.jl),
[`measure_archiveii_runtime.jl`](https://github.com/phlaster/SeqFold.jl/blob/master/test/benchmarks/measure_archiveii_runtime.jl)):

| Length | SeqFold.jl | `seqfold` 0.10.2 |
|---:|---:|---:|
| 173 nt | 8.12 ms | 15.05 ms |
| 210 nt | 16.29 ms | 26.94 ms |
| 250 nt | 32.18 ms | 49.34 ms |
| 299 nt | 54.48 ms | 78.96 ms |
| 320 nt | 76.33 ms | 102.63 ms |
| 350 nt | 90.42 ms | 125.92 ms |
| 397 nt | 136.75 ms | 190.80 ms |
| 446 nt | 225.07 ms | 292.62 ms |
| 512 nt | 382.36 ms | 460.72 ms |

## Implementation differences

- Iterative Zuker-style DP with typed workspaces, compact `isbits` DP caches,
  direct triangular indexing and encoded lookup tables.
- Pre-filtered internal-loop candidate lists per sequence and hoisted outer-pair
  energy terms for long RNA.
- Independent primary-source gold validation for constants, `Tm` and
  ArchiveII structure.
- `tm` exposes Na⁺, K⁺, Tris, Mg²⁺, dNTP and strand-concentration controls;
  `fold`/`dg` provide opt-in DNA monovalent salt correction.
- Batch entry points (`tm_batch`, `dg_batch`, `fold_batch`, `batch!`) reuse
  workspaces; `DePPA.jl` builds downstream primer/IUPAC functionality on this API.
