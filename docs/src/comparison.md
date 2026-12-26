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

Wall-clock median of three runs after warm-up (interpreter startup excluded;
single-machine order-of-magnitude measurements, not a reproducible benchmark):

| Subset | SeqFold.jl | `seqfold` 0.10.2 |
|---|---:|---:|
| Routine 80-RNA | 0.26 s | 0.38 s |
| Heavy 125-RNA | 2.74 s | 2.13 s |
| Extended 234-RNA | 36.9 s | 23.7 s |

SeqFold.jl is faster on the short subset and slower on heavy/extended; values
depend on CPU and runtime versions.

## Per-call microbenchmark

Per-call runtime on random DNA sequences (5–160 nt) measured with
[Chairmarks.jl](https://github.com/oxinabox/Chairmarks.jl) on Julia 1.13.5:
100 random sequences per length, 2 s sampling, median reported. The plot
compares `SeqFold.jl` 0.9.0 and the pure-Julia 0.4.0 baseline with `seqfold`
0.9.0/0.10.2 on Python 3.12 (per-call wall-clock after warm-up). Points are
medians on log-log axes; mean/median/p90 data are in
[`comparison_benchmark.csv`](assets/comparison_benchmark.csv).

![Runtime comparison of SeqFold.jl and seqfold](assets/comparison_benchmark.png)

SeqFold.jl 0.9.0 is faster than both `seqfold` versions for `tm` at every
measured length and for `fold` from 5 nt upward; 0.10.2 is the closest
competitor.

| Comparison | Length | Result |
|---|---:|---|
| `SeqFold.jl` 0.9.0 vs 0.4.0 `fold` | 80 nt | 19.1× faster (0.819 ms vs 15.60 ms) |
| `SeqFold.jl` 0.9.0 vs 0.4.0 `fold` | 160 nt | 28.1× faster (8.27 ms vs 232.74 ms) |
| `SeqFold.jl` 0.9.0 vs 0.4.0 `tm` | 160 nt | 20.4× faster (0.000360 ms vs 0.00734 ms) |

Benchmark protocols and optimization results are in `test/benchmarks/`;
additional diagnostics are [peak RSS](https://github.com/phlaster/SeqFold.jl/blob/master/test/benchmarks/peak_rss.md)
and [batch scaling](https://github.com/phlaster/SeqFold.jl/blob/master/test/benchmarks/batch_scaling.md).

## Implementation differences

- Iterative Zuker-style DP with typed workspaces, compact `isbits` DP caches
  and encoded lookup tables.
- Independent primary-source gold validation for constants, `Tm` and
  ArchiveII structure.
- `tm` exposes Na⁺, K⁺, Tris, Mg²⁺, dNTP and strand-concentration controls;
  `fold`/`dg`/`dg_cache` provide opt-in DNA monovalent salt correction.
- Batch entry points (`tm_batch`, `dg_batch`, `fold_batch`, `batch!`) reuse
  workspaces; `DePPA.jl` builds downstream primer/IUPAC functionality on this API.
