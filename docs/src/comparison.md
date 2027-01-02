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

Per-call runtime on random DNA sequences (5–640 nt) measured with
[Chairmarks.jl](https://github.com/oxinabox/Chairmarks.jl) on Julia 1.13.5:
100 random sequences per length, 2 s sampling (10 s for 320 nt and 20 s for
640 nt), 2.5–97.5% quantile bands. `seqfold` 0.10.2 was measured on Python
3.12 with one timed call per sequence after warm-up, 100 sequences per length.
The plot compares the latest versions only; shaded bands show the 95% quantile
interval, and the CSV contains mean/median/p90/p025/p975 values in
[`comparison_benchmark.csv`](assets/comparison_benchmark.csv).

![Runtime comparison of SeqFold.jl and seqfold](assets/comparison_benchmark.png)

SeqFold.jl 1.2.0 is faster than `seqfold` 0.10.2 for both `tm` and `fold`
across all measured lengths; the `fold` advantage narrows with length.

| Operation | Length | SeqFold.jl 1.2.0 | `seqfold` 0.10.2 | Speedup |
|---|---:|---:|---:|---:|
| `fold` | 80 nt | 0.681 ms | 2.594 ms | 3.8× |
| `fold` | 160 nt | 6.352 ms | 13.314 ms | 2.1× |
| `fold` | 320 nt | 64.291 ms | 95.344 ms | 1.48× |
| `fold` | 640 nt | 640.779 ms | 824.566 ms | 1.29× |
| `tm` | 80 nt | 0.000192 ms | 0.00539 ms | 28.1× |
| `tm` | 160 nt | 0.000359 ms | 0.00855 ms | 23.8× |
| `tm` | 320 nt | 0.000709 ms | 0.0171 ms | 24.2× |
| `tm` | 640 nt | 0.00313 ms | 0.0337 ms | 10.7× |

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
- Independent primary-source gold validation for constants, `Tm`, ArchiveII
  structure, and ionic RNA hairpin observations (Kuznetsov et al. 2008).
- `tm` exposes Na⁺, K⁺, Tris, Mg²⁺, dNTP and strand-concentration controls;
  `fold`/`dg` provide opt-in DNA monovalent `salt` correction and opt-in
  ionic `conditions` (`FoldingConditions`/`MeltingConditions`) with the
  Tan & Chen (2008) Na⁺/Mg²⁺/mixed hairpin-loop correction and free-Mg²⁺
  dNTP chelation (bulge/internal, helix Mg²⁺ and direct dNTP/Tris folding are
  documented limitations).
- Batch entry points (`tm_batch`, `dg_batch`, `fold_batch`, `batch!`) reuse
  workspaces configured with `salt` or ionic `conditions`.
