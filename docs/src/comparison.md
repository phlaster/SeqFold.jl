# Comparison with `seqfold`

`SeqFold.jl` started from the algorithmic ideas of the Python
[`seqfold`](https://github.com/Lattice-Automation/seqfold) project and now
maintains an independent thermodynamic model, folding core and validation base.
Python `seqfold` is used as a secondary accuracy/runtime comparison, not as an
oracle.

## Validation base

SeqFold.jl is validated against published primary sources, independently of
`seqfold.py`/Biopython outputs:

- NNDB Turner 2004 RNA tables and SantaLucia & Hicks (2004) DNA tables
  (including the supplemental tables);
- SantaLucia & Peyret (2001) DNA terminal mismatches (with the documented
  `GG/CG` Table 1 correction);
- experimental `Tm` datasets from Owczarzy et al. (2004, 2008) and Bommarito
  et al. (2000) overhang/core duplexes;
- ArchiveII structural benchmarks (Sloma & Mathews, 2016) at three scales.

The current datasets, metrics and regression floors are in
[`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md)
and [Validation and gold baseline](validation.md); details are on
[Melting Temperature](tm.md) and [Sequence Folding](fold.md).

## Structural accuracy (ArchiveII)

Mean sensitivity / PPV / F1 on accepted reference structures; Python `seqfold`
0.10.2 uses the same sequence subsets on the same machine.

| Subset | n | SeqFold.jl sens / PPV / F1 | seqfold 0.10.2 sens / PPV / F1 |
|---|---:|---|---|
| Routine 80-RNA | 80 | **0.465 / 0.565 / 0.506** | 0.387 / 0.433 / 0.407 |
| Heavy 125-RNA | 125 | **0.405 / 0.478 / 0.433** | 0.352 / 0.377 / 0.360 |
| Extended 234-RNA | 234 | **0.327 / 0.388 / 0.352** | 0.268 / 0.285 / 0.275 |

The routine 80-RNA subset has regression floors sensitivity/PPV/F1 ≥ 0.30; the
extended subset floors are ≥ 0.28/0.28/0.25. Extended is a standalone
regression benchmark, not part of `Pkg.test()`.

## Runtime

Representative wall-clock measurements after warm-up (interpreter startup
excluded; single runs, so values are order-of-magnitude evidence, not a
reproducible benchmark):

| Subset | SeqFold.jl | Python `seqfold` 0.10.2 | Python `seqfold` 0.9.0 |
|---|---:|---:|---:|
| Routine 80-RNA | **~0.21 s** | ~0.34 s | ~43.4 s |
| Heavy 125-RNA | **~1.96 s** | ~2.00 s | not measured |
| Extended 234-RNA | ~29.4 s | **~21.3 s** | not measured |

SeqFold.jl is faster on the short and heavy subsets; Python `seqfold` 0.10.2
is faster on the extended long-family subset. Exact values depend on CPU,
Julia/Python versions; use these tables as qualitative runtime context.

## Per-call microbenchmark

Per-call runtime on random DNA sequences (5–160 nt) measured with
[Chairmarks.jl](https://github.com/oxinabox/Chairmarks.jl) on Julia 1.13.5:
100 random sequences per length, 2 s sampling, median reported. The
`SeqFold.jl` 0.4.0 baseline and 0.9.0 curve are plotted against Python
`seqfold` 0.9.0/0.10.2 on Python 3.12 (per-call wall-clock after warm-up).
0.7.0 and 0.8.0 are omitted; the four plotted curves are 0.4.0, 0.9.0 and the
two Python versions. Points are medians on log-log axes; mean/median/p90 data
and the plot are in
[`comparison_benchmark.csv`](assets/comparison_benchmark.csv) and
[`comparison_benchmark.png`](assets/comparison_benchmark.png).

SeqFold.jl 0.9.0 is faster than both Python versions for `tm` at every
measured length and for `fold` from 5 nt upward; 0.10.2 is the closest
competitor. Against 0.4.0, 0.9.0 `fold` is ~19.1× faster at 80 nt
(0.819 ms vs 15.60 ms) and ~28.1× faster at 160 nt (8.27 ms vs 232.74 ms);
`tm` at 160 nt is ~20.4× faster (0.000360 ms vs 0.00734 ms). Benchmark
protocols and optimization results are in `test/benchmarks/`.

## Implementation differences

- Iterative Zuker-style DP with typed workspaces, compact `isbits` DP caches
  and encoded lookup tables.
- Independent primary-source gold validation for constants, `Tm` and
  ArchiveII structure (see the links above).
- `tm` exposes Na⁺, K⁺, Tris, Mg²⁺, dNTP and strand-concentration controls;
  `fold`/`dg`/`dg_cache` provide opt-in DNA monovalent salt correction.
- Batch entry points (`tm_batch`, `dg_batch`, `fold_batch`, `batch!`) reuse
  workspaces; `DePPA.jl` builds downstream primer/IUPAC functionality on this
  API.
