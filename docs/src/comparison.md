# Comparison with `seqfold`

`SeqFold.jl` originated from the Python
[`seqfold`](https://github.com/Lattice-Automation/seqfold) project, but the
thermodynamic model, folding core and validation base are now developed
independently. This page records the evidence behind the comparison claims.

## Genesis and relation to `seqfold`

`SeqFold.jl` began as a port of the ideas and algorithmic foundations of the
Python [`seqfold`](https://github.com/Lattice-Automation/seqfold) library, but
it has since outgrown that origin. The folding core and thermodynamic model are
now developed independently against an external gold-validation base (NNDB
Turner 2004, SantaLucia 2004, Owczarzy 2004/2008). It is no longer a port of an
algorithm, but an independent scientific library intended to be extended and
embedded in downstream bioinformatics software. In accuracy it surpasses the
original implementation on the structural benchmarks, and it delivers high
performance — faster than Python `seqfold` 0.10.2 on the short and heavy
benchmark subsets and broadly comparable across sequence lengths, while
substantially faster than the original `seqfold` 0.9.0 package.

## Validation base

Unlike the original implementation, SeqFold.jl is checked against an
independently extracted gold base built from published primary sources:

- NNDB Turner 2004 RNA tables (12,413 parameter entries checked, including
  special hairpins, internal loops, multibranch initiation and coaxial-stacking
  parameters);
- SantaLucia & Hicks (2004) DNA tables (including supplemental Table S1);
- SantaLucia & Peyret (2001) DNA terminal mismatches;
- experimental melting-temperature datasets from Owczarzy et al. (2004, 2008);
- ArchiveII structural benchmarks (Sloma & Mathews, 2016) at three scales.

The gold checks and current baseline metrics are described in the repository's
[`test/gold/BASELINE.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/BASELINE.md)
and [`test/gold/README.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/gold/README.md),
mirrored in [Validation and gold baseline](validation.md), with Layer 2
details on [Melting Temperature](tm.md) and Layer 3 details on
[Sequence Folding](fold.md). They are not tuned against `seqfold.py`; the Python
package is used only as a secondary comparison point for accuracy and runtime.

## Structural accuracy (ArchiveII benchmark)

Mean sensitivity / PPV / F1 on accepted reference structures. The comparison
against Python `seqfold` 0.10.2 uses the same sequence subsets on the same
machine.

### 80-RNA subset

25 tRNA ≤90 nt, 25 5S rRNA ≤125 nt, 25 SRP ≤120 nt, 5 16S rRNA ≤140 nt.

| Implementation | sensitivity | PPV | F1 |
|---|---:|---:|---:|
| SeqFold.jl | **0.465** | **0.565** | **0.506** |
| Python `seqfold` 0.10.2 | 0.387 | 0.433 | 0.407 |

### Heavy 125-RNA subset

The 80-RNA subset plus representatives from longer families (SRP, RNaseP,
tmRNA, 16S, 23S, group I intron, telomerase).

| Implementation | sensitivity | PPV | F1 |
|---|---:|---:|---:|
| SeqFold.jl | **0.405** | **0.478** | **0.433** |
| Python `seqfold` 0.10.2 | 0.352 | 0.377 | 0.360 |

### Extended 234-RNA subset

A deterministic length-stratified sample covering all nine standard ArchiveII
families. This standalone benchmark is intended for detecting long-RNA
regressions and is not part of the routine test gate.

| Implementation | sensitivity | PPV | F1 |
|---|---:|---:|---:|
| SeqFold.jl | **0.327** | **0.388** | **0.352** |
| Python `seqfold` 0.10.2 | 0.268 | 0.285 | 0.275 |

Routine regression floors for the 80-RNA gate are mean sensitivity, PPV and
F1 ≥ 0.30. The extended benchmark has documented floors
sensitivity/PPV/F1 ≥ 0.28/0.28/0.25.

## Runtime comparison

Representative same-machine wall-clock measurements of the folding loop after
warm-up (interpreter startup excluded; single runs are shown, so small
run-to-run variation is expected). The Python implementation includes its
Python package wrapper overhead.

| Subset | SeqFold.jl | Python `seqfold` 0.10.2 | Python `seqfold` 0.9.0 |
|---|---:|---:|---:|
| 80 RNA | **~0.21 s** | ~0.34 s | ~43.4 s |
| Heavy 125 RNA | **~1.96 s** | ~2.00 s | not measured |
| Extended 234 RNA | ~29.4 s | **~21.3 s** | not measured |

For the short subset SeqFold.jl is roughly 1.5–1.6× faster than Python
`seqfold` 0.10.2 and about two orders of magnitude faster than the original
Python `seqfold` 0.9.0 implementation. On the heavy subset runtime is at parity
with `seqfold` 0.10.2. On the extended long-family subset `seqfold` 0.10.2 is
faster in this measurement (~21 s vs ~29 s), while SeqFold.jl remains faster on
the short and heavy subsets.
The exact numbers depend on CPU, Julia version and Python package version; use
these tables as order-of-magnitude evidence rather than fixed benchmarks.

## Per-call microbenchmark

The chart below compares per-call runtime on random DNA sequences of lengths
5, 10, 20, 40, 80 and 160 nt, using the same sequences for all implementations.
`SeqFold.jl` 0.8.0 and 0.4.0 were measured on Julia 1.13.5 with
[Chairmarks.jl](https://github.com/oxinabox/Chairmarks.jl): each benchmark
used 100 random sequences and collected samples for 2 seconds per benchmark.
The 0.4.0 baseline cycles through the sequences with per-call timing; the
current 0.8.0 curve measures a 100-sequence `tm_batch`/`fold_batch` call with
`ntasks=1` (one thread) and reports the median per-sequence time. Python
`seqfold` 0.10.2 and `seqfold` 0.9.0 were measured on Python 3.12 with per-call
wall-clock timing after warm-up. The 0.8.0 curve is the current code; 0.7.0 is
omitted so the chart keeps four curves (0.4.0 baseline, 0.8.0, and two seqfold
versions).
Points show the median time per call on a log-log scale. The median is used
instead of the mean because per-call times are right-skewed: a few unusually
slow calls (for example GC pauses) pull the mean up even though most calls
are fast. The underlying mean/median/p90 data are available in
[`comparison_benchmark.csv`](assets/comparison_benchmark.csv).

![Runtime comparison of SeqFold.jl and seqfold](assets/comparison_benchmark.png)

SeqFold.jl 0.8.0 is faster than both `seqfold` 0.10.2 and 0.9.0 for `tm` at
every measured length, and for `fold` from 5 nt upward; `seqfold` 0.10.2
remains the closest competitor, while the advantage over `seqfold` 0.9.0 grows
rapidly with length. Against SeqFold.jl 0.4.0 (light purple), the released
0.8.0 `fold` curve is about 9.8× faster at 80 nt (1.59 ms vs 15.60 ms per
sequence) and about 10.8× faster at 160 nt (21.51 ms vs 232.74 ms). `tm` is
essentially unchanged between 0.4.0 and 0.8.0 (for example 0.00736 ms vs
0.00734 ms at 160 nt).

The chart and CSV retain the released 0.8.0 measurements. The unreleased
`feat/fold-dg-optimization` branch replaces per-cell `FoldElement` DP caches
with compact `DPState` cells, adds an energy-only `dg_cache` fast path, and
encodes hot-path hairpin/terminal-mismatch lookups. In the single-call
`test/benchmarks/fold_dg_optimization.md` protocol (2 s Chairmarks, 100 random
sequences per length), median `fold` is 0.934 ms (DNA) and 1.005 ms (RNA) at
80 nt, and 9.46 ms (DNA) and 10.60 ms (RNA) at 160 nt — about 16.7× and 24.6×
faster than 0.4.0 for DNA at those lengths; `dg_cache` at 160 nt improves from
30.20 ms to 10.62 ms for DNA and from 21.03 ms to 11.76 ms for RNA. The full
before/after CSV and protocol are committed under `test/benchmarks/`.

## What changed compared with `seqfold.py`

- The folding DP was re-engineered around an iterative core with typed
  workspaces, compact lookup tables and fast paths for common loop shapes.
- Thermodynamic tables were independently extracted and verified against
  primary literature; RNA parameters follow NNDB Turner 2004 and the RNA
  multibranch/bulge/stacking diagnostics are documented in the gold base.
- Melting-temperature calculations expose fine-grained buffer control
  (Na⁺, K⁺, Mg²⁺, Tris, dNTPs, oligomer concentrations) and are validated
  against experimental Tm datasets.
- The Julia API is type-stable and extensible; `DePPA.jl` adds PCR primer
  construction and degenerate IUPAC support.

The original `seqfold` remains a valuable reference implementation and provided
the starting point for this work. SeqFold.jl is an independent package that
aims to carry those algorithmic ideas further within the Julia bioinformatics
ecosystem.
