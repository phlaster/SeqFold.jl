# Long-RNA folding benchmark

Scripts:
- `test/benchmarks/measure_long_rna.jl` — representative extended ArchiveII
  sequences nearest to lengths 173–512 nt, median of 3 warmed per-call `fold`
  runs plus one-call allocation.
- `test/benchmarks/measure_archiveii_runtime.jl` — total warm runtime (median of
  3 runs) on Routine 80, Heavy 125 and Extended 234 ArchiveII subsets.

Protocol: Julia 1.13.5, single thread, `--startup-file=no`, GC before each
timed run, interpreter startup and JIT excluded by warm-up. `seqfold 0.10.2`
comparison uses Python 3.12 / its Rust core with the same subsets and
sequences, median of 3 warmed runs after warm-up.

ArchiveII total `fold` runtime:

| Subset | n | SeqFold.jl | `seqfold` 0.10.2 |
|---|---:|---:|---:|
| Routine 80-RNA | 80 | 0.132 s | 0.342 s |
| Heavy 125-RNA | 125 | 1.174 s | 2.033 s |
| Extended 234-RNA | 234 | 15.602 s | 21.769 s |

Long per-call `fold` runtime (selected extended ArchiveII RNA):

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

Pre-optimization profile on the selected long RNAs showed `_v_core!` ~66% and
`_w_core!` ~33% of time; the main repeated work was internal-loop candidate
filtering and energy setup in `_v_core!`. The optimization pre-filters the
inner-pair conditions once per sequence, hoists outer-pair closure/mismatch
terms, indexes DP caches directly through row offsets, defers branch-buffer
acquisition in `_w_core!`, and uses a fast `_stack_internal4` path there.
Exact `fold`/`dg`/`dot_bracket` outputs were checked against 472 saved references
(ArchiveII Routine/Heavy/Extended, random DNA/RNA and salt cases).
