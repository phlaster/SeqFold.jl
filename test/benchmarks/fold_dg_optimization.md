# Fold/dg optimization benchmark protocol

Branch: `feat/fold-dg-optimization`, based on `feat/tm-optimization`
(baseline code at `d81982b`).

- Tool: Chairmarks `@be f() seconds=2.0`, median/mean/p90 from samples.
- Inputs: 100 deterministic random sequences per length/molecule (seed `12345`);
  lengths `5, 10, 20, 35, 40, 80, 160` nt; DNA alphabet `ACGT`, RNA alphabet `ACGU`.
- Operations: `fold(seq)`, `dg(seq)`, `dg_cache(seq)` with `molecule` explicit.
- `alloc_bytes`: `@allocated` for one call after `GC.gc()` on the first sequence
  of each length/molecule (includes the full `dg_cache` matrix allocation).
- Baseline: `test/benchmarks/fold_dg_baseline.csv` (`d81982b`).
- After: `test/benchmarks/fold_dg_after.csv` (current branch).
- Peak RSS was not separately recorded; allocation counts and GC-backed
  `@allocated` measurements are reported instead.
