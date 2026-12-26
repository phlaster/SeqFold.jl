# Default-path impact of folding salt correction

Branch: `feat/fold-salt-correction` (based on `dev` at `246599c`).

Purpose: verify that the opt-in `salt` keyword does not change the default
path's allocations or cause a performance regression.

- Protocol: Chairmarks `@be f() seconds=2.0`; 100 deterministic random
  sequences per length/molecule (`MersenneTwister(12345)`); lengths 5, 40,
  160 nt; DNA `ACGT` and RNA `ACGU`; operations `fold(seq)`, `dg(seq)`,
  `SeqFold.dg_cache(seq)` with default `salt=nothing`.
- `alloc_bytes`: `@allocated` for one call after `GC.gc()` on the first
  sequence of each length/molecule group.
- Baseline: `dev` at `246599c`; After: current branch.
- Data: `test/benchmarks/salt_correction_default_impact.csv`.

Result: allocations are identical for every measured `(length, molecule,
operation)` pair (e.g. 160 nt DNA `fold`: 858 032 B before/after; 160 nt DNA
`dg_cache`: 1 050 952 B before/after). No default-path performance regression
was observed in these samples; the after medians were equal or lower within
run-to-run noise (e.g. 160 nt DNA `fold`: 9.41 ms → 8.63 ms; 160 nt RNA
`fold`: 10.77 ms → 9.80 ms). The default path skips the salt correction branch
because `salt_dg_step == 0.0`.
