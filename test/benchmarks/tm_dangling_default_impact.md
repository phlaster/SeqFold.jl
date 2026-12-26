# Default-path impact of tm dangling-end support

Branch: `feat/tm-dangling-ends` (based on `dev` at `41f84ca`).

Purpose: verify that adding the opt-in `overhangs` keyword does not change the
default equal-length `tm`/`tm_cache` allocations or introduce a performance
regression.

- Protocol: Chairmarks `@be f() seconds=2.0`; 100 deterministic random DNA
  sequences per length (`MersenneTwister(12345)`); lengths 5, 40, 80 nt;
  operations `tm(seq)`, `tm(seq, complement(seq))`, `SeqFold.tm_cache(seq)`
  with default `overhangs=false`.
- `alloc_bytes`: `@allocated` for one call after `GC.gc()` on the first
  sequence of each length group.
- Baseline: `dev` at `41f84ca`; After: current branch.
- Data: `test/benchmarks/tm_dangling_default_impact.csv`.

Result: allocations are identical for every measured `(length, operation)`
pair (0 B for `tm(seq)`, 64/128/224 B for `tm(seq, complement(seq))`,
2112/55696/213440 B for `tm_cache`). Medians were equal within run-to-run noise
(e.g. 80 nt `tm(seq)`: 0.199 ms -> 0.223 ms; `tm_cache`: 0.329 ms -> 0.330 ms).
The default path never enters the overhang parser or lookup code.
