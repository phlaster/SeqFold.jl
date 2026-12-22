---
name: coverage-95
description: Use when raising test coverage of a Julia package toward 95%+ or investigating uncovered code, without gaming coverage metrics.
---

# Coverage workflow (Julia packages)

1. Run the test suite with coverage enabled:
   `julia --startup-file=no --project=. -e 'using Pkg; Pkg.test(; coverage=true)'`.
   This leaves per-file coverage artifacts (`src/*.jl.*.cov`, or similarly
   named `.cov` files) in the package tree. Find them with
   `find . -name '*.jl.*.cov' -o -name '*.cov'` and remove stale ones before
   rerunning; do not commit them.
2. Inspect uncovered lines and branches per source file. If `Coverage.jl` or
   `CoverageTools` is available in a scratch environment, use it to parse the
   `.cov` files; otherwise read the `.cov` file directly (covered lines are
   prefixed counts, `0` means uncovered). If a package's coverage setup differs
   (CI-only upload, custom tooling), confirm the exact local command first
   rather than inventing one. You may install coverage tooling only in a
   scratch/temporary environment, never in the package's `Project.toml` deps
   without approval. Priorities: code you just changed, public API paths,
   error/validation branches, extension or fallback paths.
3. Add behaviour tests, not line-hitters:
   - positive path with a meaningful assertion;
   - boundary values (empty, single element, maximum size);
   - invalid input through `@test_throws` for the documented error type;
   - regression test reproducing the bug before the fix.
4. Do not raise the number by cheating: no assertion-free tests, no deleted or
   skipped tests, no relaxed tolerances, no excluded source files, no disabling
   Aqua/JET, no dead-code additions.
5. Distinguish real gaps from unreachable boilerplate; justify anything left
   uncovered.
6. Re-run the full suite (not a subset) and report measured coverage and the
   remaining gaps honestly. Do not change CI coverage settings without explicit
   user approval.
7. Keep tests deterministic and offline: seeded RNG, no network calls, no
   unbounded subprocesses; any external tool use gets an explicit timeout.

## Reporting coverage honestly

- Never quote locally computed coverage percentages in release notes, docs or
  commit messages. Local `Pkg.test(coverage=true)` aggregates are unreliable:
  stale `*.cov` files from earlier runs accumulate and get double-counted, and
  pure-`const` files (`dna.jl`, `rna.jl`, `rna_internal_tables.jl`,
  `SeqFold.jl`) never produce `.cov` files at all.
- Quote only coverage numbers reported by the CI/codecov deployment itself.
- Remember `.cov` artifacts are local scratch output: do not commit them.
