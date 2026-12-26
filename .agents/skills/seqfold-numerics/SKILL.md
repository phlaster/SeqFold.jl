---
name: seqfold-numerics
description: Use when changing SeqFold.jl thermodynamic calculations, energy tables, salt correction, folding recurrences or their reference-value tests.
---

# Numerical and scientific contracts (SeqFold.jl)

SeqFold implements Zuker-style folding with nearest-neighbour thermodynamics.
The numbers are the product, so treat them as a contract.

## Sources of truth

- DNA energies: SantaLucia & Hicks 2004; RNA energies: Turner 2004 (NNDB
  Turner 2004 parameter tables, Mathews et al. 2004).
- Salt correction: `tm` uses Owczarzy 2004/2008; `fold`/`dg` DNA monovalent salt
  correction uses SantaLucia & Hicks 2004, Eqs. 4–5 (see
  `docs/notes/salt_correction_spec.md`); default folding remains 1 M NaCl and
  explicit RNA salt conditions are unsupported.
- `docs/src/citations.md` and the README list the authoritative references.
- Independent gold base: `test/gold/` (built from published primary sources,
  not from `seqfold.py` or Biopython). Start with `test/gold/README.md` for
  provenance and standalone check commands; `test/gold/BASELINE.md` records
  current metrics, tolerances and known gaps. Prefer this over
  cross-implementation comparisons.
- Secondary cross-check only: Python `seqfold` (the package this one
  reimplements) and Biopython `Bio.SeqUtils.MeltingTemp.Tm_NN`.

## Rules for changes

1. Never adjust a table entry, coefficient or recurrence to make a test pass.
   Find the reference value or derive the correction, then justify it.
2. Never silently relax a tolerance in `test/runtests.jl`. If a tolerance must
   change, state the old and new numbers, the affected sequences and why the new
   bound is correct.
3. Keep existing reference sets intact: the `tm` test cases (Owczarzy/Biopython
   values per Mg concentration), the UNAFold `ΔG` sets for DNA and RNA with their
   documented percentage allowances, and the structure/dot-bracket expectations.
4. Changes to `fold`, `dg`, `_stack`, `_hairpin`, `_bulge`, `_internal_loop`,
   `_multi_branch` or `_traceback` require: reference-value tests, a regression
   check on at least one multi-branch structure, and a benchmark run if the hot
   path changed.
5. Unit consistency: temperatures are Celsius at the API boundary and Kelvin
   inside; concentrations are mM at the API; `ΔG` is kcal/mol. Do not change
   units silently.
6. `tm` caching (`tm_cache`, `dg_cache`, `gc_cache`) must agree with the direct
   call within the tolerances the tests already assert — verify both caches when
   touching either implementation.
7. After changing constants, salt equations or folding recurrences/parameters,
   run the full `Pkg.test()` (which runs the gold checks automatically) and
   report before/after metrics from `test/gold/BASELINE.md`; update
   `BASELINE.md` (and extraction notes) in the same commit when coverage or
   baseline metrics change. Never adjust gold data, expectations or regression
   floors to hide a regression.
8. Gold checks are layered: strict Layer-1 constant checks and salt-correction
   checks are literature contracts, while experimental Tm and ArchiveII
   structural metrics are statistical baselines with documented regression
   floors. Do not change these contracts without primary-source justification.

## Verification

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
julia --startup-file=no --project=. test/gold/<layer>/checks/<check>.jl
# heavy standalone benchmark only when hot paths changed (see microbenchmark skill)
```

Report: which reference sets were exercised, observed vs expected values, and
any intentional deviation with its literature justification.
