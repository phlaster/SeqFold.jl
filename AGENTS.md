# SeqFold.jl — agent instructions

## Scope

- Work only inside this repository, except under the suite cross-repo protocol
  (`julia-package-suite` skill) for a task that spans `DePPA.jl` or another
  suite package.
- Do not push, tag, register a release, or change `[compat]`, dependencies or CI
  without explicit user approval.
- Check `git status` before editing; do not touch unrelated untracked files.
- SeqFold is dependency-free: only the Julia standard library (verify against
  `[deps]` in `Project.toml`). Never add third-party packages to `[deps]`.
  Primer/IUPAC and other downstream concerns belong to separate projects, not
  here.

## Module roles

Structure is derived from the repository, never stored here. Use the global
`julia-repo-map` skill (`scripts/repo_map.jl <repo root> --short`) for the live
module order, public surface, tests and docstring audit. Fallback without Julia:
`git ls-files 'src/**' 'ext/**' 'test/**'` plus
`grep -hE '^(export|public) ' -r src/`.

Module roles (the part that names alone do not tell you):

- `src/types.jl` — core types (`Energies`, `FoldResult`, `FoldElement`,
  `FoldElementKind`, `MeltingConditions`), presets, and their `Base.show` methods.
- `src/tm.jl` — melting temperature, salt correction and Tm condition cache.
- `src/fold_context.jl` — shared `FoldThermoContext` (temperature-scaled energy
  LUTs), per-sequence `FoldScratch`/`SeqData` and sequence metadata.
- `src/fold_energy.jl` — energy functions for stacks, hairpins, bulges and
  internal loops.
- `src/fold_dp.jl` — iterative W/V cache fill, multibranch-loop energy and
  traceback.
- `src/fold.jl` — public folding API: `fold`/`dg`/`dot_bracket`.
- `src/dna.jl`, `src/rna.jl` — nearest-neighbour energy tables and lookup helpers.
- `src/utils.jl` — input parsing/validation, complement/revcomp/GC helpers.
- `test/` — Aqua, JET and the numerical/structural suites; `test/runtests.jl`
  orchestrates separate files with the suites; the heavy standalone benchmark
  is not a routine check (see the local `microbenchmark` skill).
- `docs/` — Documenter pages; `docs/make.jl` defines modules and `checkdocs`.

If a path or role here disagrees with the code, the code wins: rely on the
repository and fix this file in the same commit.

## Architectural invariants

- SeqFold is the independent thermodynamic engine. Degenerate-oligo aggregation
  and primer construction belong to separate downstream projects; do not import
  those concerns back into SeqFold.
- Energy tables, salt formulas and recurrence logic are a scientific contract.
  Never tune code to make a test pass and never silently change expected values.
  Justify changes against the cited literature, the Python `seqfold` reference or
  Biopython `Tm_NN`, using the tolerances already present in the tests.
- Keep the public API stable within semver: same signatures, return types and
  documented error types (`ArgumentError`, `DomainError`, `DimensionMismatch`).
- New helpers stay internal unless deliberately made `export`/`public`.

## Gold verification base

- `test/gold/` is an independent gold base built from published primary sources,
  not from `seqfold.py` or Biopython. `test/gold/README.md` documents provenance
  and commands; `test/gold/BASELINE.md` records current metrics and gaps.
- Never edit gold data, constants, tolerances or regression floors merely to
  make a change pass. A scientific model change runs the full gate and reports
  before/after metrics against `BASELINE.md`; details are in the local
  `seqfold-numerics` skill.

## Verification extras

- Full `Pkg.test()` after any source or test change; Aqua and JET are gates.
- Gold gate for a scientific model change: `bash test/gold/pre_release_check.sh`
  plus `BASELINE.md` comparison as described in `seqfold-numerics`.
- New behaviour gets positive, boundary and error-path tests; scientific maths
  gets reference-value tests. Check `Manifest*.toml` was not rewritten and
  report what was run and what remains unverified.
- External Python/R interop is covered by the local `interop-check` skill.

## Benchmarks

The runtime comparison chart tracks baseline-to-latest performance; label the
current curve from `Project.toml`, do not add duplicate curves when algorithms
are unchanged, and follow the local `microbenchmark` skill for protocol, scripts
and committed artifacts.

## CLI entry point

No console entry point exists yet. Before adding one, inspect the actual
terminal-app API in the installed Julia and in the supported `[compat]` range —
do not assume names or behaviour — and agree with the user on any minimum-version
change before writing code.

## Release extras

Follow the global `release` skill plus:

- before proposing a merge into `dev`, follow the local `merge-decision` skill
  (advisory; do not propose the merge when it recommends hold/revise);
- branch invariants: `master` receives no direct commits, stays an ancestor of
  `dev`, and is updated only by `git merge --ff-only dev`; if they diverge, stop
  and reconcile before continuing (force-with-lease only with explicit approval);
- release includes the gold gate, benchmark chart refresh
  (`microbenchmark`), and public API/breakage report for downstream packages;
- registration comments follow the global `release-registration` skill and are
  printed for the user to post manually.

## Shared instructions

Common rules live in the global skills `julia-quality`, `coverage-95`,
`docs-repl`, `julia-repo-map`, `release`, `release-registration`,
`github-project`, and `julia-package-suite` (cross-repo protocol); they are not
repeated here. Local skills: `seqfold-numerics`, `microbenchmark`,
`interop-check`, `merge-decision`.
