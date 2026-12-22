# SeqFold.jl — agent instructions

## Scope

- Work only inside this repository. Never edit a sibling checkout of `DePPA.jl`;
  the two packages are independent repositories with separate releases.
- Do not push, tag, register a release, or change `[compat]`, dependencies or CI
  without explicit user approval.
- Check `git status` before editing; do not touch unrelated untracked files.
- SeqFold is dependency-free: only the Julia standard library (verify against
  `[deps]` in `Project.toml`). Never add `DePPA`, an alignment tool or any
  third-party package to `[deps]`. Downstream integration belongs to DePPA's
  extension, not here.

## Package map

Structure is derived from the repository, never stored here. Run the
repository-local skill `.agents/skills/julia-repo-map/scripts/repo_map.jl` for
the live module order, public surface, tests and docstring audit. Fallback
without Julia: `git ls-files 'src/**' 'test/**'` plus
`grep -hE '^(export|public) ' -r src/`.

Module roles (the part that names alone do not tell you):

- `src/SeqFold.jl` — entry module: exports, `public` names, `include` order.
- `src/types.jl` — core types (`Energies`, `Structure`, `MeltingConditions`),
  presets, and their `Base.show` methods.
- `src/tm.jl` — melting temperature, salt correction, and the `tm`/`gc_cache`
  caches.
- `src/fold_context.jl` — folding workspace/`SeqData`, temperature-scaled
  energy LUTs and sequence metadata.
- `src/fold_energy.jl` — energy functions for stacks, hairpins, bulges and
  internal loops.
- `src/fold_dp.jl` — iterative W/V cache fill, multibranch-loop energy and
  traceback.
- `src/fold.jl` — public folding API: `fold`/`dg`/`dg_cache`/`dot_bracket`.
- `src/dna.jl`, `src/rna.jl` — nearest-neighbour energy tables and their lookup
  helpers.
- `src/utils.jl` — input parsing/validation, complement/revcomp/GC helpers.
- `test/` — Aqua, JET and the numerical/structural suites wired in
  `runtests.jl`. `test/benchmark.jl` is a heavy standalone script: it activates
  the global environment and installs PythonCall/Plots/CSV plus a Python
  reference. Inspect it before running; never use it as a routine check.
- `docs/` — Documenter pages; `docs/make.jl` defines the modules and
  `checkdocs`.

If a path or role here disagrees with the code, the code wins: rely on the
repository and fix this file in the same commit.

## Architectural invariants

- SeqFold is the independent thermodynamic engine. Degenerate-oligo aggregation
  lives in DePPA's `SeqFoldExt`; do not import that concern back into SeqFold.
- Energy tables, salt formulas and recurrence logic are a scientific contract.
  Never tune code to make a test pass and never silently change expected values.
  Justify changes against the cited literature, the Python `seqfold` reference or
  Biopython `Tm_NN`, using the tolerances already present in the tests.
- Keep the public API stable within semver: same signatures, return types and
  documented error types (`ArgumentError`, `DomainError`, `DimensionMismatch`).
- New helpers stay internal unless deliberately made `export`/`public`.

## Julia standards

Detailed checklists live in this repository under `.agents/skills/`
(`julia-quality`, `coverage-95`, `docs-repl`, `microbenchmark`, `interop-check`,
`release-registration`, `merge-decision`). The non-negotiables below are
authoritative and self-contained:

- Idiomatic Julia: multiple dispatch, concrete struct fields, explicit
  signatures where they are contract.
- Type-stable, allocation-aware hot paths; verify with JET, `@code_warntype`,
  `@allocated` or a dedicated benchmark before claiming a speed-up. `@inbounds`
  only with a stated, tested invariant.
- Every exported/`public` symbol has an accurate docstring; update the relevant
  `docs/src/*.md` page when public behaviour changes.
- Enum-like keyword choices (`molecule`, `conditions`, ...) accept both `Symbol`
  and `AbstractString` so Python juliacall/R JuliaCall callers can pass plain
  strings; verify with the `interop-check` skill when changing such keywords.
- User-facing types (`Structure`, `MeltingConditions`) keep readable REPL output:
  compact `show(io, x)` plus rich `show(io, ::MIME"text/plain", x)`, respecting
  `get(io, :color, false)`; keep or extend the show tests.
- Formatting: match the style of the file you edit; do not reformat untouched
  code. Check the repository for an existing formatter config before assuming
  none; adopting one is a separate, explicit decision.
- Version compatibility: read the supported Julia range from `[compat]` in
  `Project.toml` and the tested versions from the matrix in
  `.github/workflows/CI.yml` — do not rely on remembered numbers. Your local
  Julia is typically newer than CI, so a green `Pkg.test()` locally does not
  prove the package works across the supported range; verify with `juliaup` when
  unsure. Never bump `julia` compat as a side effect of a feature.

## Gold verification base

- `test/gold/` holds an independent gold base built from published primary
  sources (NNDB, papers, patents, experimental datasets), not from `seqfold.py`
  or Biopython. Start with `test/gold/README.md`; `test/gold/BASELINE.md`
  records the current metrics, tolerances, provenance and known gaps.
- `Pkg.test()` runs the gold checks automatically (`Gold parameter constants`).
  Standalone check commands and source-extraction notes live in
  `test/gold/README.md`; run the affected check directly while iterating.
- Do not edit gold data, constants, tolerances or regression floors merely to
  make a change pass. Strict Layer-1 constant checks and the salt-correction
  check are literature contracts; Tm and ArchiveII metrics are statistical
  baselines with documented regression floors.
- Any scientific model change must run full `Pkg.test()` and report before/after
  metrics against `test/gold/BASELINE.md`; update `BASELINE.md` (and extraction
  notes) in the same commit when coverage or baseline metrics change.

## Commands

Always run Julia with `--startup-file=no`, so a user `startup.jl`
(`~/.julia/config/startup.jl`: preloaded packages, env tweaks) cannot pollute
tests, doctests or — critically — timings.

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'                 # Aqua + JET + all tests
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test(; coverage=true)'   # local coverage run
julia --startup-file=no --project=. -e 'using SeqFold; @show tm("GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT"); @show dg("ACGTACGTAC")'
```

Docs and doctests (same shape as CI):

```bash
julia --startup-file=no --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'
julia --startup-file=no --project=docs docs/make.jl
julia --startup-file=no --project=docs -e 'using Documenter: DocMeta, doctest; using SeqFold; DocMeta.setdocmeta!(SeqFold, :DocTestSetup, :(using SeqFold); recursive=true); doctest(SeqFold)'
```

## Verification before reporting

- Run the full `Pkg.test()` after any source or test change; Aqua and JET are
  gates, not optional checks. Do not skip, weaken or delete tests to reach green.
- New behaviour gets positive, boundary and error-path tests; scientific maths
  gets reference-value tests.
- After `Pkg` operations, check that any `Manifest*.toml` file was not rewritten
  unintentionally.
- Never quote locally computed coverage percentages in release notes, docs or
  commit messages. Local `Pkg.test(coverage=true)` aggregates are unreliable:
  stale `*.cov` files from earlier runs accumulate and get double-counted, and
  pure-`const` files (`dna.jl`, `rna.jl`, `rna_internal_tables.jl`,
  `SeqFold.jl`) never produce `.cov` files at all. Quote only coverage numbers
  reported by the CI/codecov deployment itself.
- Report exactly what was run and what remains unverified.

## Benchmark charts

- The runtime comparison chart tracks SeqFold.jl performance from 0.4.0 to the
  latest release. Label the current curve with the latest released version
  (read it from `Project.toml`), not the version at which the numbers were
  first measured.
- When a release changes no folding algorithms (e.g. 0.5.0 → 0.6.0), do not
  add a duplicate curve: keep the existing measurements under the latest
  version label and note the no-algorithm-change fact in the chart text.
- Julia curves are measured with Chairmarks.jl, never with ad-hoc wall-clock
  loops. Install Chairmarks in a scratch environment under `/tmp` (e.g.
  `Pkg.develop` the repo or a local clone at the tagged release) — never add
  it to `[deps]` or `[extras]`; SeqFold stays dependency-free. Protocol:
  100 random DNA sequences per length, `MersenneTwister(12345)`, the
  benchmarked function cycles through the sequence set (every call sees a
  fresh input), `seconds=2.0` per benchmark, statistics from
  `Statistics.median/mean/quantile` over the `Chairmarks.Benchmark`
  (field-wise over `Sample.time`). Python `seqfold` curves use per-call
  wall-clock timing after warm-up. The chart plots medians only (per-call
  times are right-skewed); keep mean/median/p90 in the CSV. Bench, CSV-update
  and render scripts live under `.agents/skills/microbenchmark/scripts/`; the
  committed artifacts are `docs/src/assets/comparison_benchmark.csv` and the
  PNG. Follow `.agents/skills/microbenchmark/SKILL.md`.

## CLI entry point

No console entry point exists yet. Before adding one, inspect the actual
terminal-app API in the installed Julia and in the supported `[compat]` range —
do not assume names or behaviour — and agree with the user on any minimum-version
change before writing code.

## Release and branches

- `master` is the release branch; work in a feature branch unless told otherwise.
- **Feature work always starts on a new branch**: before editing source, tests or
  docs for a feature (or a non-trivial fix), create a dedicated feature branch
  (e.g. `feat/...` or `fix/...`) and commit there. Never commit feature work
  directly on `master`; merge only after the verification gates pass.
- `dev` exists as an integration branch: feature branches may be merged into
  `dev` first, after which `dev` can be fast-forwarded into `master` for a
  release. `master` remains the release branch.
- Releases follow `.agents/skills/release/SKILL.md`; registration comments and
  release notes follow `.agents/skills/release-registration/SKILL.md`. Never tag,
  push release refs or open a GeneralRegistry entry without explicit user
  approval.
- **Before proposing to merge a feature branch into `dev`**: run
  `.agents/skills/merge-decision/SKILL.md` (auto-compacted branch brief +
  decision-arbiter verdict on completeness and merge appropriateness). The
  verdict is advisory; if it recommends hold/revise, do not propose the merge.
- A public API change can require a DePPA compat update. Report it; do not edit
  the DePPA repository from here.

## Delegation

Follow the host's delegation policy when one is configured (in Pi, the global
`AGENTS.md`). In this repository:

- Routine read-only audits (docstring inventory, coverage gap lists, summarising
  long logs) may be delegated to a subagent when the host provides a cheaper
  routine worker role.
- Source edits, numerical decisions, API changes, `Pkg` operations and releases
  stay in the main session.
- Briefs must be self-contained; verify child output before applying it.

## Maintaining these instructions

When public API, dependencies, extension boundaries, CI matrix or directory
structure change, update this file and the affected skills in the same commit —
otherwise the instructions start lying.

Never copy version numbers, compat bounds or CI matrices into this file or the
skills: point at `Project.toml`, `[compat]` and `.github/workflows/CI.yml`
instead. The same rule applies to structure: do not enumerate files here, use the
the local `julia-repo-map` skill or `git ls-files`. Duplicated values drift and
then actively mislead; only immutable literature citations (author + year),
stable names (modules, types) and module *roles* belong in prose.
