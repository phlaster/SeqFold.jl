# SeqFold.jl — agent instructions

## Scope

- Work only inside this repository. Do not edit sibling checkouts or other
  repositories; separate projects have their own releases.
- Do not push, tag, register a release, or change `[compat]`, dependencies or CI
  without explicit user approval.
- Check `git status` before editing; do not touch unrelated untracked files.
- SeqFold is dependency-free: only the Julia standard library (verify against
  `[deps]` in `Project.toml`). Never add third-party packages to `[deps]`.
  Primer/IUPAC and other downstream concerns belong to separate projects, not
  here.

## Module roles

Repository structure is derived from the repository, never stored here. Run the
repository-local skill `.agents/skills/julia-repo-map/scripts/repo_map.jl` for
the live module order, public surface, tests and docstring audit. Fallback
without Julia: `git ls-files 'src/**' 'test/**'` plus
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
  orchestrates separate files such as `types.jl`, `tm.jl`, `fold.jl`, `batch.jl`,
  `utils.jl` and `api_contracts.jl`. The heavy standalone benchmark is not a
  routine check; see the microbenchmark skill.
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

## Julia standards

Detailed checklists and current commands live in `.agents/skills/`
(`julia-quality`, `coverage-95`, `docs-repl`, `seqfold-numerics`,
`microbenchmark`, `interop-check`, `release`, `release-registration`,
`merge-decision`, `gh-project`, `julia-repo-map`). The non-negotiables:

- Always run Julia with `--startup-file=no`; the full `Pkg.test()` is the gate.
- Idiomatic Julia: multiple dispatch, concrete struct fields, explicit
  signatures where they are contract.
- Type-stable, allocation-aware hot paths; verify with JET, `@code_warntype`,
  `@allocated` or a benchmark before claiming a speed-up. `@inbounds` only with
  a stated, tested invariant.
- Every exported/`public` symbol has an accurate docstring; update the relevant
  `docs/src/*.md` page when public behaviour changes.
- Enum-like keyword choices (`molecule`, `conditions`, ...) accept both `Symbol`
  and `AbstractString` for Python juliacall/R JuliaCall callers; verify with the
  `interop-check` skill.
- User-facing types (`FoldElement`, `MeltingConditions`) keep readable REPL output:
  compact `show(io, x)` plus rich `show(io, ::MIME"text/plain", x)`, respecting
  `get(io, :color, false)`; keep or extend the show tests.
- Formatting: match the style of the file you edit; do not reformat untouched
  code. Check for an existing formatter config before assuming none; adopting
  one is a separate, explicit decision.
- Version compatibility: read the supported Julia range from `[compat]` in
  `Project.toml` and the tested versions from `.github/workflows/CI.yml` — never
  rely on remembered numbers or bump `julia` compat as a side effect.

## Gold verification base

- `test/gold/` is an independent gold base built from published primary sources,
  not from `seqfold.py` or Biopython. `test/gold/README.md` documents provenance
  and commands; `test/gold/BASELINE.md` records current metrics and gaps.
- Never edit gold data, constants, tolerances or regression floors merely to
  make a change pass. A scientific model change runs the full gate and reports
  before/after metrics against `BASELINE.md`; details are in the
  `seqfold-numerics` skill.

## Verification before reporting

- Run the full `Pkg.test()` after any source or test change; Aqua and JET are
  gates, not optional checks. Do not skip, weaken or delete tests to reach green.
- New behaviour gets positive, boundary and error-path tests; scientific maths
  gets reference-value tests.
- After `Pkg` operations check that `Manifest*.toml` was not rewritten
  unintentionally. Report exactly what was run and what remains unverified.
- Coverage policy and the local-aggregation caveats live in the `coverage-95`
  skill; quote only numbers reported by CI/codecov.

## Benchmarks

The runtime comparison chart tracks baseline-to-latest performance; label the
current curve from `Project.toml`, do not add duplicate curves when algorithms
are unchanged, and follow `.agents/skills/microbenchmark/SKILL.md` for the
protocol, scripts and committed artifacts.

## CLI entry point

No console entry point exists yet. Before adding one, inspect the actual
terminal-app API in the installed Julia and in the supported `[compat]` range —
do not assume names or behaviour — and agree with the user on any minimum-version
change before writing code.

## Project board

The roadmap is tracked on the SeqFold.jl GitHub Project; follow
`.agents/skills/gh-project/SKILL.md` for authentication, read/write commands and
Status hygiene. Keep items and their statuses aligned with actual work: move a
card to `In Progress` immediately when work on it starts, and move it to `Done`
only after the merge and verification gates pass (and close the issue when the
work is complete).

## Release and branches

- `master` is the release branch and receives **no direct commits**. Every
  change, including version bumps, benchmark relabels, docs and release
  summaries, is committed on a feature branch and merged into `dev`. Only `dev`
  updates `master`, strictly by fast-forward (`git merge --ff-only dev`).
- `master` is always an ancestor of `dev`; `dev` must never fall behind `master`.
  If they diverge, stop and reconcile before continuing: rebase `dev` onto
  `master` (or another explicitly approved fix) and update `origin/dev` only with
  `--force-with-lease` after explicit user approval.
- **Feature work always starts on a new branch** (e.g. `feat/...` or `fix/...`)
  and commits there; merge only after the verification gates pass. `dev` is the
  integration branch: feature branches merge into `dev` first.
- Releases follow `.agents/skills/release/SKILL.md`; registration comments and
  release notes follow `.agents/skills/release-registration/SKILL.md`. Never tag,
  push release refs or open a GeneralRegistry entry without explicit user
  approval.
- **Before proposing to merge a feature branch into `dev`**: run
  `.agents/skills/merge-decision/SKILL.md`. Its verdict is advisory; if it
  recommends hold/revise, do not propose the merge.
- A public API change can affect downstream consumers. Report compatibility
  implications; do not edit other repositories from here.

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
instead. The same rule applies to structure: do not enumerate files here, use
the local `julia-repo-map` skill or `git ls-files`. Duplicated values drift and
then actively mislead; only immutable literature citations (author + year),
stable names (modules, types) and module *roles* belong in prose.
