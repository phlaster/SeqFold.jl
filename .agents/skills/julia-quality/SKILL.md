---
name: julia-quality
description: Use when writing or reviewing code in any Julia package — idiomatic style, type stability, dispatch, public API stability, formatting discipline and test gates.
---

# Julia package quality checklist

Generic checklist for Julia packages. Package-specific contracts (dependencies,
numerical tables, extension boundaries) live in the repository `AGENTS.md`; this
skill is the reusable engineering checklist.

## Formatting discipline

- Match the style of the file you are editing (spacing around `=`, `*`, `+`;
  naming; docstring layout). Do not reformat code you did not otherwise change.
- No repo here has a JuliaFormatter config: do not introduce mass reformatting
  as a side effect of a feature or bugfix change.
- If a formatter config is ever adopted, it must be an explicit, separate
  decision with its own commit — not an agent's improvisation.

## Design

- Prefer multiple dispatch and small typed methods over branching on untyped
  values or `Any` containers.
- Concrete struct fields; abstract interfaces (or `abstract type` hierarchies)
  where the package already has them.
- Explicit argument types where they are part of the contract
  (`AbstractString`, `Real`, union types); declare return types when they are
  API guarantees.
- No type piracy, no new method ambiguities, no silently changed public
  signatures or return types. Semver governs API changes.
- `export` vs `public`: export only what belongs in the user's namespace; new
  helpers stay internal unless deliberately made `public`.

## Implementation

- Keep hot loops type-stable and allocation-conscious; verify with
  `@code_warntype` (load `using InteractiveUtils` in non-REPL scripts),
  `@allocated`, JET or a benchmark before claiming an improvement — never by
  intuition.
- `@inbounds` only with a stated, tested index invariant. Prefer clarity over
  micro-optimisation until a measurement justifies it.
- Validate inputs at public boundaries and raise the domain-appropriate error
  (`ArgumentError`, `DomainError`, `DimensionMismatch`) — these are part of the
  tested contract.
- Avoid untyped global state and lazy globals in library code.

## Version compatibility

- Write code inside the package `[compat]` range, not inside your local Julia.
  A local `Pkg.test()` on a newer Julia does not prove support for older
  versions listed in compat/CI.
- If unsure whether syntax or stdlib API exists in a supported version, check
  with `juliaup` against the CI versions before committing.
- Never bump `julia = ...` compat as a side effect of a feature; it is an
  explicit decision.

## Documentation and REPL

- Every exported/`public` symbol gets a docstring: purpose, arguments, return
  value, and an example where practical. Examples should be runnable
  (doctests) where the docs setup supports it.
- User-facing types need readable `show`: compact `show(io, x)` and rich
  `show(io, ::MIME"text/plain", x)`. Respect `get(io, :color, false)`; avoid
  dumping huge output into the REPL.
- Add or update `show` tests when output changes.

## Project commands (SeqFold.jl)

Always pass `--startup-file=no`, so a user `startup.jl` cannot pollute tests,
interactive checks or timings:

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
julia --startup-file=no --project=. -e 'using SeqFold; @show tm("GGGGGG"); @show dg("ACGTACGTAC")'
```

Docs/doctest commands live in the `docs-repl` skill; local coverage commands
live in `coverage-95`; heavy benchmarks are not routine checks (see
`microbenchmark`).

## Verification gates

- Full package test run is the gate — Aqua and JET where the package uses them
  are mandatory, not optional polish.
- Add tests with the change: positive path, boundary case, error path; for a
  bug, a regression test that fails before the fix.
- Never weaken tolerances, delete assertions, skip tests or disable QA checks to
  reach green. If a tolerance must change, justify it with numbers.
- Check `git status`/`git diff` before reporting: no accidental `Manifest`
  rewrites, no unrelated assets, no stray files.
- Report what was actually run, plus what remains unverified.
