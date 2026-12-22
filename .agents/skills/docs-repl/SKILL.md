---
name: docs-repl
description: Use when changing documentation, docstrings, doctests or REPL show output in a Julia package built with Documenter.
---

# Documentation and REPL UX (Julia packages)

## Docstrings

- Every exported/`public` symbol has a docstring: one-line summary, arguments,
  return value, example.
- Document contract-level behaviour (error conditions, units, side effects), not
  implementation details.
- Keep the style of neighbouring docstrings (heading names, bullet layout,
  signature block conventions).

## Documenter

- Pages live under `docs/src/`; keep them in sync with public API changes. When
  `checkdocs` is enabled, an undocumented public symbol fails the build — treat
  that as a real error, not noise to silence.
- If the package uses `warnonly=[:missing_docs]`, reduce missing docs over time
  instead of adding to the warning pile.
- Build locally before reporting:
  `julia --startup-file=no --project=docs -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.instantiate()'`
  then `julia --startup-file=no --project=docs docs/make.jl`;
  `checkdocs` must pass (treat missing docs as a real error).
- Do not change docs deploy settings, `docs/Project.toml` or CI docs jobs without
  explicit approval.

## Doctests

- Docstring examples must pass in the docs environment (setup via
  `DocMeta.setdocmeta!`). Run the same command CI uses, substituting the package
  module name consistently (example for `MyPackage`):
  `julia --startup-file=no --project=docs -e 'using Documenter: DocMeta, doctest; using MyPackage; DocMeta.setdocmeta!(MyPackage, :DocTestSetup, :(using MyPackage); recursive=true); doctest(MyPackage)'`.
- Prefer deterministic examples: fixed inputs, no timing, no random seeds that
  differ between runs, no absolute machine paths.

## REPL output

- Provide compact `show(io, x)` and rich `show(io, ::MIME"text/plain", x)` for
  user-facing types; the rich form may use multiple lines with a header line.
- Respect `get(io, :color, false)` for ANSI colour; degrade gracefully to plain
  text and to narrow terminals.
- Avoid dumping large arrays or internal fields; keep default REPL output
  readable and bounded.
- Test show methods (`sprint`, `show` with `MIME"text/plain"`) and keep those
  tests alongside existing show tests.

## README

- Update usage/installation sections only when user-facing behaviour or install
  steps change; keep badges, citations and claims accurate.
