---
name: julia-repo-map
description: Use when you need the current structure of a Julia package (modules, include order, public surface, extensions, tests, docstring/doctest audit) instead of trusting a stored package map.
---

# Julia package map — derive, don't store

Package structure is derivable from the repository, so it is never stored in
prose. Generate it on demand:

```bash
julia --startup-file=no <skill-dir>/scripts/repo_map.jl [PKG_ROOT] [--short]
```

`PKG_ROOT` defaults to the current directory. The script uses only the standard
library (`TOML`), needs no instantiate and does not load the package, so it works
even when dependencies are missing. It **prints markdown to stdout and never
writes a file**.

## What it reports

- Project: name, version, `[deps]`, `[weakdeps]`
- Modules: entry module and its `include` order
- Files: counts and line totals per `src`/`ext`/`test`/`docs/src`
- Public surface: `export` and `public` names, grouped by declaring file
- Extensions: `[extensions]` mapped to their weak dependency
- Tests: testsets from `test/runtests.jl` (top level, plus children when a single
  root wraps them)
- Docs hygiene: doctest blocks per source file (omit with `--short`)
- Undocumented public symbols, heuristic (omit with `--short`)

## Rules

1. **Never paste this output into `AGENTS.md`, a README or a commit.** A stored
   copy drifts; the script exists so the map is fresh at the moment of use.
2. `AGENTS.md` keeps only module *roles* (semantic, hand-written) and the pointer
   to this skill. If a role or path there disagrees with the code, the code wins —
   fix `AGENTS.md` in the same commit.
3. Regenerate after a refactor (files moved, modules added, exports changed)
   before planning work that depends on structure.
4. The two audit sections are heuristic: the docstring check looks for a
   docstring immediately above a definition. Verify each hit before acting; use
   them as a starting list for documentation and coverage work, not as fact.
5. Report only what the script actually printed; do not fill gaps from memory.

## Fallback (no Julia, or script missing)

```bash
git ls-files 'src/**' 'ext/**' 'test/**' 'docs/src/**'
grep -hE '^(export|public) ' -r src/ | sed 's/^ *//'
grep -n 'include(' src/<Entry>.jl
grep -c 'jldoctest' src/*.jl
```
