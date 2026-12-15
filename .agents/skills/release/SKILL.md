---
name: release
description: Use only when the user explicitly asks to prepare, tag or register a SeqFold.jl release, or to deploy its documentation.
---

# Release checklist (SeqFold.jl)

Do not tag, push release refs or open a GeneralRegistry entry without explicit
user approval in the current session.

1. Confirm the target version (semver) and branch (`master`) with the user.
2. Clean working tree except intended changes. Bump `version` in `Project.toml`;
   touch `[compat]` only if a dependency or the Julia range really changed.
3. Full test gate: `julia --project=. -e 'using Pkg; Pkg.test()'` — Aqua, JET and
   the numerical suite must be green.
4. Docs gate: build with `julia --project=docs docs/make.jl` and run doctests
   (see `docs-repl` skill). `checkdocs = :public` must pass.
5. Review the public API diff (`git diff` on `src/`, exports and `public` lines)
   and state whether DePPA.jl needs a compat update. Do not edit the DePPA
   repository from here.
6. Commit, tag per repository convention, push. The TagBot workflow is
   configured; registration goes through the JuliaRegistrators GitHub app /
   GeneralRegistry PR — do not edit the registry or tag manually when the
   standard flow applies.
7. Report: version, commit and tag, test/docs/doctest evidence, and any
   cross-package follow-up.
