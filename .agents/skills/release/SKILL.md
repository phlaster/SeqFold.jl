---
name: release
description: Use only when the user explicitly asks to prepare, tag or register a SeqFold.jl release, or to deploy its documentation.
---

# Release checklist (SeqFold.jl)

Do not tag, push release refs or open a GeneralRegistry entry without explicit
user approval in the current session.

1. Confirm the target version (semver) with the user. Prepare all release
   changes on a feature branch and merge them into `dev`; never commit release
   changes directly on `master`.
2. Clean working tree except intended changes. Bump `version` in `Project.toml`;
   touch `[compat]` only if a dependency or the Julia range really changed.
3. Full test gate: `julia --startup-file=no --project=. -e 'using Pkg; Pkg.test()'`
   — Aqua, JET and the numerical suite must be green.
4. Docs gate: build with `julia --startup-file=no --project=docs docs/make.jl` and run doctests
   (see `docs-repl` skill). `checkdocs = :public` must pass.
5. Gold gate: run `bash test/gold/pre_release_check.sh` (Pkg.test plus all
   standalone Layer 1/2/3 checks, including ArchiveII Heavy/Extended and all
   Tm gold datasets); re-verify metrics against `test/gold/BASELINE.md` and
   report any drift before quoting metrics in docs.
6. Benchmark chart: follow `.agents/skills/microbenchmark/SKILL.md`.
   Compare only the latest `SeqFold.jl` and `seqfold` versions over
   5–640 nt using 95% quantile bands, and update `docs/src/comparison.md`
   prose numbers from the refreshed CSV.
7. Review the public API diff (`git diff` on `src/`, exports and `public` lines)
   and report breaking changes/compatibility implications for downstream users.
   Do not edit other repositories from here.
8. Commit with a release summary on the feature branch, merge into `dev`, verify
   `git merge-base --is-ancestor master dev`, then fast-forward `master` from
   `dev` (`git checkout master && git merge --ff-only dev`) and push both. Never
   force-push or commit directly on `master`. Then follow
   `.agents/skills/release-registration/SKILL.md`: generate the trigger comment
   and **print the complete `@JuliaRegistrator register` comment (with
   `Release notes:`) in your response for the user to post manually** on the
   release commit page. Do not post GitHub comments or create tags yourself.
9. Report: version, commit and tag/registration status, the printed trigger
   comment, test/docs/doctest and gold evidence, and any downstream compatibility notes.
