---
name: release-registration
description: Use when preparing the JuliaRegistrator trigger comment with Release notes and GitHub release notes for a SeqFold.jl release, or when checking release preconditions before posting it.
---

# JuliaRegistrator trigger comment (SeqFold.jl)

Registration is triggered by a GitHub comment, not by editing the registry or
pushing release refs by hand. TagBot (`TagBot.yml`) then creates the tag and
GitHub release after registration.

Never post the comment or push tags without explicit user approval in the
current session.

## Standard trigger comment format

The comment is posted on the release commit page (or an issue/PR when a
branch/subdir form is needed) and must include `Release notes:` with curated,
sectioned prose — not raw commit subjects:

```markdown
@JuliaRegistrator register

Release notes:

## Breaking changes

None in the public API. <or describe behaviour/model changes that may alter results>

## Model and validation

- <thermodynamic model, tables, validation or benchmark changes>

## Documentation

- <docs/README/chart changes>

## CI

- <CI/workflow changes>

## Performance, documentation and tests

- <folding core, docs, test coverage changes>
```

Use only the sections that apply; keep the standard order (`Breaking changes`
first). Say explicitly when there are no model/code changes in the release,
and mention whether public API changes require a downstream DePPA compat
update. Section content is user-facing prose, not a commit dump.

## Preconditions

- The release commit is on `master` and pushed to `origin` (`HEAD ==
  origin/master`).
- Working tree is clean.
- `version` in `Project.toml` is bumped to the target semver; `[compat]` is
  intentional.
- `Pkg.test()`, docs/doctests and the gold checks have passed (see `release`
  skill).
- The tag `vX.Y.Z` does not exist yet (TagBot creates it).

## Generate the comment and release notes

```bash
.agents/skills/release-registration/scripts/registration_comment.sh \
    --notes-file /tmp/release_notes_070.md
```

Write the curated release notes (the markdown body after `Release notes:`,
starting with `## Breaking changes`) to the notes file first; inspect the
branch commits with `git log --reverse --format='- %s' <prev-tag>..HEAD`
to build the sections. Without `--notes-file` the script prints a structured
but unedited draft grouped by changed paths (marked for review).

The script checks the preconditions, prints the complete trigger comment
between `BEGIN/END TRIGGER COMMENT` markers, and prints the
post-registration checklist outside the comment.

Useful flags: `--trigger-only` prints just `@JuliaRegistrator register`,
`--no-prechecks` skips the git checks (when drafting offline),
`--allow-unpushed` allows a local commit, `--branch NAME` adds `branch=NAME`,
`--subdir PATH` adds `subdir=PATH`.

## After posting

1. Post the trigger comment (needs explicit user approval first) on the
   release commit (GitHub commit page, "Comment on this commit"), or on an
   issue/PR if a branch/subdir form is needed.
2. Wait for JuliaRegistrator to open the General registry PR and for TagBot
   to create the `vX.Y.Z` tag and GitHub release (~15 minutes).
3. Do not create the tag or edit the registry manually when the standard
   flow applies; only fall back to manual tagging if the user explicitly asks.
4. Report: commit SHA, version, tag/release URL, registry PR link, and any
   DePPA compat follow-up.
