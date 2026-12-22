---
name: release-registration
description: Use when preparing the JuliaRegistrator trigger comment with Release notes and GitHub release notes for a SeqFold.jl release, or when checking release preconditions before posting it.
---

# JuliaRegistrator trigger comment (SeqFold.jl)

Registration is triggered by a GitHub comment that the **user posts manually**.
The agent prepares the comment text and prints it in the chat; it never posts
GitHub comments, tags or registry entries itself. TagBot (`TagBot.yml`) then
creates the tag and GitHub release after the user posts the trigger comment.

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

Complete the `.agents/skills/release/SKILL.md` checklist first (tests/docs/gold
pass, version bumped, release commit merged to `dev` and ff-pushed to
`master`). Registration-specific checks, also enforced by the script:

- the release commit is on `master` and pushed (`HEAD == origin/master`);
- the tag `vX.Y.Z` does not exist yet (TagBot creates it);
- `version` in `Project.toml` matches the target semver.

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

## Output to the user (mandatory)

In your final response, **print the complete trigger comment verbatim** — from
`@JuliaRegistrator register` through the last `Release notes:` section — in a
markdown code block, and say where to post it (release commit page or an
issue/PR when using a branch/subdir form). The user posts it manually; do not
post it on their behalf.

## After the user posts

1. The user posts the printed trigger comment on the release commit (GitHub
   commit page, "Comment on this commit"), or on an issue/PR if a branch/subdir
   form is needed.
2. Once posted, wait for JuliaRegistrator to open the General registry PR and
   for TagBot to create the `vX.Y.Z` tag and GitHub release (~15 minutes).
3. Do not create the tag or edit the registry manually when the standard
   flow applies; only fall back to manual tagging if the user explicitly asks.
4. Report: commit SHA, version, tag/release URL, registry PR link, and any
   DePPA compat follow-up.
