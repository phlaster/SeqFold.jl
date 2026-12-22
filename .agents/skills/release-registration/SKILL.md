---
name: release-registration
description: Use when preparing the JuliaRegistrator trigger comment and GitHub release notes for a SeqFold.jl release, or when checking release preconditions before posting it.
---

# JuliaRegistrator trigger comment (SeqFold.jl)

Registration is triggered by a GitHub comment, not by editing the registry or
pushing release refs by hand. TagBot (`TagBot.yml`) then creates the tag and
GitHub release after registration.

Never post the comment or push tags without explicit user approval in the
current session.

## Preconditions

- The release commit is on `master` and pushed to `origin` (`HEAD ==
  origin/master`).
- Working tree is clean.
- `version` in `Project.toml` is bumped to the target semver; `[compat]` is
  intentional.
- `Pkg.test()`, docs/doctests and the gold checks have passed (see `release`
  skill).
- The tag `vX.Y.Z` does not exist yet (TagBot creates it).
- `git describe` tag or previous version is known for the release notes diff.

## Generate the comment and release notes

```bash
.agents/skills/release-registration/scripts/registration_comment.sh
```

The script checks the preconditions above and prints:

1. the exact trigger comment to post on the release commit page (or any
   issue/PR on the repository):
   ```
   @JuliaRegistrator register
   ```
2. optional forms when a branch or subdirectory differs;
3. a draft of the GitHub release notes built from commit subjects since the
   previous tag (edit it into user-facing prose before publishing);
4. the post-registration checklist.

Useful flags: `--trigger-only` prints just the comment, `--no-prechecks`
skips the git checks (when drafting offline), `--allow-unpushed` allows a
local commit, `--branch NAME` adds `branch=NAME`, `--subdir PATH` adds
`subdir=PATH`.

## After posting

1. Post `@JuliaRegistrator register` as a comment on the release commit
   (GitHub commit page, "Comment on this commit"), or on an issue/PR if a
   branch/subdir form is needed.
2. Wait for JuliaRegistrator to open the General registry PR and for TagBot
   to create the `vX.Y.Z` tag and GitHub release (~15 minutes).
3. Do not create the tag or edit the registry manually when the standard
   flow applies; only fall back to manual tagging if the user explicitly asks.
4. Report: commit SHA, version, tag/release URL, registry PR link, and any
   DePPA compat follow-up.
