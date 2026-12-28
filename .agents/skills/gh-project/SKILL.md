---
name: gh-project
description: Use when reading or updating the SeqFold.jl GitHub Project board (roadmap phases, item statuses), or when running gh/gh project commands for this repository.
---

# GitHub Project protocol (SeqFold.jl)

The roadmap is tracked on the **SeqFold.jl** user project:
https://github.com/users/phlaster/projects/5 (project number `5`, owner
`phlaster`). Follow this protocol for any board read/write so different agent
runs leave the board consistent.

## Authentication and scopes

- Authentication is provided entirely by the `gh` CLI's own credential store
  (system keyring via `gh auth login`). Do not keep token files in the
  repository; rotate with `gh auth login` or `gh auth refresh -h github.com`
  and never print the token.
- Minimal classic scopes for repository + board + workflow pushes:
  `repo`, `workflow`, `project`, `read:org`.
- `gh auth status` shows the active token/scopes. `gh project` commands need
  `read:org` for user-level projects; without it, repository-linked projects
  can still be read via GraphQL `repository.projectsV2`.

## Board model

- Work is tracked with `Title` and `Status` (`Todo`, `In Progress`, `Done`).
- Do not encode release versions (`0.x`, `1.0`, `1.x`) in item titles or assign
  the `Phase` field automatically: the maintainer decides the next release
  version and what ships in it. Leave `Phase` empty unless explicitly asked.
- Item titles are short outcomes without a version prefix, e.g.
  `Batch API: tm_batch / dg_batch / fold_batch + reusable workspace`.
- Descriptions state the outcome/acceptance criteria briefly (no logs, no huge
  prose). One item = one shippable work package.
- Do not hardcode field/option node IDs in new notes: discover them on every
  run (they can differ between projects/tokens):

```bash
gh project view 5 --owner phlaster --format json          # project node id
gh project field-list 5 --owner phlaster --format json    # field + option ids
gh project item-list 5 --owner phlaster --limit 100 --format json
```

## Read operations

```bash
gh project view 5 --owner phlaster --format json
gh project item-list 5 --owner phlaster --limit 100 --format json
```

When `gh project` fails due to token scopes, read the repository-linked project
with GraphQL:

```bash
gh api graphql -f query='query { repository(owner:"phlaster", name:"SeqFold.jl") { projectsV2(first:20) { nodes { id number title closed } } } }'
```

## Safe mutation protocol

1. **Read first**: list items and check for an existing item/proposal before
   creating a duplicate.
2. **Create draft issues** only for roadmap work packages not already present:

```bash
gh project item-create 5 --owner phlaster \
  --title "0.8 · ..." --body "outcome / acceptance criteria" --format json
```

3. **Set fields after creating** (new draft items have no Status until set).
   `gh project item-edit` with node IDs requires `--project-id` — omitting it
   fails with `project-id must be provided`:

```bash
PROJECT_ID=$(gh project view 5 --owner phlaster --format json | jq -r .id)
gh project item-edit 5 --owner phlaster \
  --id "$ITEM_ID" --project-id "$PROJECT_ID" \
  --field-id "$STATUS_FIELD" --single-select-option-id "$TODO_OPTION"
gh project item-edit 5 --owner phlaster \
  --id "$ITEM_ID" --project-id "$PROJECT_ID" \
  --field-id "$PHASE_FIELD" --single-select-option-id "$PHASE_OPTION"
```

   Update one field per call. Options are looked up from
   `gh project field-list --format json` by name.

4. **Status movement** (track actual work):
   - `Todo` — planned, not started.
   - `In Progress` — work has started in the current session.
   - `Done` — merged/verified (tests/docs gates passed); do not mark Done for
     unmerged changes or unverified checks.
   - When starting an existing roadmap item, set its Status to `In Progress`.
   - When an item is reprioritized, update its title/body or Status rather than
     creating a duplicate.
5. **Delete/cleanup**: deleting a project item is a mutation. For DraftIssue it
   permanently deletes the draft; for issues/PRs it only removes them from the
   project. Delete only when the user explicitly asked to tidy/clean the board
   (or the item is obviously an obsolete draft under an explicit cleanup task).
   Never delete GitHub issues/PRs.

   ```bash
   gh api graphql -f query='mutation($id: ID!) {
     deleteProjectV2Item(input: {projectId: "'$PROJECT_ID'", itemId: $id}) {
       deletedItemId
     }
   }' -F id="$ITEM_ID"
   ```

6. **Add an existing issue/PR** with `gh project item-add 5 --owner phlaster
   --url <issue-or-pr-url>`, then set its `Status` as above.
7. **Board hygiene**: keep the board clean — old Done items may be removed when
   the user asks for cleanup; new items use short outcome titles and a clear
   Status.

## Reporting

When a board change is part of a task, report the exact item titles and statuses
changed (plus the project URL), and mention Phase only if explicitly set.
Mention if a mutation was skipped because it needed explicit user consent.
