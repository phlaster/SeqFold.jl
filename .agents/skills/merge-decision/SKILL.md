---
name: merge-decision
description: Use before proposing to merge a feature branch into dev/integration; builds an auto-compacted branch brief and asks the decision-arbiter model whether the work is complete and the merge is appropriate.
---

# Pre-merge decision consultation (SeqFold.jl)

Before telling the user "branch is ready, merge into dev?", run this skill.
It gathers the branch context from git, compacts it deterministically to fit
the decision-model budget, and asks the decision-arbiter in one batched call.
The verdict is advisory: the parent owns the final decision and the user
approves the merge.

## Workflow

1. Make sure the feature branch is checked out and its work is committed
   (uncommitted changes are reported in the brief but are not part of the
   branch diff).
2. Run the brief + decision call:

```bash
python3 .agents/skills/merge-decision/scripts/branch_brief.py \
    --base dev --test-status "Pkg.test(): passed; docs/doctests: passed"
```

   Defaults: base `dev` (falls back to `origin/dev`), head `HEAD`, 24 000
   character budget (~6k tokens, well under the decision-model context),
   request written to `/tmp/merge_brief_request.json`.
3. Read the verdict and present it to the user together with your merge
   proposal: feature completeness, merge appropriateness, recommendation and
   probabilities/confidence. If the model says hold/revise, do not propose
   the merge — list the concerns and continue work.
4. Keep `--test-status` accurate. If you did not run the gates, say so in the
   status text or omit it; do not invent results.

## Context compaction

`branch_brief.py` collects commit subjects, diffstat, API-signature changes,
test additions, changed docs and source/test hunks from `merge-base(dev,
HEAD)..HEAD`, then picks the richest representation that fits `--max-chars`:

1. full source/test diff (level 0),
2. comment-stripped, zero-context diff (level 1),
3. diffstat + API lines + test additions (level 2),
4. diffstat + files + API lines (level 3),
5. commits + diffstat only (level 4).

The selected level, character count and approximated token count are recorded
in the request state, so the decision model knows how much it is seeing.

## Questions sent to the decision model

- `feature_complete` (bool): implementation, tests and docs on the branch are
  complete and ready to merge.
- `merge_appropriate` (bool): merging this branch into `dev` now is
  appropriate.
- `recommendation` (choice): `A` merge as is, `B` fix issues first then merge,
  `C` hold / needs more work or evidence.

## Useful flags

- `--emit` — build/write the brief and print its size, do not call the model.
- `--show` — also print the compacted brief text.
- `--max-chars N` — lower/raise the budget (default 24000).
- `--model luna|pplx|free` — forwarded to `arbitrate.py`.
- `--out PATH` — where to write the request JSON.

Scripts: `scripts/branch_brief.py`. The decision wrapper lives at
`~/.pi/agent/skills/decision-arbiter/arbitrate.py` (see the global
`decision-arbiter` skill).
