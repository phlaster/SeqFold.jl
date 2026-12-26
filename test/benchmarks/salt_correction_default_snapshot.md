# Default-path snapshot equality artifact

Script: `test/benchmarks/snapshot_fold_default.jl` (deterministic 215 cases:
short/edge/homopolymer DNA/RNA, random lengths 5–80, multibranch sequences,
temperatures, `:auto`/`:dna`/`:rna`; compares `fold` element fields, `dg`, and
full `dg_cache` matrices including `NaN`/`Inf` boundaries).

Reproduce default snapshot against baseline `dev` commit `246599c`:

```bash
git worktree add --detach /tmp/SeqFold-salt-before 246599c
julia --startup-file=no --project=/tmp/SeqFold-salt-before \
    test/benchmarks/snapshot_fold_default.jl /tmp/salt_before.txt
julia --startup-file=no --project=. \
    test/benchmarks/snapshot_fold_default.jl /tmp/salt_after.txt
cmp /tmp/salt_before.txt /tmp/salt_after.txt
```

Recorded result (215 lines each, byte-identical, `cmp` exit 0):

```text
1bfb09481b6ef970998faf254de93418e7852096cb23bfa5f2d8cf446ae8883d  /tmp/salt_before.txt
1bfb09481b6ef970998faf254de93418e7852096cb23bfa5f2d8cf446ae8883d  /tmp/salt_after.txt
```
