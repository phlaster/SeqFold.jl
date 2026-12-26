# Default-path tm snapshot equality artifact

Script: `test/benchmarks/snapshot_tm_default.jl` (deterministic 204 output lines:
single-strand `tm`, paired `tm(seq, complement(seq))`, full `tm_cache` matrices,
`:pcr`/`:std`/custom conditions, short/random DNA, and equal-length error paths;
no overhang keyword on the baseline side).

Reproduce against baseline `dev` commit `41f84ca`:

```bash
git worktree add --detach /tmp/SeqFold-dangle-before 41f84ca
julia --startup-file=no --project=/tmp/SeqFold-dangle-before \
    test/benchmarks/snapshot_tm_default.jl /tmp/tm_before.txt
julia --startup-file=no --project=. \
    test/benchmarks/snapshot_tm_default.jl /tmp/tm_after.txt
cmp /tmp/tm_before.txt /tmp/tm_after.txt
```

Recorded result (204 lines each, byte-identical, `cmp` exit 0):

```text
56e48f11829505fada476370a4a5dc33b42446cf3473f266657024d9e0c9bf52  /tmp/tm_before.txt
56e48f11829505fada476370a4a5dc33b42446cf3473f266657024d9e0c9bf52  /tmp/tm_after.txt
```
