# Secondary comparison: SeqFold.jl vs Python seqfold

This is a secondary reference benchmark, not a gold oracle. Gold sources live
in the layer directories; Python `seqfold` 0.9.0/0.10.2 are compared here only to
track the user-facing goal of surpassing the reference implementation in
accuracy and runtime.

## ArchiveII expanded subset (80 RNAs, length <= 140 nt)

Same accepted-structure set: 25 tRNA, 25 5S rRNA, 25 SRP, 5 16S rRNA.
Metrics are mean pairwise sensitivity/PPV/F1.

| Implementation | time (80 seqs) | sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| SeqFold.jl (current model) | 0.21 s | 0.465 | 0.565 | 0.506 |
| Python `seqfold` 0.9.0 | 43.4 s | 0.387 | 0.433 | 0.407 |
| Python `seqfold` 0.10.2 | 0.34 s | 0.387 | 0.433 | 0.407 |

Notes:
- Accuracy gain comes from gold-driven Turner 2004 improvements (special
  hairpins, hairpin terms, internal-loop tables), not from tuning to this set.
- SeqFold.jl is now ~200x faster than the original Python implementation and ~1.6x
  faster than `seqfold` 0.10.2 on the short subset (fresh same-machine loop, 2026-12).
- `seqfold`'s `tm` public API only accepts `pcr=True/False` (no custom ion
  conditions). Its monovalent-only branch returns a salt correction instead of
  a temperature (`tm(seq, pcr=False)` ~0.0002 for a normal oligo), so the
  experimental Tm gold checks are run only against SeqFold.jl.

## Heavy ArchiveII subset (125 RNAs, longer families included)

| Implementation | time | sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| SeqFold.jl (current model) | 1.96 s | 0.405 | 0.478 | **0.433** |
| Python `seqfold` 0.10.2 | 2.00 s | 0.352 | 0.377 | 0.360 |

Accuracy advantage increased on the harder longer-family benchmark (+0.073 F1);
runtime is now at parity with / slightly faster than `seqfold` 0.10.2 (fresh
same-machine loop, 2026-12; down from ~29x slower before hot-path optimization).

## Extended ArchiveII subset (234 RNAs, all families)

| Implementation | time | sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| SeqFold.jl | ~29.4 s | **0.327** | **0.388** | **0.352** |
| Python `seqfold` 0.10.2 | ~21.3 s | 0.268 | 0.285 | 0.275 |

Extended subset is length-stratified across all nine families and is a standalone validation benchmark.
