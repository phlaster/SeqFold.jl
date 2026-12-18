# Secondary comparison: SeqFold.jl vs Python seqfold

This is a secondary reference benchmark, not a gold oracle. Gold sources live
in the layer directories; `seqfold.py`/Rust `seqfold` are compared here only to
track the user-facing goal of surpassing the reference implementation in
accuracy and runtime.

## ArchiveII expanded subset (80 RNAs, length <= 140 nt)

Same accepted-structure set: 25 tRNA, 25 5S rRNA, 25 SRP, 5 16S rRNA.
Metrics are mean pairwise sensitivity/PPV/F1.

| Implementation | time (80 seqs) | sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| SeqFold.jl (current model, unoptimized) | 4.28 s | 0.438 | 0.532 | 0.476 |
| Python `seqfold` 0.9.0 (pure Python) | 43.4 s | 0.387 | 0.433 | 0.407 |
| Python `seqfold` 0.10.2 (Rust core) | 0.38 s | 0.387 | 0.433 | 0.407 |

Notes:
- Accuracy gain comes from gold-driven Turner 2004 improvements (special
  hairpins, hairpin terms, internal-loop tables), not from tuning to this set.
- SeqFold.jl is ~10x faster than the original Python implementation but ~11x
  slower than the Rust port; hot-path allocation removal is future work.
- `seqfold`'s `tm` public API only accepts `pcr=True/False` (no custom ion
  conditions). Its monovalent-only branch returns a salt correction instead of
  a temperature (`tm(seq, pcr=False)` ~0.0002 for a normal oligo), so the
  experimental Tm gold checks are run only against SeqFold.jl.

## Heavy ArchiveII subset (125 RNAs, longer families included)

| Implementation | time | sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| SeqFold.jl (current, unoptimized) | 57.2 s | 0.384 | 0.450 | **0.409** |
| Python `seqfold` 0.10.2 (Rust core) | 1.95 s | 0.352 | 0.377 | 0.360 |

Accuracy advantage remains on the harder longer-family benchmark (+0.049 F1);
runtime gap to the Rust port is larger (~29x) because current Julia DP is
unoptimized.
