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
| SeqFold.jl (current model) | 0.94 s | 0.467 | 0.570 | 0.510 |
| Python `seqfold` 0.9.0 (pure Python) | 43.4 s | 0.387 | 0.433 | 0.407 |
| Python `seqfold` 0.10.2 (Rust core) | 0.38 s | 0.387 | 0.433 | 0.407 |

Notes:
- Accuracy gain comes from gold-driven Turner 2004 improvements (special
  hairpins, hairpin terms, internal-loop tables), not from tuning to this set.
- SeqFold.jl is now ~52x faster than the original Python implementation and ~2.2x
  slower than the Rust port on the short subset (after hot-path optimization).
- `seqfold`'s `tm` public API only accepts `pcr=True/False` (no custom ion
  conditions). Its monovalent-only branch returns a salt correction instead of
  a temperature (`tm(seq, pcr=False)` ~0.0002 for a normal oligo), so the
  experimental Tm gold checks are run only against SeqFold.jl.

## Heavy ArchiveII subset (125 RNAs, longer families included)

| Implementation | time | sensitivity | PPV | F1 |
|---|---:|---:|---:|---:|
| SeqFold.jl (current model) | 7.3 s | 0.406 | 0.481 | **0.435** |
| Python `seqfold` 0.10.2 (Rust core) | 1.95 s | 0.352 | 0.377 | 0.360 |

Accuracy advantage increased on the harder longer-family benchmark (+0.075 F1);
runtime is ~3.4x slower than the Rust port (down from ~29x before hot-path
optimization).
