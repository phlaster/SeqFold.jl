# Layer 5: experimental DNA mismatch-duplex Tm (Oliveira et al. 2020)

Primary source:

> Oliveira LM, Long AS, Brown T, Fox KR, Weber G. (2020) Melting temperature
> measurement and mesoscopic evaluation of single, double and triple DNA
> mismatches. *Chemical Science* **11**, 8273–8287.
> DOI `10.1039/D0SC01700K`; PMC8163305; article/ESI license CC BY-NC 3.0.

The local source files (gitignored) are `docs/papers/oliveira2020.pdf`,
`docs/papers/oliveira2020_si.pdf` and their `pdftotext -layout` conversions
under `docs/papers/text/`. The ESI PDF was retrieved from PMC
(`SC-011-D0SC01700K-s001.pdf`) using the site's proof-of-work download cookie.
No source PDF is committed.

## Dataset and provenance

ESI Table S1 lists all 4096 designed 19-bp duplexes and the measured melting
temperatures `Ti`:

- design: `5'-CGACGTGC N1 N3 N5 ATGTGCTG-3'` paired with
  `3'-GCTGCACG N2 N4 N6 TACACGAC-5'`, where the central trimer covers all
  4096 top/bottom combinations;
- 64 canonical, 576 single-mismatch, 1728 double-mismatch and 1728
  triple-mismatch duplexes (verified by classifying `bottom_trimer !=
  complement(top_trimer)`);
- conditions: 50 mM NaCl + 10 mM sodium phosphate pH 7.4, 1.0 µM total strand
  concentration; one strand carries a 5'-fluorescein label and the complementary
  strand a 3'-dabcyl label;
- method: Roche LightCycler UV melting; Tm estimated from the maximum of the
  first derivative;
- source-reported `Ti0` and `tau` are model/prediction outputs from the paper,
  not experimental observations. They are retained as provenance columns but
  are not evaluation targets.

The paper reports no per-measurement Tm uncertainty, so `Tm_uncertainty_C` is
empty rather than invented. The mismatch positions and pair identities are
derived from the explicit central trimer notation; full-duplex positions are
central positions offset by the 8-bp 5' flank.

`sequence_bottom_aligned` is written in the aligned 3'→5' orientation used by
`tm(seq1, seq2)` (for a canonical duplex it is the same-order complement of
`sequence_top_5to3`).

## Files

- `data/oliveira2020_mismatch_tm.tsv` — full 4096-row curated table.
- `data/oliveira2020_mismatch_tm_core.tsv` — compact deterministic CI subset:
  all 64 canonical plus 64 evenly spaced rows from each mismatch class
  (256 rows total).
- `extract/extract_oliveira2020_tm.jl` — parses the ESI Table S1 text and
  generates the full TSV.
- `extract/select_oliveira2020_core.jl` — deterministically selects the core
  subset from the full TSV.
- `checks/check_oliveira2020_tm_data.jl` — schema/count/alignment/mismatch and
  subset invariants; also verifies the core rows equal the corresponding full
  rows.
- `checks/check_oliveira2020_tm.jl` — SeqFold `tm` model comparison.

Reproduce:

```bash
julia --startup-file=no --project=. test/gold/layer5_mismatch_tm/extract/extract_oliveira2020_tm.jl \
    docs/papers/text/oliveira2020_si.txt \
    > test/gold/layer5_mismatch_tm/data/oliveira2020_mismatch_tm.tsv
julia --startup-file=no --project=. test/gold/layer5_mismatch_tm/extract/select_oliveira2020_core.jl \
    test/gold/layer5_mismatch_tm/data/oliveira2020_mismatch_tm.tsv \
    > test/gold/layer5_mismatch_tm/data/oliveira2020_mismatch_tm_core.tsv
julia --startup-file=no --project=. test/gold/layer5_mismatch_tm/checks/check_oliveira2020_tm_data.jl
julia --startup-file=no --project=. test/gold/layer5_mismatch_tm/checks/check_oliveira2020_tm.jl
```

## Leakage-safe splits

`sequence_split` is deterministic from FNV-1a 64-bit hash of
`sequence_top_5to3 * "|" * sequence_bottom_aligned` modulo 100:
`<70` = `train`, `70–84` = `val`, `>=85` = `test`. Every row is a unique
aligned duplex, so no duplex identity is shared across splits. Oliveira 2020 is
a separate publication; no second independent mismatch-duplex Tm publication is
in this scope, so the cross-publication holdout for mismatch Tm is explicitly
unresolved rather than fabricated. Canonical Oliveira rows are not merged into
the existing Owczarzy/Bommarito/SantaLucia Tm datasets.

## Model mapping and limitations

`check_oliveira2020_tm.jl` uses:

```julia
MeltingConditions(500.0, 500.0, 50.0, 0.0, 0.0, 0.0, 0.0)
```

That is 500 nM of each strand (1.0 µM total), 50 mM NaCl, no Mg²⁺/K⁺/Tris.
The 10 mM sodium phosphate buffer, pH 7.4, and terminal fluorescein/dabcyl
labels are **not** representable in `MeltingConditions`; they remain explicit
mapping limitations and are not silently treated as absent in the raw
conditions columns. No model parameter is tuned to this dataset.
