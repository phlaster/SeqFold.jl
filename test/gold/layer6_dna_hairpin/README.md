# Layer 6: experimental DNA hairpin folding thermodynamics

Two independent publications are kept in separate tables and checked as
separate observables/methods/conditions. Neither is merged into ArchiveII
structure metrics or existing Tm gold data.

## Ke et al. (2025) — Array Melt DNA hairpins

> Ke Y, Sharma E, Wayment-Steele H, et al. (2025) High-throughput DNA melt
> measurements enable improved models of DNA folding thermodynamics.
> *Nature Communications* **16**, 5572. DOI `10.1038/s41467-025-60455-4`;
> paper license CC BY-NC-ND 4.0.
>
> Dataset: Zenodo record `15299579` (concept `15299578`), DOI
> `10.5281/zenodo.15299579`, dataset license **CC BY 4.0**, file
> `SuppMaterials.zip` (local gitignored copy:
> `docs/papers/ke2025_SuppMaterials.zip`, SHA-256
> `14b79dd7c1d2ded84ac3ae696a03577d5df0e0ff3cf4f73924f7d6f3dfa5f0b9`).

Used source members:

- `SuppFiles/ArrayMeltData/arr_v1_n=27732.csv` — 27,732 variants passing
  initial QC plus additional two-state and Tm dynamic-range filters; includes
  the fitted Array Melt thermodynamics, `two_state=True`, construct metadata
  and `RefSeq`/`TargetStruct`;
- `SuppFiles/ArrayMeltData/arr_v1_1M_n=27732.csv` — the same 27,732 variants
  after the source's Eq. 10 salt correction to 1 M Na⁺ (derived values).

Explicitly excluded: raw fluorescence/image pickles and imaging scripts,
`arr_v0_n=30872.csv` (pre-two-state filter; 30,872 rows, not silently folded
into gold), `arr_v1_adjusted_n=27732.csv` (no documented definition in the
ZIP README/paper; treated as unresolved and not used), NN-model parameter files
and trained GNN model. `TableS2_UV_melting.csv` contains only 12 rows of
metadata (`SEQID`, curve/protocol object IDs) and no Tm column; the separate
bulk-UV subset reported in the paper (116 samples / 85 variants: 87 in 25 mM
NaCl, 7 in 50 mM NaCl, 22 in 1 M NaCl) could not be verified in the ZIP and is
recorded as unresolved in `test/gold/source_manifest.tsv` rather than imported.

Conditions: Array Melt surface assay, 25 mM NaCl + 50 mM HEPES pH 8.0, 20–60 °C;
the paper notes the effective Na⁺ concentration is approximately 75 mM and
that 88 mM was used when converting to 1 M Na⁺. The assay is surface-based and
two-state-filtered, so the source thermodynamics are processed/fitted
quantities, not raw microstate measurements. The cleaned table keeps the
buffer-fit values (`*_kcal_mol`, `*_C`) and the source 1 M Na⁺-corrected
values (`*_1M_Na_*`) in separate columns. `dS` is in **kcal mol⁻¹ K⁻¹** as in
the source CSV; `dH`/`dG` are kcal/mol, `Tm` is °C.

A source inconsistency was found and handled explicitly: `SEQID` `WB3` in
`arr_v1_n` corresponds to `WB_controls260871` in `arr_v1_1M_n`; all 27,732
sequences/target structures otherwise match uniquely. We join the 1 M table by
`(RefSeq, TargetStruct)` and preserve both IDs (`record_id`, `record_id_1M_Na`).

Data columns include `record_id`, `series` (MisMatches, Bulges, TETRAloop,
WatsonCrick, TRIloop, External, VARloop), `construct_type`, `sequence_5to3`,
`target_structure`, deterministic `sequence_split`, buffer-fit fit/SE columns,
`two_state`, `fmax`, `fmin`, 1 M Na⁺-corrected fit/SE columns, condition/derived
tags and DOI. Sequences are normalized to uppercase; no duplicate sequence or
record ID exists among 27,732 rows.

Core subset: up to 64 evenly spaced sequences per series after sorting by
sequence, all rows for small series (External=19, VARloop=5), giving 344 rows
total. The full 27,732-row table is the extended validation table.

## Vallone et al. (1999) — short DNA hairpins, UV + DSC

> Vallone PM, Paner TM, Hilario J, Lane MJ, Faldasz BD, Benight AS. (1999)
> Melting studies of short DNA hairpins: Influence of loop sequence and
> adjoining base pair identity on hairpin thermodynamic stability.
> *Biopolymers* **50**(4), 425–442. DOI
> `10.1002/(SICI)1097-0282(19991005)50:4<425::AID-BIP8>3.0.CO;2-B`.
> Publisher license: Wiley TDM-only; source PDF is local only
> (`docs/papers/vallone1999.pdf`, obtained via a Sci-Hub mirror) and is not
> committed/redistributed. Only numeric tables are transcribed with attribution.

Design: 28 16-nt DNA hairpins with a 6-bp stem and 4-nt loop. The stem is
`5'-GGATAX-3'` (`X` = A/T/G/C for the four nucleation-stack rows) followed by
the loop and the reverse complement of the stem; loops are A4, G4, C4, T4,
TA2T, TG2T, TC2T (4 homogeneous + 3 heterogeneous loop contexts) across 4
closing-pair doublet rows, for 28 unique sequences. The text formula and
stem/loop invariants were checked against the paper's Table and Figure 1
description.

Conditions: 100 mM NaCl + 10 mM sodium phosphate + 1 mM EDTA pH 7.5, total
ionic strength 115 mM Na⁺. Methods: UV absorbance at 268 nm (van't Hoff
two-state analysis) and DSC (model-independent calorimetry). Tables III and IV
in the pdftotext layout render the minus sign as a leading `2`; the extractor
decodes only those known negative thermodynamic tables and checks that
`ΔG ≈ ΔH − 293.15·ΔS` within table rounding.

Tables II–IV are preserved separately: optical/DSC `Tm` with ±0.3/±0.2 °C,
van't Hoff `ΔH` (±5%), `ΔS` (±5%), `ΔG` at **293.15 K / 20 °C** (±0.2 kcal/mol),
and calorimetric `ΔH` (±4%), `ΔS` (±4%), `ΔG` at 293.15 K (±0.2 kcal/mol).
`deltaS_*` is in **cal mol⁻¹ K⁻¹ (eu)** as printed; no silent unit conversion.
No row is dropped: the paper reports 10 non-two-state hairpins (and names six
gross cases). Applying the paper's >9% `|ΔΔH|` disagreement criterion to the
rounded tables yields 11 `non_two_state_flag=yes` rows (all six named gross
cases plus five boundary/other rows; `AT-A4` is 9.1%); the six gross cases
match exactly and `gross_non_two_state_flag` preserves the named set. The
one-row count discrepancy is documented as unresolved rather than hidden.

## Bulk-UV subset (unresolved)

The Ke 2025 paper reports ~116 bulk-UV measurements over 85 sequence variants
(87 in 25 mM NaCl, 7 in 50 mM NaCl, 22 in 1 M NaCl), used for Array Melt
correction. The Zenodo `TableS2_UV_melting.csv` only contains 12 metadata rows
and no Tm values; no verified value table was found in the ZIP. It is therefore
listed as `ke2025_bulk_uv` with status `unresolved_not_imported` in the source
manifest, and no rows are mixed into either hairpin gold table.

## Splits and cross-publication holdout

`sequence_split` is deterministic from FNV-1a 64-bit hashing of the unique
sequence modulo 100 (`<70` train, `70–84` val, `>=85` test), so a sequence
identity cannot leak across splits. Ke 2025 is the primary publication;
Vallone 1999 is an **independent cross-publication holdout** (different
laboratory, UV+DSC vs surface Array Melt, different salt/conditions). Metrics
are reported separately and never pooled across methods/conditions/publications.
The Ke source ZIP contains no split column; the hash split is explicit and
reproducible.

## Model mapping

- Ke: `dg(seq; temp = 37.0, molecule = :dna)` (default 1 M Na⁺ reference
  state) compared with the derived `dG_37_1M_Na_kcal_mol` target. Buffer-fit
  `dG_37_kcal_mol`/`Tm_C` values remain available for a separate experimental
  condition report and are not mixed into this metric.
- Vallone: `dg(seq; temp = 20.0, molecule = :dna, salt = 115.0)` compared
  separately with `deltaG_vH_293K_kcal_mol` (two-state optical) and
  `deltaG_cal_293K_kcal_mol` (model-independent DSC). Phosphate, EDTA and pH
  7.5 are not represented by the monovalent salt model; this is an explicit
  limitation. No constants or model parameters are tuned.

## Files and reproduction

- `data/ke2025_array_melt.tsv` — full 27,732-row curated table.
- `data/ke2025_array_melt_core.tsv` — 344-row CI subset.
- `data/vallone1999_dna_hairpins.tsv` — 28-row curated table.
- `extract/extract_ke2025_array_melt.py` — stdlib-only ZIP/CSV extractor.
- `extract/select_ke2025_core.py` — deterministic core selector.
- `extract/extract_vallone1999.jl` — Julia text-table extractor.
- `checks/check_ke2025_array_melt_data.jl`,
  `checks/check_ke2025_array_melt.jl`,
  `checks/check_vallone1999_data.jl`, `checks/check_vallone1999.jl`.

```bash
python3 test/gold/layer6_dna_hairpin/extract/extract_ke2025_array_melt.py \
    docs/papers/ke2025_SuppMaterials.zip \
    > test/gold/layer6_dna_hairpin/data/ke2025_array_melt.tsv
python3 test/gold/layer6_dna_hairpin/extract/select_ke2025_core.py \
    test/gold/layer6_dna_hairpin/data/ke2025_array_melt.tsv \
    > test/gold/layer6_dna_hairpin/data/ke2025_array_melt_core.tsv
julia --startup-file=no --project=. test/gold/layer6_dna_hairpin/extract/extract_vallone1999.jl \
    docs/papers/text/vallone1999.txt \
    > test/gold/layer6_dna_hairpin/data/vallone1999_dna_hairpins.tsv
julia --startup-file=no --project=. test/gold/layer6_dna_hairpin/checks/check_ke2025_array_melt_data.jl
julia --startup-file=no --project=. test/gold/layer6_dna_hairpin/checks/check_ke2025_array_melt.jl
julia --startup-file=no --project=. test/gold/layer6_dna_hairpin/checks/check_vallone1999_data.jl
julia --startup-file=no --project=. test/gold/layer6_dna_hairpin/checks/check_vallone1999.jl
```
