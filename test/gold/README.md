# Gold verification base — Layer 1 (parameter constants)

This directory holds externally sourced reference values used to verify
SeqFold's thermodynamic constants. Layer 1 checks the parameter tables
themselves against a published database, independently of any other
implementation (in particular, not by copying `seqfold.py` output).

## Files

- `extract_nndb_turner2004.py` — converts the NNDB Turner 2004 plain-text
  parameter files into `nndb_turner2004_rna.tsv`.
- `nndb_turner2004_rna.tsv` — extracted RNA reference values (ΔG°37, ΔH°,
  and the source table file), keyed in SeqFold's lookup format.
- `check_nndb_turner2004.jl` — standalone check against
  `SeqFold.RNA_ENERGIES` (run with `julia --project=.`).

## Source

Nearest Neighbor Database (NNDB), Mathews lab:
<https://rna.urmc.rochester.edu/NNDB/>

Parameter set: **RNA (Turner 2004)**, reference:

> Mathews, D.H., Disney, M.D., Childs, J.L., Schroeder, S.J., Zuker, M. and
> Turner, D.H. (2004) Incorporating chemical modification constraints into a
> dynamic programming algorithm for prediction of RNA secondary structure.
> *Proc. Natl. Acad. Sci. USA* **101**, 7287–7292.

Files downloaded 2026-12-16 from
`https://rna.urmc.rochester.edu/NNDB/parameter_tables/turner_2004_rnastructure/`.

To regenerate the TSV, download the twelve `turner_2004_*.txt` files listed
in `FILES` of the extraction script into a directory `RAW_DIR`, then:

```bash
python3 test/gold/extract_nndb_turner2004.py RAW_DIR \
    > test/gold/nndb_turner2004_rna.tsv
julia --project=. test/gold/check_nndb_turner2004.jl
```

## Covered tables and key conventions

| TSV `table` | SeqFold field | Rows | Notes |
|---|---|---:|---|
| `NN` | `RNA_NN` | 16 | canonical Watson–Crick/GU stacks |
| `INTERNAL_MM` | `RNA_INTERNAL_MM` | 20 | non-canonical (GU-containing) stacks from the same NNDB stack table; SeqFold stores zero-filled entries for other keys |
| `TERMINAL_MM` | `RNA_TERMINAL_MM` | 96 | terminal mismatches |
| `DE` | `RNA_DE` | 48 | dangling ends; NNDB lists both orientations |
| `LOOP` | `RNA_{INTERNAL,BULGE,HAIRPIN}_LOOPS` | 85 | key `KIND:size` (sizes up to 30) |
| `TRILOOP` / `TETRALOOP` / `HEXALOOP` | — | 22 | present in NNDB, not represented in the current SeqFold model (skipped by the check) |

NNDB matrices are indexed by the two variable bases of the block header; the
extraction script maps each cell to SeqFold's `XY/ZW` lookup key. Dangle
blocks come in two orientations (`AX/B` -> `AX/B.`, `A/BX` -> `A./BX`).

## Result

`check_nndb_turner2004.jl` checks **265** entries:

- max |ΔG°37| deviation: **0.0152 kcal/mol** (table rounding)
- max |ΔH°| deviation: **0.0000 kcal/mol**
- 0 failures

Tolerances are set to the rounding of the NNDB tables (ΔG°37 and ΔH° to
0.1 kcal/mol; SeqFold ΔH/ΔS also to 0.1): ΔG tolerance 0.08 kcal/mol,
ΔH tolerance 0.11 kcal/mol.

## Known differences / gaps (not failures)

- **RNA special hairpin loops** (triloop/tetraloop/hexaloop bonuses) are in
  NNDB Turner 2004 but not in `SeqFold.RNA_ENERGIES`; this parity with
  `seqfold.py` is a documented model gap.
- **RNA multibranch parameters** in `src/rna.jl` are `(2.5, 0.1, 0.4, 2.0)`
  (Ward et al. 2017 linear refit, per `src/fold.jl` docstring), not the NNDB
  Turner 2004 values (`a=9.25`, `b=0.91`, `c=-0.63`, `strain=3.14`). This is
  intentional; validating it needs a separate reference.
- **DNA tables are not validated against NNDB here.** NNDB's DNA section is
  the *RNAstructure* DNA parameter set (Reuter & Mathews 2010), which uses
  different loops/terminal-mismatch/dangle values from the parameter set
  cited by SeqFold (`SantaLucia & Hicks 2004`, plus Allawi & SantaLucia,
  Bommarito 2000, SantaLucia & Peyret 2001 for mismatch/dangle tables).
  A comparison confirmed the DNA stack table differs in ΔH/ΔS from NNDB
  DNA while matching SantaLucia & Hicks 2004, so NNDB DNA values must not be
  used to change SeqFold's DNA constants. DNA gold extraction from the
  primary papers is still to do.
- **DNA loop tables** in `src/dna.jl` carry ΔH = 0 and encode only ΔG°37 via
  ΔS (temperature dependence of DNA loop penalties is therefore absent by
  construction). This should be kept in mind when validating at temperatures
  other than 37 °C.
