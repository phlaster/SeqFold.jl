# API contracts: errors and boundaries

This page records the public exception and boundary contracts exercised by the
test-suite. Exact exception **types** are part of the contract; human-readable
messages may be refined, but callers should not rely on their wording.

## Public surface

Exported functions:
`tm`, `MeltingConditions`, `fold`, `dg`, `dot_bracket`, `tm_batch`,
`dg_batch`, `fold_batch`.

Public non-exported names:
`FoldElement`, `batch!`, `complement`, `revcomp`, `gc_content`,
`tm_cache`, `gc_cache`, `dg_cache`, `AbstractBatchWorkspace`, `TmWorkspace`,
`FoldWorkspace`.

Internal DP/context types (`DPState`, `DPCache`, `DPStore`, `FoldScratch`,
`FoldThermoContext`) are implementation details and are not part of the public
API.

## Error table

| Operation / input | Exception |
|---|---|
| `fold`/`dg`/`dg_cache`: invalid sequence characters, empty sequence or `< 2` bases | `ArgumentError` |
| `fold`/`dg`/`dg_cache`: `temp` outside `[-50, 150]` °C | `ArgumentError` |
| `fold`/`dg`/`dg_cache`: invalid `molecule` value | `ArgumentError` |
| `fold`/`dg`/`dg_cache`: wrong `molecule` keyword type (e.g. `1`) | `TypeError` |
| `FoldWorkspace`: invalid `molecule` value or type | `ArgumentError` |
| `fold`/`dg`/`dg_cache`: `salt` non-`Real`, non-finite, outside `50`–`1100` mM, or explicit salt for RNA | `ArgumentError` |
| `tm`/`tm_cache`: invalid DNA characters, empty sequence or `< 2` bases | `ArgumentError` |
| `tm`/`tm_cache`: unequal raw sequence lengths, including `overhangs=true` | `DimensionMismatch` |
| `tm`/`tm_cache` with `overhangs=true`: internal gap, gap-gap column, mixed terminal strands, or paired core `< 2` bp | `ArgumentError` |
| `tm`/`tm_cache`: non-`Bool` `overhangs` keyword | `TypeError` |
| `MeltingConditions`: negative concentration | `DomainError` |
| `MeltingConditions`: both strand concentrations zero | `ArgumentError` |
| `MeltingConditions`: no cations and zero Mg | `ArgumentError` |
| `MeltingConditions`: unknown override keyword | `ArgumentError` |
| Unknown preset name (e.g. `MeltingConditions("foo")` / `conditions=:bogus`) | `MethodError` |
| `tm`/`tm_cache`: unknown `conditions` override keyword | `ArgumentError` |
| `tm`/`tm_cache` single-strand non-ASCII input | `ErrorException` for the single-string `tm(seq)` path; `ArgumentError` for pair forms |
| `complement`/`revcomp`: non-ASCII string | `ErrorException` |
| `batch!` / `*_batch`: `ntasks` invalid (`< 1`, greater than threads, unknown symbol/string) | `ArgumentError` |
| `batch!` / `*_batch`: output length or paired input vector length mismatch | `DimensionMismatch` |
| `tm_batch(seqs; overhangs=true)` (single-sequence form) | `ArgumentError` |
| `dg_batch`/`fold_batch`: explicit salt for RNA or invalid salt | `ArgumentError` |

## Boundary contract

- `fold`/`dg`/`dg_cache`: `temp` is accepted on the closed interval
  `-50 ≤ temp ≤ 150` °C; folding temperatures are passed in °C at the API and
  converted to Kelvin internally.
- `salt`: `nothing` selects the 1 M NaCl reference; explicit DNA salt accepts
  `50 ≤ salt ≤ 1100` mM (0.05–1.1 M total monovalent cations). Explicit salt
  on RNA is rejected with `ArgumentError`. Batch `FoldWorkspace`,
  `dg_batch` and `fold_batch` use the same `salt` contract.
- `tm`/`tm_cache`: pair input is aligned with `seq1` top 5′→3′ and `seq2`
  bottom 3′→5′; equal-length pair strings are required unless the opt-in
  `overhangs=true` mode uses equal-length strings with terminal `.` gaps.
  `overhangs=true` accepts only terminal gaps, rejects internal/gap-gap
  columns and requires a paired core of at least 2 bp. `tm_batch` and
  `TmWorkspace` support `overhangs=true` for pair input and reject the
  single-sequence form.
- Short `fold`/`dg` sequences: a sequence shorter than 5 nt cannot form a
  hairpin; `fold` returns a placeholder `FoldElement` with energy `-Inf` and
  `dg` returns `-Inf`. `dg_cache` entries for `j < i` and single positions are
  `NaN`, while interval entries with `j - i < 4` are `Inf`.
- `FoldElement`: immutable struct with public getters `get_energy(st)`,
  `get_kind(st)`, `get_pairs(st)`, `get_detail(st)`; equality is field-wise;
  `isvalid(st)` is true only for finite-energy elements (`-Inf` defaults, `Inf`
  nulls and `NaN` are invalid). `dg` accepts any `AbstractVector{<:FoldElement}`.
- `MeltingConditions`: immutable; access conditions through
  `get_seq1_conc(mc)`, `get_seq2_conc(mc)`, `get_na(mc)`, `get_k(mc)`,
  `get_tris(mc)`, `get_mg(mc)`, `get_dntps(mc)`; units are documented in the
  type docstring.
- `TmWorkspace` / `FoldWorkspace`: use `get_conditions(ws)`,
  `get_overhangs(ws)`, `get_temp(ws)`, `get_molecule(ws)` and `get_salt(ws)`;
  mutable `FoldWorkspace` configuration uses `set_temp!(ws, temp)`,
  `set_molecule!(ws, molecule)` and `set_salt!(ws, salt)`. Internal cache/scratch
  fields are implementation details and are not part of the public API.
- Batch workspaces are reusable but not safe for concurrent external calls.
  `ntasks` selects workers within the current Julia thread pool; results
  preserve input order. Empty batch input returns an empty result vector.
- `complement`/`revcomp` convert non-ACGT characters to `N` and do not validate
  sequence alphabet; `gc_content("")` returns `NaN`.

## Verification

The contract table and boundaries are exercised by the `API contracts` testset
in `test/runtests.jl`, in addition to the function-specific testsets. Changes
to exception types or boundary values should update this page and that testset
together.


## Accessor reference

```@docs
SeqFold.FoldElementKind
SeqFold.get_energy
SeqFold.get_kind
SeqFold.get_pairs
SeqFold.get_detail
SeqFold.get_seq1_conc
SeqFold.get_seq2_conc
SeqFold.get_na
SeqFold.get_k
SeqFold.get_tris
SeqFold.get_mg
SeqFold.get_dntps
SeqFold.get_conditions
SeqFold.get_overhangs
SeqFold.get_temp
SeqFold.get_molecule
SeqFold.get_salt
SeqFold.set_temp!
SeqFold.set_molecule!
SeqFold.set_salt!
```
