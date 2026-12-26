# Salt correction for `fold`, `dg` and `dg_cache` — specification and decision note

Status: proposed specification (before public API implementation).
Branch: `feat/fold-salt-correction`, based on `dev` at `246599c`.

## 1. Current state

- `fold`, `dg` and `dg_cache` use nearest-neighbour parameters at the **1 M NaCl
  reference state**: DNA from SantaLucia & Hicks (2004), RNA from NNDB Turner
  (2004). No salt correction is applied to folding energies
  (`docs/src/fold.md`).
- `tm`/`tm_cache` already implement the empirical **Owczarzy (2004, 2008)** DNA
  duplex `Tm` salt correction, including `Na + K + Tris/2`, Mg²⁺/dNTP free-Mg
  correction and GC/length terms; it is validated by the Layer-2 gold checks.
- The repository scientific-contract skill currently names Owczarzy (2008) as
  the salt-correction source of truth for the package. This specification
  distinguishes the existing `Tm` model from a folding free-energy salt model.

## 2. Primary-source evidence for folding salt correction

### SantaLucia & Hicks (2004), *Annu. Rev. Biophys. Biomol. Struct.* 33:415–440

Local text: `docs/papers/text/santalucia2004.txt` (Eqs. 4–5). The paper gives,
for a DNA duplex relative to the 1 M NaCl reference:

```text
ΔG°37[Na+] = ΔG°37[1 M NaCl] − 0.114 × (N/2) × ln[Na+]
ΔS°[Na+]   = ΔS°[1 M NaCl]   + 0.368 × (N/2) × ln[Na+]
```

where:

- `N` is the total number of phosphates in the duplex;
- `[Na+]` is the total concentration of monovalent cations from all sources;
- the same equation is stated to work for sodium, potassium and ammonium
  (J. SantaLucia, unpublished experiments);
- `ΔH°` is assumed independent of `[Na+]`, valid for total sodium
  concentrations above 0.05 M and below 1.1 M;
- the equations were derived from measurements on 26 DNA duplexes with one
  fitted parameter (0.114 / 0.368), with no Mg²⁺/dNTP term and no RNA dataset.

For a contiguous duplex of `L` base pairs, `N/2 = L − 1`, i.e. the correction is
one term per adjacent stacked base-pair step. The paper's worked example for a
6-bp duplex at 0.115 M Na⁺ (10 phosphates, `N/2 = 5`) gives:

```text
ΔG°37[0.115 M Na+] = −5.35 − 0.114 × 5 × ln(0.115) = −4.12 kcal/mol
```

Units in SeqFold tables are `ΔH` in kcal/mol and `ΔS` in cal/K/mol;
`_d_g(ΔH, ΔS, T) = ΔH − T·ΔS/1000`. Therefore a per-stack entropy correction
`ΔS_step = 0.368 × ln([Mon+])` cal/K/mol contributes
`−T × 0.368 × ln([Mon+]) / 1000` kcal/mol at temperature `T`.

### Existing `tm` model (Owczarzy 2004, 2008)

Owczarzy's equations are empirical **duplex `Tm`** corrections, including
GC/length dependence and Mg²⁺ competition. They are not a direct ΔS correction
for the secondary-structure nearest-neighbour recurrence, and no RNA dataset is
in the gold base. They remain the model for `tm`/`tm_cache`; `fold`/`dg` do not
silently switch to them.

## 3. Decision record (decision-arbiter)

Request: `/tmp/decision_fold_salt_model.json` (not committed); model
`google/gemini-decision-2-20261215`.

### Model and scope — choice A, confidence 0.797

**A:** DNA-only monovalent salt correction via SantaLucia & Hicks (2004) Eq. 5:
`ΔS += 0.368 × (N/2) × ln[Mon+]`; RNA salt conditions are explicitly rejected
until an RNA primary-source dataset/model is available; Mg²⁺/dNTP terms are out
of scope for this first folding implementation.

Probabilities: A 0.797, C 0.076, B 0.070, D 0.057.

### Structure mapping — choice A, confidence 0.455 (low/moderate confidence)

**A:** per **stacked base-pair step** (each adjacent helix stack; a duplex of
`L` bp has `N/2 = L − 1`), applied as a local stack entropy correction.

Probabilities: A 0.455, C 0.286, D 0.201, B 0.059.

The low confidence reflects that SantaLucia's equation was measured on
contiguous DNA duplexes; extending it to single-stranded secondary structures is
an explicitly documented extrapolation. Alternative mappings (per-helix segment
sum, per paired base pair, or sequence-length-only global offset) were
considered and rejected for the first implementation.

## 3b. Public API contract (task 2)

Decision record: `/tmp/decision_salt_api.json` (not committed); model
`google/gemini-decision-2-20261215`.

### API shape — choice A, confidence 0.469

**A:** add keyword `salt` to `fold`, `dg` and `dg_cache`:

```julia
fold(seq; temp=37.0, molecule=:auto, salt=nothing)
dg(seq; temp=37.0, molecule=:auto, salt=nothing)
dg_cache(seq; temp=37.0, molecule=:auto, salt=nothing)
```

- `salt === nothing` (default): reference 1 M NaCl, no correction; outputs are
  byte-identical to the current implementation.
- `salt::Real`: total monovalent cation concentration in **mM** (not Na⁺ alone;
  for buffers containing K⁺/Tris the caller supplies the total equivalent
  monovalent concentration, with Tris/2 convention as in `tm`). The value is
  converted to M for `0.368 × ln([Mon+])`.
- Supported positive range: `50 ≤ salt ≤ 1100` mM (0.05–1.1 M).
- Non-`Real`, non-finite, zero/negative or out-of-range values throw
  `ArgumentError` with an explicit message.
- Explicit `salt` for a sequence resolving to RNA (`molecule=:rna` or
  `:auto` with U/no T) throws `ArgumentError` stating that RNA salt correction
  is not supported; default `salt=nothing` RNA behavior is unchanged.
- `Mg²⁺`/`dNTP` do not appear in this folding keyword and are not accepted;
  `MeltingConditions` presets are not reused because they carry Mg/dNTP and
  duplex concentration fields that do not apply to this first folding model.
- `salt` is a numeric keyword; `Int`/float values from Python juliacall and R
  JuliaCall are accepted directly. No Symbol/String alias is needed because
  there is no enum-like choice; `molecule` keeps its existing Symbol/String
  handling.
- `fold_batch`/`dg_batch` keep their current reference behavior in this scope;
  explicit salt support for batch workspaces is a separate follow-up.

### Default representation — choice A, confidence 0.708

**A:** default `salt=nothing` means the reference state and takes the
uncorrected hot path; an explicit numeric `salt=1000` is accepted and yields the
same zero correction (`ln(1)=0`). The context cache key includes the salt value
so reference and explicit-salt contexts never mix.

## 4. Adopted specification

1. **Default path is unchanged.** If no salt conditions are requested, the
   reference state is 1 M monovalent cation (`ln(1) = 0`) and all existing
   `fold`/`dg`/`dg_cache` outputs remain byte-identical.
2. **Supported explicit condition:** total monovalent cation concentration
   `[Mon+]` in **M** for DNA, using the same buffer accounting as `tm` where
   applicable: `Na + K + Tris/2` (API units mM, converted to M); monovalent
   cations must be > 0. No Mg²⁺/dNTP term in folding.
3. **Correction:** per stacked base-pair step,
   `ΔS_step = 0.368 × ln([Mon+])` cal/K/mol. For a contiguous helix of `L`
   pairs this equals SantaLucia's `0.368 × (L − 1) × ln([Mon+])`; multiple
   helices sum their `(h − 1)` stack steps. Loops, bulges, hairpins, multibranch
   penalties and isolated pairs have no direct correction; canonical adjacent
   pair stacks (`STACK`/`STACK_DE`) carry the correction. The 2×2 internal-loop
   energy that is displayed with a `STACK` label must be treated as a loop, not
   as an adjacent stack, unless a separate source justifies otherwise.
4. **Temperature:** `ΔH` is salt-independent; the entropy correction is
   evaluated in `_d_g` at the folding temperature (so at 310.15 K the
   `0.368 × 310.15 / 1000 = 0.114` coefficient matches Eq. 4).
5. **Supported range and errors:** primary source validity is
   `0.05 ≤ [Mon+] ≤ 1.1` M. Explicit salt requests outside this range or for
   RNA are rejected with clear documented errors; default 1 M paths remain
   valid. API-level validation/error types are defined in the API contract
   (task 2).
6. **Context/caching:** `FoldThermoContext`, `FoldWorkspace` and `SeqData`
   contexts must be keyed by salt conditions (not just temperature/molecule),
   so a cached 1 M context can never leak into an explicit salt call or a
   different salt value. `tm` context/conditions cache stays separate.
7. **Gold/re-baselining:** default gold constant/Tm/ArchiveII metrics must not
   change. Explicit-salt structural/energy report runs are recorded with
   before/after metrics; gold data/tolerances are not tuned. `test/gold/BASELINE.md`
   and `docs/src/fold.md` are updated only after implementation and validation.

## 5. Reference tests planned

- Primary worked example: 6-bp duplex at 0.115 M Na⁺, 5 stacks, at 310.15 K:
  per-stack correction reproduces
  `−0.114 × 5 × ln(0.115)` / ΔG shift ≈ `−4.12` vs `−5.35` kcal/mol.
- Stack-level checks: at 1 M correction is zero; at 0.05 M and 1.1 M signs and
  monotonicity; multibranch/multiple helices count stack steps only.
- RNA explicit salt errors; default RNA remains exactly unchanged.
- Temperature dependence via `_d_g` / `fold`/`dg`/`dg_cache` consistency.
- Invalid/out-of-range monovalent conditions and `molecule`/keyword interop.

## 6. Out of scope / limitations

- Owczarzy Mg²⁺/dNTP correction for folding and RNA folding salt correction are
  not included in this first specification.
- The per-stack extrapolation to secondary structures is an explicit model
  assumption, not a direct measurement in SantaLucia & Hicks (2004); any future
  primary-source evidence should trigger a documented revision.
- `tm` salt behavior remains unchanged; this spec does not unify `tm` and `fold`
  salt models beyond using the same monovalent buffer accounting convention.
