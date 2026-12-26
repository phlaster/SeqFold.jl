# DNA `tm` dangling-end/overhang specification (Bommarito et al. 2000)

Status: proposed specification and API contract (before implementation).
Branch: `feat/tm-dangling-ends`, based on `dev`.

## 1. Primary source and provenance

Reference: Bommarito S, Peyret N, SantaLucia J Jr (2000) "Thermodynamic
parameters for DNA sequences with dangling ends." *Nucleic Acids Research*
28(9):1929–1934, doi:10.1093/nar/28.9.1929 (PMC103285).

Local source check: `docs/papers/` has no Bommarito 2000 PDF/HTML at spec time
(it contains NNDB Turner dangle files only). The article HTML was retrieved
from `https://pmc.ncbi.nlm.nih.gov/articles/PMC103285/` with `curl --max-time
20` to `/tmp/bommarito/bommarito2000.html` (provenance only; `docs/papers/`
is gitignored and no paper copy is committed).

Primary-source findings used by this spec:

- The paper reports **32 single-nucleotide DNA dangling ends** on a Watson–
- Crick closing base pair, measured in 1 M NaCl / 20 mM sodium cacodylate /
  0.5 mM Na2EDTA, pH 7.0.
- The top strand in the paper's tables is 5′→3′; a dangling end is the unpaired
  terminal nucleotide adjacent to the duplex closing base pair.
- The paper decomposes duplex thermodynamics with a nearest-neighbour model
  (Eq. 6): core initiation, symmetry, core stacks and dangling-end terms are
  additive. Dangling-end contributions are obtained by subtracting core
  thermodynamics from the sequence with dangling ends (Eq. 4).
- Only one dangling nucleotide adjacent to the closing pair is modeled:
  "additional thermodynamic contributions from additional dangling bases can
  sometimes be significant … but are neglected with the model presented here."
- The paper notes that two dangling ends can affect probe–target hybridization
  by up to +0.96 to −1.92 kcal/mol, i.e. it treats one dangling end at each end
  additively in this nearest-neighbour approximation.
- DNA only. No RNA dataset or RNA model is part of this specification.

## 2. Reconciliation with existing tables and gold

- `src/dna.jl` `DNA_DE` is labeled Bommarito et al. (2000). It currently has
  **64 keys**: the 32 canonical dangling-end entries plus 32 reverse-string
  aliases generated in `src/dna.jl`; `DNA_DE_LUT` in `src/lookups.jl` encodes
  all 64 (`.` maps to code 0).
- `test/gold/layer1_constants/data/santalucia2004_dna.tsv` contains **32 DE
  entries** from SantaLucia & Hicks (2004) Table 3 (p. 426), which reproduces
  the Bommarito 2000 values; the existing Layer-1 gold check verifies those 32
  entries and currently reports `DE: n=32, max |ΔG37|=0.061, max |ΔH|=0.0`.
- Therefore no new table extraction or table mutation is needed: implementation
  must consume `DNA_DE_LUT`/`DNA_DE` as-is and the existing Layer-1 check
  remains the strict literature contract for those values.

## 3. Decision record (decision-arbiter)

Model: `google/gemini-decision-2-20261215`.
Request written to `/tmp/decision_tm_dangles.json` (not committed).

### Public API form — choice A, confidence 0.822

**A:** add an opt-in keyword `overhangs::Bool = false` to
`tm(seq1, seq2; conditions=:pcr, overhangs=false, kwargs...)` and
`tm_cache(seq1, seq2; conditions=:pcr, overhangs=false, kwargs...)`.

- Default `overhangs=false` preserves the current contract exactly, including
  `DimensionMismatch` for unequal-length inputs and all equal-length outputs.
- With `overhangs=true`, callers provide **aligned strings of equal length**
  using `'.'` gaps only at terminal positions. The alignment convention is the
  existing `tm` convention: `seq1` is the top strand written 5′→3′, `seq2` is
  the aligned bottom strand written 3′→5′ (same-order complement when perfectly
  paired). `'.'` represents a missing nucleotide in that column.
- Example: top `AAGC` / bottom `TTCG` is a 4-bp duplex. A top 5′ dangling `A`
  is `seq1="AAAGC"`, `seq2=".TTCG"` (gap at bottom column 1); a top 3′ dangling
  `A` is `seq1="AAGCA"`, `seq2="TTCG."` (gap at bottom column 5). Bottom
  dangling bases are represented by a dot in the top string at that terminal
  column.

Probabilities: A 0.822, C 0.137, D 0.027, B 0.014 (C was a separate
`tm_overhang` function; D was implicit unequal-length alignment).

### Default unequal-length behavior — choice A, confidence 0.715

**A:** keep `DimensionMismatch` for unequal-length raw strings by default; only
dot-gap-aligned input under `overhangs=true` is accepted. Existing error tests
(`tm("ACT","ACGGT")`, `tm_cache("ACT","ACGGT")`) must remain unchanged.

### Model rules — choice A, confidence 0.970

**A:** DNA only; count only the dangling nucleotide adjacent to each terminal
base pair (overhang length >1: extra bases ignored); sum both-end contributions
additively; initiation/terminal penalties and symmetry use the core paired
duplex (gaps excluded); no double counting; existing salt/salt-free behavior
applies.

## 4. Adopted implementation contract

1. **Validation with `overhangs=true`:**
   - both strings must have the same length (otherwise `DimensionMismatch`);
   - `.` is accepted only as a terminal gap, never in the paired core;
   - no column may have `.` in both strings;
   - the paired core (columns where both bases exist) must be contiguous and at
     least 2 bases long;
   - before and after the paired core, at most one strand may carry bases in a
     terminal overhang run (no mixed top/bottom overhang runs at the same end);
   - any invalid character still throws the existing `ArgumentError`
     (`Incorrect character ... in DNA sequence`).
   - Single-strand `tm(seq)`/`tm_cache(seq)` are unchanged and do not accept
     overhang syntax.
2. **Core thermodynamics:** run the existing initiation, terminal AT/GC,
   terminal mismatch/internal mismatch/stack and symmetry logic on the paired
   core columns only. GC fraction and sequence length passed to
   `_calc_tm`/salt correction use the paired core length (not overhang bases).
   Self-complementarity is evaluated on the paired core using the existing
   `seq2[i] == seq1[n+1-i]` test.
3. **Dangling-end terms:** each end with a terminal overhang contributes at most
   one term, using the dangling nucleotide adjacent to the terminal base pair
   and the terminal base pair itself:
   - left/top 5′ overhang: window `(top[p-1], top[p]) / ('.', bottom[p])`;
   - left/bottom overhang: window `('.', top[p]) / (bottom[p-1], bottom[p])`;
   - right/top 3′ overhang: window `(top[q], top[q+1]) / (bottom[q], '.')`;
   - right/bottom overhang: window `(top[q], '.') / (bottom[q], bottom[q+1])`;
   where `p..q` is the paired core. Look up the corresponding `DNA_DE_LUT` index
   (`_bp_index` with code 0 for `.`) and add its `(ΔH, ΔS)` to the duplex
   thermodynamics. Missing/NaN entries are an error (should not occur for the
   32 canonical + aliases).
4. **Overhang length >1:** only the column adjacent to `p` (left) or `q` (right)
   contributes; farther unpaired bases are ignored per the selected model.
5. **Both ends:** if both left and right overhangs exist, add both dangling-end
   terms. Do not count a dangling base twice.
6. **Salt correction:** existing `tm` salt logic and conditions handling remain
   unchanged; the `salt` keyword added for `fold` is not part of `tm` (tm uses
   `MeltingConditions`).

## 5. Worked manual example (for tests and docs)

Core duplex `seq1="AAGC"`, `seq2="TTCG"` (top 5′→3′, bottom 3′→5′; 4 paired
columns, 3 stacks; `conditions=:std`):

- core `ΔH = -22.8`, `ΔS = -65.5`, GC fraction `0.5`, core length `4`, not
  self-complementary; expected `tm = -55.6 °C` with `:std`.
- Top 5′ dangling `A`: `seq1="AAAGC"`, `seq2=".TTCG"`. Left window key is
  `"AA/.T"`, `DNA_DE` value `(ΔH=0.2, ΔS=2.3)`, `ΔG37 = -0.51 kcal/mol`.
  Expected `tm = -52.6 °C` with `:std` (manual `ΔH=-22.6`, `ΔS=-63.2`).
- Top 3′ dangling `A`: `seq1="AAGCA"`, `seq2="TTCG."`. Right window key is
  `"CA/G."`, `DNA_DE` value `(ΔH=-5.9, ΔS=-16.5)`, `ΔG37 = -0.78 kcal/mol`.
  Expected `tm = -38.2 °C` with `:std` (manual `ΔH=-28.7`, `ΔS=-82.0`).
- A two-base top 5′ overhang (e.g. `"AAAAGC"` / `"..TTCG"`) must give the same
  result as the one-base overhang `"AAAGC"` / `".TTCG"` (extra base ignored).
- Both ends: add both corresponding `(ΔH, ΔS)` terms once each.

## 6. Out of scope / limitations

- Only terminal single-nucleotide dangling ends from Bommarito 2000; overhang
  bases beyond the adjacent nucleotide are ignored by this model.
- No RNA, RNA/DNA hybrid, circular/plasmid or internal-gap handling.
- Does not change folding `fold`/`dg`/`dg_cache` (they already use `DNA_DE` in
  their own energy path), the salt model, or the `tm` equal-length API.
