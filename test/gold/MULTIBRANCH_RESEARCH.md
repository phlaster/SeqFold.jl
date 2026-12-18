# Multibranch-loop research notes

Status: RNA multibranch initiation was later adopted from NNDB Turner 2004
(average asymmetry + strain), and the NNDB coaxial-stacking table is extracted
and gold-checked (`COAX` rows in `layer1_constants/data/nndb_turner2004_rna.tsv`).
The stacking-configuration model (dangles/terminal mismatches/coaxial stacking)
is the next implementation step; DNA multibranch remains research/reference only.

## Sources reviewed

1. **SantaLucia & Hicks (2004) supplemental Table S2** — *Preliminary DNA
   Multi-branched loop ΔG°37 increments in 1 M NaCl*. 5 helix counts (3–7) ×
   7 single-stranded-residue counts (0–6); footnote: add +2.6 kcal/mol to table
   values for the total multiloop penalty, use Jacobson–Stockmayer
   extrapolation above the printed range. The table is explicitly labelled
   *preliminary*; the `helices=4, SS=0` entry is anomalous (−1.0 increment,
   total 1.6).
2. **NNDB DNA (RNAstructure) multibranch page** — uses a different linear
   parameterisation: `ΔG initiation = a + b × unpaired + c × branching helices`
   with `a=3.0`, `b=0.2`, `c=0.2` kcal/mol and ΔH initiation
   `a=9.0`, `b=0`, `c=0`; plus explicit stacking configuration optimization
   (dangles/terminal mismatches/coaxial stacking).
3. **NNDB RNA (Turner 2004) multibranch page** — initiation uses
   `a + b × average asymmetry + c × branching helices + strain` with NNDB
   parameters `a=9.25`, `b=0.91`, `c=-0.63`, `strain=3.14`; also lists optimal
   stacking configurations. Not the same formula or constants as SeqFold.
4. **Ward et al. (2017)**, NAR 45:8541–8550 — compares linear vs
   logarithmic/AN multiloop models and supports the simple linear model; it
   does not publish the specific SeqFold constants `(2.5, 0.1, 0.4, 2.0)`.
5. **Liu, Diamond, Mathews (2011)**, Biochemistry 50:640–653 — experimental
   fluorescence competition and UV melting measurements of RNA three-way
   multibranch loops; provides a revised, sequence-aware model for multibranch
   loop stability. Not yet integrated in SeqFold gold.
6. **Tyagi & Mathews (2007)**, RNA 13:939 — helical coaxial stacking in RNA
   multibranch loops (model/parameters; not implemented in SeqFold).
7. **DNA junction experimental literature** — e.g. *Stability and structure of
   three-way DNA junctions containing unpaired nucleotides* (NAR 1991,
   19:759–766): adding unpaired nucleotides to a junction has measurable
   thermodynamic cost (reported ΔΔG°37 = +0.5 kcal/mol for 2→3 unpaired
   adenosines in that assay); this is an assay-specific three-way junction
   result, not a direct NN multibranch table. A 2024 Biophys. J. abstract
   (*Unfolding thermodynamics of three- and four-way DNA junctions*) was also
   noted, but the full text was not retrievable.
8. **Latest DNA folding parameter effort (2025)** — *High-throughput DNA melt
   measurements enable improved models of DNA folding thermodynamics*,
   Nat. Commun. 2025 (Array Melt; 27,732 hairpins, NUPACK-compatible `dna24`
   model): relevant to future DNA hairpin parameters, not directly a
   multibranch-loop parameter set.

## SeqFold provenance finding

PyPI historical sdists show that the multibranch model changed between
seqfold 0.3.0 and 0.3.12:

- 0.3.0: `RNA_MULTIBRANCH = (9.3, 0.91, -0.63)` and
  `DNA_MULTIBRANCH = (4.6, 0.4, 0.1)` with
  `a + b * unpaired + c * helices` (RNA values close to NNDB Turner).
- 0.3.12+: `RNA_MULTIBRANCH = (2.5, 0.1, 0.4, 2.0)` and
  `DNA_MULTIBRANCH = (2.6, 0.2, 0.2, 2.0)` with
  `a + b * len(branches) + c * unpaired`, and a special `a + d` branch when
  `unpaired == 0`.

No primary citation for the replacement constants is present in the package;
their provenance remains unverified.

## Comparison: current DNA linear model vs Table S2

For `unpaired > 0`, current energy is `2.6 + 0.2*helices + 0.2*unpaired`
(and 4.6 for `unpaired == 0`), versus Table S2 totals (`table + 2.6`):

- helices 3, 5, 6, 7: current overestimates by +0.2 kcal/mol for `U>0`;
  `U=0` matches at 4.6.
- helices 4: current overestimates by +3.0 at `U=0`, +1.4 at `U=1`,
  down to +0.4 at `U=6`.
- NNDB DNA linear model (`3.0 + 0.2U + 0.2H`) differs from both current and
  Table S2.

## Assessment

For RNA, adopting the NNDB Turner 2004 initiation model (a=9.25, b=0.91,
c=-0.63, strain=3.14 with average asymmetry and three-way strain) improved
ArchiveII F1 from 0.476 to 0.510 (80-RNA subset) and from 0.409 to 0.435
(heavy 125-RNA subset) with unchanged DNA behavior.

The available DNA sources do not agree on one multibranch parameterisation.
Table S2 is preliminary and contains an anomalous 4-way row with undefined
extrapolation/upper-bound rules; NNDB uses a different linear fit and stacking
model; direct experimental DNA multibranch-loop NN data are sparse. Therefore
Table S2 is kept as extracted reference data
(`santalucia2004_dna_supp.tsv`) and not adopted as an asserted model table or
gold check yet. A change would require an explicit decision and preferably an
independent experimental validation set.
