# Layer 4: ionic folding validation (experimental hairpin data)

Primary source for the initial RNA Mg²⁺ hairpin table:

- Kuznetsov, Ren, Woodson & Ansari (2008), *Loop dependence of the
  stability and dynamics of nucleic acid hairpins*, Nucleic Acids Research
  36(4):1098–1112, DOI `10.1093/nar/gkm1083`, PMC2275088.
  Local reference copy: `docs/papers/kuznetsov2007.pdf` (submission-year file
  name); extracted text: `docs/papers/text/kuznetsov_pdf.txt`.

The data file `data/kuznetsov2008_rna_hairpins.tsv` transcribes Table 1 for
the RNA hairpins in `2.5 mM MgCl₂` (10 mM Tris–HCl pH 7.5 buffer), with loop
sizes 4, 9, 19, and 34 nt. Sequences are from the Materials and Methods
section (`5'-rCGAUCUU(U_j)CCGAUCG-3'`, `j = 0, 5, 15, 30`).

Signs/conventions:
- The table values are copied as printed in the primary source; the
  van't Hoff enthalpy (`ΔH_vH`) is negative as printed. Do not silently
  convert to folding/unfolding ΔG without documenting the relation.
- These are hairpin RNA measurements (not duplexes and not the DNA subset of
  the same table); keep the RNA Mg²⁺ split separate.

Additional primary datasets (Williams & Hall 1996 NaCl RNA hairpins; Vieregg
et al. 2007 reference-state RNA hairpins; Strom 2015/O'Connell 2019
bulge/internal-loop Mg data) are tracked as follow-up research rather than
being added to this merge scope before their sequences/units are verified.
Existing reference-state gold layers must not be modified to fit ionic
observations.

Current validation gate: the two RNA rows with loop sizes within the published
Tan & Chen (2008) applicability range (4 and 9 nt; N = loop + 2 <= 20) are used
to validate the opt-in hairpin ionic correction. The current gate requires
MAE <= 1.2 kcal/mol and max |error| <= 1.5 kcal/mol; the current observed MAE is
0.63 kcal/mol. Larger-loop rows are retained as experimental observations but
are outside the current model range and are not used for that gate.