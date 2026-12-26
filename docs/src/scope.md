# Scope and limitations

## Supported calculations

- DNA melting temperature: `tm`, `tm_cache`, `tm_batch`, `TmWorkspace`.
- DNA/RNA secondary-structure folding: `fold`, `dg`, `dg_cache`, `fold_batch`,
  `dg_batch`, `FoldWorkspace`.
- Sequence utilities: `complement`, `revcomp`, `gc_content`, `gc_cache`.

`tm` is a DNA duplex calculation. RNA/RNA and DNA/RNA hybrid Tm are outside the
current scope; no experimental gold dataset for them is included.

## Folding model boundaries

- RNA parameters follow NNDB Turner 2004: special hairpins, AU/GU helix-end
  penalties, first-mismatch/closure/C-loop penalties, NNDB internal-loop tables,
  multibranch initiation and the 1.75 RT large-loop continuation.
- Multibranch/exterior stacking uses the legacy `_stack` approximation; full
  NNDB stacking configurations and coaxial stacking are not implemented.
- ArchiveII regression baselines on the current gold sets are mean F1 0.506
  (80 RNA), 0.433 (heavy 125), 0.352 (extended 234). Weak extended families
  include tmRNA (F1 0.103) and group I intron (0.210); long RNAs (251–512 nt)
  have F1 0.239. These are known limitations of the simplified stacking model,
  not tuned targets.
- The routine 80-RNA gate runs in `Pkg.test()`; heavy and extended ArchiveII
  checks are standalone pre-release checks. Their regression floors are
  documented in `test/gold/BASELINE.md`.

## DNA parameter policy

- DNA nearest-neighbour, loop and terminal-mismatch tables are checked against
  SantaLucia & Hicks (2004) and SantaLucia & Peyret (2001) in Layer 1 gold.
- Terminal mismatch `GG/CG` uses the documented patent Table 1 reconstruction:
  ΔH = -6.9, ΔS = -19.2 kcal/mol; the literal patent Table 2 value remains in
  the source TSV and the correction is in the gold corrections TSV.
- `DNA_MULTIBRANCH_S2` is extracted for reference; DNA multibranch currently
  uses a linear fit, not a Table S2 lookup.
- DNA loop sizes outside Table 4 are extrapolated; 35/39 are within 0.1 kcal/mol
  of Equation 7 (max 0.234 kcal/mol), and these extrapolations are not asserted
  by the Layer 1 TSV.
- Folding salt correction is opt-in DNA-only monovalent (50–1100 mM, SantaLucia
  & Hicks 2004 Eqs. 4–5); default folding remains the exact 1 M NaCl reference.
  Explicit RNA salt throws `ArgumentError`.
- Terminal dangling ends are opt-in DNA support (`overhangs=true`, Bommarito
  et al. 2000); default equal-length behavior is unchanged.

## Known gaps / future work

- Newer DNA parameter sets and GC-rich accuracy improvements.
- Full NNDB coaxial/stacking configurations and other 1.x RNA model work.
- RNA/RNA and DNA/RNA Tm parameterization and experimental validation.
- Peak RSS and batch scaling diagnostics are in
  [`test/benchmarks/peak_rss.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/benchmarks/peak_rss.md)
  and [`test/benchmarks/batch_scaling.md`](https://github.com/phlaster/SeqFold.jl/blob/master/test/benchmarks/batch_scaling.md).
