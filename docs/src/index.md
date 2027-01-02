# SeqFold.jl

SeqFold.jl is a dependency-free Julia package for nucleic-acid secondary-structure
prediction and DNA melting-temperature calculation, based on Zuker-style dynamic
programming with nearest-neighbour thermodynamics (Turner 2004 for RNA,
SantaLucia & Hicks 2004 for DNA).

```julia
using SeqFold

tm("GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT")
# 79.8
```

For PCR primer construction and degenerate IUPAC bases, see the separate
[DePPA.jl](https://github.com/phlaster/DePPA.jl) project. SeqFold.jl does not
depend on it.

## Documentation guide

- [Melting Temperature](tm.md) — $T_m$ presets, custom buffer conditions and
  experimental validation against Owczarzy datasets.
- [Sequence Folding](fold.md) — Zuker-style folding, dot-bracket output and
  ArchiveII structural validation.
- [Batch API](batch.md) — reusable workspaces and in-place batch entry points.
- [Command-line interface](cli.md) — `seqfold-jl tm|dg|fold` CLI, FASTA/stdin batch input and output formats.
- [Utility functions](utils.md) — sequence utilities and public helpers.
- [Validation and gold baseline](validation.md) — independent primary-source
  gold data, Layer 1 constants and methodology.
- [Comparison with `seqfold`](comparison.md) — accuracy/runtime comparison,
  microbenchmark chart and relation to the original library.
- [Calling from other languages](juliacall.md) — Python (juliacall) and R
  (JuliaCall).
- [Citations and references](citations.md) — underlying literature.

## Scope and limitations

`SeqFold.jl` covers DNA melting temperature (`tm`, batch/workspace APIs) and
DNA/RNA secondary-structure folding (`fold`, `dg`, batch/workspace APIs), with
an optional dependency-free `seqfold-jl` CLI. RNA/RNA and DNA/RNA hybrid `Tm`
are outside the current scope.

Folding uses NNDB Turner 2004 RNA parameters (special hairpins, helix-end and
loop penalties, internal-loop tables, multibranch initiation and 1.75 RT
large-loop continuation) and SantaLucia & Hicks 2004 DNA parameters. Multibranch
and exterior stacking still use a simplified legacy stacking approximation;
full NNDB stacking configurations and coaxial stacking are not implemented.
ArchiveII baseline F1 is 0.506 (80 RNA), 0.433 (heavy 125) and 0.352 (extended
234); weak long/structured families (e.g. tmRNA 0.103, group I intron 0.210,
long RNAs 0.239) are known limits. The routine 80-RNA gate runs in `Pkg.test()`;
heavy/extended sets are standalone pre-release checks.

DNA parameter policy: NN/loop/terminal-mismatch tables are checked against
SantaLucia & Hicks (2004) and SantaLucia & Peyret (2001); terminal mismatch
`GG/CG` uses the documented Table 1 reconstruction (ΔH = -6.9, ΔS = -19.2
kcal/mol); `DNA_MULTIBRANCH_S2` is extracted for reference while the model uses
a linear fit; DNA loop sizes outside Table 4 are extrapolated and not asserted
in the Layer 1 TSV. Folding salt correction is opt-in DNA-only monovalent
(50–1100 mM, SantaLucia & Hicks 2004 Eqs. 4–5); terminal dangling ends are
opt-in DNA support (`overhangs=true`, Bommarito et al. 2000). Default folding
remains the 1 M NaCl reference and equal-length behavior.

### Future work

- Newer DNA parameter sets and GC-rich accuracy improvements.
- Full NNDB coaxial/stacking configurations and other RNA model work.
- RNA/RNA and DNA/RNA `Tm` parameterization and experimental validation.
- Peak RSS and batch scaling diagnostics are tracked under
  [`test/benchmarks/`](https://github.com/phlaster/SeqFold.jl/tree/master/test/benchmarks).

```@docs
SeqFold
```
