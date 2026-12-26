# SeqFold.jl

SeqFold.jl is a dependency-free Julia package for nucleic-acid secondary-structure
prediction and DNA melting-temperature calculation, based on Zuker-style dynamic
programming with nearest-neighbour thermodynamics (Turner 2004 for RNA,
SantaLucia & Hicks 2004 for DNA).

```julia
using SeqFold

tm("GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT")
# 80.4
```

## Documentation guide

- [Melting Temperature](tm.md) — $T_m$ presets, custom buffer conditions and
  experimental validation against Owczarzy datasets.
- [Sequence Folding](fold.md) — Zuker-style folding, dot-bracket output and
  ArchiveII structural validation.
- [Other Functions](utils.md) — sequence utilities and public helpers.
- [API contracts](api_contracts.md) — public exceptions and boundary values.
- [Validation and gold baseline](validation.md) — independent primary-source
  gold data, Layer 1 constants and methodology.
- [Comparison with `seqfold`](comparison.md) — accuracy/runtime comparison,
  microbenchmark chart and relation to the original library.
- [Calling from other languages](juliacall.md) — Python (juliacall) and R
  (JuliaCall).
- [Citations and references](citations.md) — underlying literature.

For PCR primer construction and degenerate IUPAC bases see
[DePPA.jl](https://github.com/phlaster/DePPA.jl), built on SeqFold.jl.

```@docs
SeqFold
```
