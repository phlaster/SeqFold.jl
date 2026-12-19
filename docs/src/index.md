# Home

[`SeqFold.jl`](https://github.com/phlaster/SeqFold.jl) is a high-performance,
dependency-free Julia library for nucleic acid secondary-structure prediction
and melting-temperature calculation. It implements Zuker-style dynamic
programming with nearest-neighbour parameters for DNA (SantaLucia, 2004) and
RNA (NNDB Turner, 2004), with explicit control over buffer conditions for $T_m$
calculations.

> **For PCR primer construction and degenerate IUPAC bases see
> [DePPA.jl](https://github.com/phlaster/DePPA.jl), which builds on SeqFold.jl.**

## Documentation guide

- [Melting Temperature](tm.md) — $T_m$ presets, custom buffer conditions and
  experimental validation against Owczarzy datasets.
- [Sequence Folding](fold.md) — Zuker-style folding, dot-bracket output and
  ArchiveII structural validation.
- [Other Functions](utils.md) — sequence utilities and public helpers.
- [Validation and gold baseline](validation.md) — independent primary-source
  gold data, Layer 1 constants and methodology.
- [Comparison with `seqfold`](comparison.md) — accuracy/runtime comparison,
  microbenchmark chart and relation to the original library.
- [For Python users](juliacall.md) — calling SeqFold.jl from Python scripts.
- [Citations and references](citations.md) — underlying literature.

## Package overview

```@docs
SeqFold
```
