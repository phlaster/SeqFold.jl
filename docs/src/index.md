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
- [Scope and limitations](scope.md) — supported calculations and known model limits.
- [Validation and gold baseline](validation.md) — independent primary-source
  gold data, Layer 1 constants and methodology.
- [Comparison with `seqfold`](comparison.md) — accuracy/runtime comparison,
  microbenchmark chart and relation to the original library.
- [Calling from other languages](juliacall.md) — Python (juliacall) and R
  (JuliaCall).
- [Citations and references](citations.md) — underlying literature.

## API stability and compatibility

Public API is the exported names plus the names marked `public` in
[`src/SeqFold.jl`](https://github.com/phlaster/SeqFold.jl/blob/master/src/SeqFold.jl):
result types and enum constants, workspaces, batch entry points, caches,
sequence utilities and documented getters/setters. Other types and fields
(for example DP caches and internal context/scratch structures) are
implementation details. Function docstrings document argument units, return
values and raised exception types; extended model limits are in
[Scope and limitations](scope.md).

Before 1.0, minor releases may include API changes required for stabilization,
documented in release notes. From 1.0 onward SemVer applies: breaking public API
changes require a major release; backwards-compatible additions are minor,
fixes/docs are patches. Deprecated public names are documented and kept for at
least one minor release when practical. A public API or result-type change
requires a downstream DePPA.jl compatibility review.

`tm_cache`, `gc_cache` and `dg_cache` remain public utilities; their matrix
shapes and `dg_cache` boundary caveat are documented in the function
docstrings. `src/` intentionally stays a flat set of cohesive files before 1.0;
internal file boundaries are not public API.

For PCR primer construction and degenerate IUPAC bases see
[DePPA.jl](https://github.com/phlaster/DePPA.jl), built on SeqFold.jl.

```@docs
SeqFold
```
