# <div align="center"> <img src="docs/src/assets/logo.png" alt="SeqFold.jl" width="500"></img></div>

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://phlaster.github.io/SeqFold.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://phlaster.github.io/SeqFold.jl/dev/)
[![Build Status](https://github.com/phlaster/SeqFold.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/phlaster/SeqFold.jl/actions/workflows/CI.yml?query=branch%3Amaster)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![codecov](https://codecov.io/gh/phlaster/SeqFold.jl/graph/badge.svg?token=TYO912E867)](https://codecov.io/gh/phlaster/SeqFold.jl)
[![License](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

## What is SeqFold.jl?

`SeqFold.jl` is a high-performance, dependency-free Julia library for predicting
nucleic-acid secondary structures and calculating melting temperatures. It
implements Zuker-style dynamic programming with nearest-neighbour thermodynamic
parameters for DNA (SantaLucia, 2004) and RNA (NNDB Turner, 2004), and provides
explicit control over the ionic conditions used for $T_m$ calculations.

> **For PCR primer construction and degenerate IUPAC bases see
> [DePPA.jl](https://github.com/phlaster/DePPA.jl), which builds on SeqFold.jl.**

## Why Julia?

Computational biology benefits from tools that are both fast and transparent: an
algorithm should be readable in the language of the paper and still run at
native speed on real datasets. Julia occupies this middle ground well. It
combines a high-level, mathematically expressive syntax with a compiler that
produces efficient native code, making it possible to prototype a model and
ship the same implementation as a reusable library.

The Julia ecosystem already has strong foundations in scientific computing, but
bioinformatics tooling remains comparatively sparse. We believe the language
deserves a broader bioinformatics ecosystem — packages that are well-tested,
independently validated, and pleasant to compose. `SeqFold.jl` is our
contribution in that direction: a dependency-free folding and melting-temperature
library designed both for direct analysis and as a building block for downstream
packages such as [DePPA.jl](https://github.com/phlaster/DePPA.jl).

## Genesis and relation to `seqfold`

`SeqFold.jl` began as a port of the ideas and algorithmic foundations of the
Python [`seqfold`](https://github.com/Lattice-Automation/seqfold) library, but
it has since outgrown that origin. The folding core and thermodynamic model are
now developed independently against an external gold-validation base (NNDB
Turner 2004, SantaLucia 2004, Owczarzy 2004/2008). It is no longer a port of an
algorithm, but an independent scientific library intended to be extended and
embedded in downstream bioinformatics software. In accuracy it surpasses the
original implementation on the structural benchmarks, and it delivers high
performance — faster than Python `seqfold` 0.10.2 on the short and heavy
benchmark subsets and broadly comparable across sequence lengths, while
substantially faster than the original `seqfold` 0.9.0 package. For the benchmark setup,
version-specific numbers and validation details, see the
[comparison with `seqfold`](https://phlaster.github.io/SeqFold.jl/stable/comparison/)
section in the documentation.

## Highlights

- Zuker-style secondary structure prediction for DNA and RNA, with dot-bracket
  output and per-element free-energy decomposition.
- DNA melting-temperature calculation with explicit salt, Mg²⁺, dNTP and
  oligomer-concentration control, with PCR/standard presets and fully custom
  `MeltingConditions`.
- Thermodynamic parameter tables verified against independent primary-source
  gold data (NNDB Turner 2004, SantaLucia 2004); melting-temperature predictions
  checked against Owczarzy 2004/2008 experimental datasets.
- No external dependencies beyond the Julia standard library.
- Extensible public API used by downstream packages such as
  [DePPA.jl](https://github.com/phlaster/DePPA.jl).

## Installation

```julia
julia> ]
pkg> add SeqFold
```

or from a Julia script:

```julia
using Pkg
Pkg.add("SeqFold")
```

## Documentation

- [Home and overview](https://phlaster.github.io/SeqFold.jl/stable/)
- [Melting temperature calculation](https://phlaster.github.io/SeqFold.jl/stable/tm/)
- [Sequence folding](https://phlaster.github.io/SeqFold.jl/stable/fold/)
- [Utility functions](https://phlaster.github.io/SeqFold.jl/stable/utils/)
- [Validation and gold baseline](https://phlaster.github.io/SeqFold.jl/stable/validation/)
- [Comparison with `seqfold`](https://phlaster.github.io/SeqFold.jl/stable/comparison/)
- [Usage from Python via juliacall](https://phlaster.github.io/SeqFold.jl/stable/juliacall/)
- [Citations](https://phlaster.github.io/SeqFold.jl/stable/citations/)

## License

MIT — see [LICENSE](LICENSE).
