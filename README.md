# <div align="center"> <img src="docs/src/assets/logo.png" alt="SeqFold.jl" width="500"></img></div>

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://phlaster.github.io/SeqFold.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://phlaster.github.io/SeqFold.jl/dev/)
[![Build Status](https://github.com/phlaster/SeqFold.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/phlaster/SeqFold.jl/actions/workflows/CI.yml?query=branch%3Amaster)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![codecov](https://codecov.io/gh/phlaster/SeqFold.jl/graph/badge.svg?token=TYO912E867)](https://codecov.io/gh/phlaster/SeqFold.jl)
[![License](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

## What is SeqFold.jl?

`SeqFold.jl` is a high-performance, dependency-free Julia library for nucleic
acid secondary-structure prediction and melting-temperature calculation. It
implements Zuker-style dynamic programming with nearest-neighbour parameters
for DNA (SantaLucia, 2004) and RNA (NNDB Turner, 2004), and exposes explicit
control over the ionic conditions used for $T_m$ calculations.

> **For PCR primer construction and degenerate IUPAC bases see
> [DePPA.jl](https://github.com/phlaster/DePPA.jl), which builds on SeqFold.jl.**

## Why Julia?

Computational biology benefits from tools that are both fast and transparent:
algorithms should stay readable in the language of the paper and still run at
native speed. Julia sits comfortably in that middle ground, and its ecosystem
deserves a stronger bioinformatics presence. `SeqFold.jl` aims to be part of
that: a compact, validated library useful on its own and easy to build upon.

## Highlights

- Zuker-style folding for DNA and RNA, with dot-bracket output and per-element
  free-energy decomposition.
- DNA $T_m$ calculation with salt, Mg²⁺, dNTP and oligomer-concentration
  control, plus standard and custom `MeltingConditions`.
- Thermodynamic parameters checked against independent primary-source gold data
  (NNDB Turner 2004, SantaLucia 2004), with $T_m$ validated against Owczarzy
  2004/2008 experimental datasets.
- Pure Julia, no external dependencies; extensible API used by downstream
  packages such as [DePPA.jl](https://github.com/phlaster/DePPA.jl).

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

- [Home and documentation guide](https://phlaster.github.io/SeqFold.jl/stable/)
- [Melting temperature calculation](https://phlaster.github.io/SeqFold.jl/stable/tm/)
- [Sequence folding](https://phlaster.github.io/SeqFold.jl/stable/fold/)
- [Utility functions](https://phlaster.github.io/SeqFold.jl/stable/utils/)
- [Validation and gold baseline](https://phlaster.github.io/SeqFold.jl/stable/validation/)
- [Comparison with `seqfold`](https://phlaster.github.io/SeqFold.jl/stable/comparison/)
- [Usage from Python via juliacall](https://phlaster.github.io/SeqFold.jl/stable/juliacall/)
- [Citations](https://phlaster.github.io/SeqFold.jl/stable/citations/)

## License

MIT — see [LICENSE](LICENSE).
