# <div align="center"> <img src="docs/src/assets/logo.png" alt="SeqFold.jl" width="500"></img></div>

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://phlaster.github.io/SeqFold.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://phlaster.github.io/SeqFold.jl/dev/)
[![Build Status](https://github.com/phlaster/SeqFold.jl/actions/workflows/CI.yml/badge.svg?branch=master)](https://github.com/phlaster/SeqFold.jl/actions/workflows/CI.yml?query=branch%3Amaster)
[![Aqua](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![JET](https://img.shields.io/badge/%F0%9F%9B%A9%EF%B8%8F_tested_with-JET.jl-233f9a)](https://github.com/aviatesk/JET.jl)
[![codecov](https://codecov.io/gh/phlaster/SeqFold.jl/graph/badge.svg?token=TYO912E867)](https://codecov.io/gh/phlaster/SeqFold.jl)
[![License](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

SeqFold.jl is a zero dependency Julia package for nucleic-acid secondary-structure
prediction and DNA melting-temperature calculation. It implements Zuker-style
dynamic programming with nearest-neighbour thermodynamics — Turner 2004 for RNA
and SantaLucia & Hicks 2004 for DNA — with explicit control over ionic
conditions for $T_m$.

> For PCR primer construction and degenerate IUPAC bases, see the separate
> [DePPA.jl](https://github.com/phlaster/DePPA.jl) project. SeqFold.jl does not
> depend on it.

## Installation

```julia
julia> ]
pkg> add SeqFold
```

Requires Julia 1.11 or later.

## Quick start

```julia
using SeqFold

tm("GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT")
# 79.8

seq = "ACACGCAGCGGGTGTGGCTGTGGTGC"
folded = fold(seq)
dot_bracket(folded)
# "((.((...)).))............."
dg(folded)
# -2.9
```

## Command-line interface

SeqFold.jl includes a dependency-free `seqfold-jl` CLI with separate `tm`, `dg`
and `fold` commands. On Julia 1.11, run it via the package entry point:

```bash
julia --startup-file=no --project=. -e 'using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))' -- tm GGGGGG
julia --startup-file=no --project=. -e 'using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))' -- dg GGGAAATCC
julia --startup-file=no --project=. -e 'using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))' -- fold GGGAAACCC --format dot-bracket
julia --startup-file=no --project=. -e 'using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))' -- tm --fasta primers.fa --format tsv
```

On Julia 1.12+, use `julia --project=. -m SeqFold.CLI ...` or the declared
`seqfold-jl` `Pkg.Apps` app.
See [Command-line interface](https://phlaster.github.io/SeqFold.jl/stable/cli/)
for options, output formats and exit codes.

## Features

- Secondary-structure folding for DNA and RNA (`fold`, `dot_bracket`, `dg`),
  with per-element free-energy decomposition.
- DNA melting temperature (`tm`) with Na⁺, K⁺, Mg²⁺, Tris and dNTPs control,
  plus standard and custom `MeltingConditions`.
- Opt-in ionic folding conditions (`FoldingConditions <: AbstractIonConditions`),
  accepted via `conditions=` on `fold`, `dg` and batch APIs, with experimental
  hairpin-loop validation and documented limits for bulge/internal, helix Mg²⁺
  and dNTP/Tris folding.
- Batch API (`tm_batch`, `dg_batch`, `fold_batch`, `batch!`) with reusable
  `TmWorkspace`/`FoldWorkspace` and optional parallel `nthreads` execution.
- Dependency-free `seqfold-jl` CLI (`tm`, `dg`, `fold`), FASTA/stdin batch
  input and text/TSV/dot-bracket output.
- Sequence helpers: `complement`, `revcomp`, `gc_content` (case-insensitive
  inputs; `complement`/`revcomp` return uppercase).
- `molecule = :auto` treats `T` as DNA, `U` as RNA, and `A/C/G`-only sequences
  as RNA; pass `molecule = :dna` explicitly for T-less DNA sequences.
- Thermodynamic parameters and experimental `Tm`/ArchiveII benchmarks validated
  against an independent gold base built from primary literature (NNDB Turner
  2004, SantaLucia & Hicks 2004, Owczarzy 2004/2008).
- Pure Julia (standard library only); `tm`, `fold`, `dg` and batch APIs are
  callable from Python and R.

## Documentation

- [Documentation home](https://phlaster.github.io/SeqFold.jl/stable/)
- [Melting temperature calculation](https://phlaster.github.io/SeqFold.jl/stable/tm/)
- [Sequence folding](https://phlaster.github.io/SeqFold.jl/stable/fold/)
- [Batch API](https://phlaster.github.io/SeqFold.jl/stable/batch/)
- [Command-line interface](https://phlaster.github.io/SeqFold.jl/stable/cli/)
- [Utility functions](https://phlaster.github.io/SeqFold.jl/stable/utils/)
- [Validation and gold baseline](https://phlaster.github.io/SeqFold.jl/stable/validation/)
- [Comparison with `seqfold`](https://phlaster.github.io/SeqFold.jl/stable/comparison/)
- [Calling from Python and R](https://phlaster.github.io/SeqFold.jl/stable/juliacall/)
- [Citations](https://phlaster.github.io/SeqFold.jl/stable/citations/)

## License

MIT — see [LICENSE](LICENSE). SeqFold.jl began as a Julia port of the
MIT-licensed [`seqfold`](https://github.com/Lattice-Automation/seqfold)
project (Copyright (c) 2019 Lattice Automation) and has since diverged; the
original copyright notice is preserved.
