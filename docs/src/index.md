# Home

[`SeqFold.jl`](https://github.com/phlaster/SeqFold.jl) is a high-performance,
dependency-free Julia library for nucleic acid secondary structure prediction
and melting-temperature calculation. It implements Zuker-style dynamic
programming with nearest-neighbour thermodynamic parameters for DNA
(SantaLucia, 2004) and RNA (NNDB Turner, 2004), with explicit control over
buffer conditions for $T_m$ calculations.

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
substantially faster than the original `seqfold` 0.9.0 package. See
[Comparison with `seqfold`](comparison.md) for benchmark numbers and validation
details.

> **For PCR primer construction and degenerate IUPAC bases see
> [DePPA.jl](https://github.com/phlaster/DePPA.jl), which builds on SeqFold.jl.**

## Package overview

```@docs
SeqFold
```

Start with [Melting Temperature](tm.md) or [Sequence Folding](fold.md) for
worked examples, see [Validation and gold baseline](validation.md) and
[Comparison with `seqfold`](comparison.md) for benchmark method and results, and
see [Citations](citations.md) for the underlying literature.
