---
name: interop-check
description: Use when checking that SeqFold.jl keyword arguments (molecule, conditions) work from Python juliacall or R JuliaCall, especially after changing keyword types or docstrings.
---

# Python/R interop verification (SeqFold.jl)

SeqFold.jl is called downstream through Python `juliacall` and R `JuliaCall`.
Public keyword arguments that accept choices must work with plain Python/R
strings, not only Julia `Symbol`s.

## Rule

When you add or change a keyword argument that takes an enum-like choice
(`molecule`, `conditions`, ...), accept both `Symbol` and `AbstractString`
and verify it from Python in a temporary environment. Do not add interop
packages to the package `[deps]`.

## Verify with micromamba (Python juliacall)

```bash
micromamba create -y -n sf-juliacall-verify -c conda-forge python=3.12 pip
micromamba run -n sf-juliacall-verify pip install -q juliacall
micromamba run -n sf-juliacall-verify python \
    .agents/skills/interop-check/scripts/verify_interop.py
```

The script develops the current checkout into the juliacall Julia environment
(`--repo` overrides the path) and verifies:

- `tm` with `conditions="pcr"` / `conditions="std"` strings, keyword overrides
  (`conditions="std", Na=100`) and `MeltingConditions("std")`;
- `dg`/`fold` with `molecule="dna"`, `"rna"`, `"auto"` strings, back-compat
  `jl.Symbol("dna")`, and default `:auto`;
- invalid values raise `JuliaError` and unsuitable nucleotides raise
  `JuliaError` with an explicit `molecule`.

The first run downloads Julia/precompiles SeqFold and can take a minute.
Use a timeout; if the environment or network is unavailable, report the check
as unverified instead of guessing.

## R JuliaCall

R `JuliaCall` (`julia_call("dg", seq, molecule="dna")`) is the same
PyCall-style conversion path; verify it in a scratch R environment when R is
available. If R is not available, say so explicitly — do not claim it was
tested.
