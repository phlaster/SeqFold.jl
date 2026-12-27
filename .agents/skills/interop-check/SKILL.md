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
(`--repo` overrides the path) and verifies scalar and batch forms (including
Python lists):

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

R `JuliaCall` (`julia_call("dg", seq, molecule="dna")`) uses a PyCall-style
conversion path, but R length-1 character vectors arrive in Julia as a scalar
`String` (the batch API accepts both a single string and a vector of strings).
Verify it in a temporary micromamba environment when R is available:

```bash
micromamba create -y -p /tmp/sf-r-verify -c conda-forge r-base r-juliacall
R_HOME=/tmp/sf-r-verify/lib/R PATH="/tmp/sf-r-verify/bin:$PATH" \
    /tmp/sf-r-verify/bin/Rscript \
    .agents/skills/interop-check/scripts/verify_interop_r.R
```

The R script checks scalar `tm`/`dg` string keywords, `MeltingConditions`
string forms, errors, batch wrappers (`tm_batch`, `dg_batch`, `fold_batch`),
R length-1 inputs, workspace `batch!`, and `nthreads="all"`. If R is not
available, say so explicitly — do not claim it was tested.

To exercise multi-threaded batch paths, run the same smoke scripts with
`JULIA_NUM_THREADS=2` in the environment (Python: before importing
`juliacall`; R: before `julia_setup()`); both scripts then verify
`Threads.nthreads() == 2` and `nthreads=2`/`"all"` results.
