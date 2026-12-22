# Calling from other languages

SeqFold.jl exposes a small public surface that is usable from Python
(`juliacall`) and R (`JuliaCall`):

- **Exported names**: `tm`, `MeltingConditions`, `dg`, `fold`, `dot_bracket`,
  `tm_batch`, `dg_batch`, `fold_batch`.
- **Public module-qualified names**: `SeqFold.FoldElement`,
  `SeqFold.batch!`, `SeqFold.complement`, `SeqFold.revcomp`,
  `SeqFold.gc_content`, `SeqFold.tm_cache`, `SeqFold.gc_cache`,
  `SeqFold.dg_cache`, `SeqFold.AbstractBatchWorkspace`,
  `SeqFold.TmWorkspace`, `SeqFold.FoldWorkspace`.

Interop conventions:

- Enum-like keywords accept plain strings as well as Julia `Symbol`s:
  `molecule="dna"`, `conditions="pcr"`, `ntasks="all"` (in Python
  `jl.Symbol("dna")` also works).
- Batch functions accept a vector/list of sequences, or a single string for a
  one-sequence batch. Python lists work directly in `juliacall`; in R,
  `c("seq1", "seq2")` works, while a length-1 R vector arrives as a single
  `String` (also accepted).
- `ntasks` defaults to `1`; integers up to `Threads.nthreads()` (integer-valued
  numeric values from R are accepted), or `"half"`/`"all"` (also `:half`/`:all`).
  To use multiple Julia threads from Python, set `JULIA_NUM_THREADS=2` or
  `PYTHON_JULIACALL_THREADS=2` **before importing `juliacall`**; from R set
  `JULIA_NUM_THREADS=2` before `julia_setup()`. Verify with
  `Threads.nthreads()`. The thread count is fixed when Julia starts.
- `TmWorkspace` and `FoldWorkspace` accept keyword or positional configuration;
  `batch!` is the mutating primary entry point (`out` is written in place and
  the workspace cache is reused).
- The first call to a Julia function takes longer because of JIT compilation.

## Python (juliacall)

Install [`juliacall`](https://pypi.org/project/juliacall) with your package
manager:

```bash
pip install juliacall
```

### Setup and scalar calls

```python
from juliacall import Main as jl

jl.seval('using Pkg; Pkg.add("SeqFold")')  # first run only
jl.seval("using SeqFold")

# tm: single strand, paired strands, conditions, keyword overrides
jl.tm("GGGGGG")
# 12.3
jl.tm("GGGGGG", conditions="std")
# 2.6
jl.tm("GGGGGG", conditions="std", Na=100)
# 5.1
jl.tm("ACCCCC", "GGGGGG")
# 3.0

# MeltingConditions constructors (strings, positional, kwargs, tuple)
jl.MeltingConditions("std")
# MeltingConditions(:std)
jl.MeltingConditions(10, 0, 0, 0, 10, 0, 0)
jl.MeltingConditions(seq1_conc=10, seq2_conc=0, Na=0, K=0, Tris=10, Mg=0, dNTPs=0)

# fold / dg / dot_bracket and molecule selection
jl.fold("ACGTACGTACGT", molecule="dna")
jl.dg("GCGCGCGCGCG", molecule="dna")
# -1.6
jl.dg(jl.fold("ACGTACGTACGT", molecule="dna"))
jl.dot_bracket("ACACGCAGCGGGTGTGGCTGTGGTGC",
               jl.fold("ACACGCAGCGGGTGTGGCTGTGGTGC"))
# "((.((...)).))............."
```

Public non-exported helpers are accessed with the `SeqFold.` prefix:

```python
jl.SeqFold.complement("ACGT")       # "TGCA"
jl.SeqFold.revcomp("ACGT")          # "ACGT"
jl.SeqFold.gc_content("ACGT")       # 0.5
jl.SeqFold.tm_cache("AAGC", "TTCG", conditions="std")  # 4x4 matrix
jl.SeqFold.gc_cache("ACGT")         # 4x4 matrix
jl.SeqFold.dg_cache("ACGTACGT")     # 8x8 matrix
```

### Batch API

Convenience wrappers allocate the result and a temporary workspace:

```python
# Python lists are converted automatically; a single string is a 1-item batch
jl.tm_batch(["GGGGGG", "ACGTACGT"])
# [12.3, 20.5]
jl.tm_batch("GGGGGG")
# [12.3]
jl.tm_batch(["GGGGGG"], ["CCCCCC"])          # pairwise
# [12.3]
jl.tm_batch(["GGGGGG"], conditions="std", Na=100)
# [5.1]
jl.dg_batch(["GCGCGCGCGCG"], molecule="dna")
# [-1.6]
jl.fold_batch(["ACGTACGTACGT"], molecule="dna")
```

For repeated batches, create a workspace once and call the public
`SeqFold.batch!` (Python attribute access for `!` uses `getattr`):

```python
ws_tm = jl.SeqFold.TmWorkspace(conditions="pcr")
jl.SeqFold.TmWorkspace("std")                  # positional form
jl.SeqFold.TmWorkspace(conditions="std", Na=100)

out_tm = jl.Vector[jl.Float64]([0.0, 0.0])
getattr(jl.SeqFold, "batch!")(out_tm, ws_tm,
                               ["GGGGGG", "ACGTACGT"], ntasks="all")
# [12.3, 20.5]

ws_fold = jl.SeqFold.FoldWorkspace(temp=37.0, molecule="dna")
jl.SeqFold.FoldWorkspace(37.0, "dna")          # positional form
out_dg = jl.Vector[jl.Float64]([0.0])
getattr(jl.SeqFold, "batch!")(out_dg, ws_fold, ["GCGCGCGCGCG"])
# [-1.6]
```

`batch!` with a `FoldWorkspace` and an output vector of `FoldElement` computes
folded structures; construct the typed output vector with `jl.seval`:

```python
jl.seval('''
begin
    out = Vector{Vector{SeqFold.FoldElement}}(undef, 1)
    ws = SeqFold.FoldWorkspace(temp=37.0, molecule="dna")
    SeqFold.batch!(out, ws, ["ACGTACGTACGT"])
    out
end
''')
```

`ntasks` can be `1` (default), an integer up to `Threads.nthreads()`, or
`"half"`/`"all"` (string or `jl.Symbol`). For multi-threaded batches, launch
Python with threads set before importing juliacall:

```bash
JULIA_NUM_THREADS=2 python script.py
# or: PYTHON_JULIACALL_THREADS=2 python script.py
```

```python
from juliacall import Main as jl
jl.seval("Threads.nthreads()")          # 2
jl.tm_batch(["GGGGGG", "ACGTACGT"], ntasks="all")
# [12.3, 20.5]
jl.dg_batch(["GCGCGCGCGCG", "ACGTACGT"], molecule="dna", ntasks=2)
# [-1.6, 2.0]
```

## R (JuliaCall)

Install [`JuliaCall`](https://cran.r-project.org/package=JuliaCall) from CRAN:

```r
install.packages("JuliaCall")
```

### Setup and scalar calls

```r
library(JuliaCall)

julia_setup()                        # starts Julia; installs it if needed
julia_install_package("SeqFold")     # first run only
julia_eval("using SeqFold")

julia_call("tm", "GGGGGG")
# [1] 12.3
julia_call("tm", "GGGGGG", conditions = "std")
# [1] 2.6
julia_call("tm", "GGGGGG", conditions = "std", Na = 100)
# [1] 5.1
julia_call("tm", "ACCCCC", "GGGGGG")
# [1] 3

julia_call("MeltingConditions", "std")
julia_call("MeltingConditions", 10, 0, 0, 0, 10, 0, 0)
julia_call("MeltingConditions", seq1_conc = 10, seq2_conc = 0, Na = 0,
           K = 0, Tris = 10, Mg = 0, dNTPs = 0)

julia_call("dg", "GCGCGCGCGCG", molecule = "dna")
# [1] -1.6
julia_call("dg", julia_call("fold", "ACGTACGTACGT", molecule = "dna"))
julia_call("dot_bracket", "ACACGCAGCGGGTGTGGCTGTGGTGC",
           julia_call("fold", "ACACGCAGCGGGTGTGGCTGTGGTGC"))
```

Public non-exported helpers use the `SeqFold.` prefix in the function name:

```r
julia_call("SeqFold.complement", "ACGT")       # [1] "TGCA"
julia_call("SeqFold.revcomp", "ACGT")          # [1] "ACGT"
julia_call("SeqFold.gc_content", "ACGT")       # [1] 0.5
julia_call("SeqFold.tm_cache", "AAGC", "TTCG", conditions = "std")
julia_call("SeqFold.gc_cache", "ACGT")
julia_call("SeqFold.dg_cache", "ACGTACGT")
```

### Batch API

```r
julia_call("tm_batch", c("GGGGGG", "ACGTACGT"))
# [1] 12.3 20.5
julia_call("tm_batch", "GGGGGG")               # single string / length-1 input
# [1] 12.3
julia_call("tm_batch", c("GGGGGG"), c("CCCCCC"))  # pairwise
# [1] 12.3
julia_call("tm_batch", c("GGGGGG"), conditions = "std", Na = 100)
# [1] 5.1
julia_call("dg_batch", c("GCGCGCGCGCG"), molecule = "dna")
# [1] -1.6
julia_call("fold_batch", c("ACGTACGTACGT"), molecule = "dna")
```

Workspace constructors and the primary `SeqFold.batch!` call:

```r
ws_tm <- julia_call("SeqFold.TmWorkspace", conditions = "pcr")
julia_call("SeqFold.TmWorkspace", "std")       # positional form
julia_call("SeqFold.TmWorkspace", conditions = "std", Na = 100)

out_tm <- julia_eval("Vector{Float64}(undef, 2)")
julia_call("SeqFold.batch!", out_tm, ws_tm,
           c("GGGGGG", "ACGTACGT"), ntasks = "all")
# [1] 12.3 20.5

ws_fold <- julia_call("SeqFold.FoldWorkspace", temp = 37.0, molecule = "dna")
julia_call("SeqFold.FoldWorkspace", 37.0, "dna")  # positional form
out_dg <- julia_eval("Vector{Float64}(undef, 2)")
julia_call("SeqFold.batch!", out_dg, ws_fold, c("GCGCGCGCGCG", "ACGTACGT"))
# [1] -1.6 2.0
```

For `FoldWorkspace` folding (typed `FoldElement` output), use `julia_eval`:

```r
julia_eval('begin
    out = Vector{Vector{SeqFold.FoldElement}}(undef, 1)
    ws = SeqFold.FoldWorkspace(temp=37.0, molecule="dna")
    SeqFold.batch!(out, ws, ["ACGTACGTACGT"])
    length(out)
end')
# [1] 1
```

For multi-threaded batches from R, set `JULIA_NUM_THREADS` before `julia_setup()`
(Julia fixes its thread count at startup):

```bash
JULIA_NUM_THREADS=2 Rscript script.R
```

```r
library(JuliaCall)
julia_setup()
julia_eval("Threads.nthreads()")  # [1] 2
julia_call("tm_batch", c("GGGGGG", "ACGTACGT"), ntasks = "all")
# [1] 12.3 20.5
julia_call("dg_batch", c("GCGCGCGCGCG", "ACGTACGT"), molecule = "dna", ntasks = 2)
# [1] -1.6 2.0
```

For R length-1 inputs, remember that R `c("SEQ")` arrives as a scalar `String`
(accepted by the batch API); use `julia_eval` when constructing a length-1
typed output vector or call a workspace method that returns a fresh vector.

!!! note
    Use `julia_eval("...")` for Julia expressions, `julia_call("Module.name", ...)`
    for direct calls (including public names such as `SeqFold.batch!`), and
    `julia_assign("name", value)` to pass R values into Julia.
