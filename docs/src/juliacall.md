# Calling from other languages

SeqFold.jl is usable from Python (`juliacall`) and R (`JuliaCall`). The same
call patterns:

| Task | Julia | Python (`juliacall`) | R (`JuliaCall`) |
|---|---|---|---|
| `Tm`, single strand | `tm("GGGGGG")` | `jl.tm("GGGGGG")` | `julia_call("tm", "GGGGGG")` |
| `Tm` with preset | `tm("GGGGGG"; conditions=:std)` | `jl.tm("GGGGGG", conditions="std")` | `julia_call("tm", "GGGGGG", conditions="std")` |
| Custom conditions | `MeltingConditions(:std)` | `jl.MeltingConditions("std")` | `julia_call("MeltingConditions", "std")` |
| Fold | `fold("ACGTACGTACGT")` | `jl.fold("ACGTACGTACGT")` | `julia_call("fold", "ACGTACGTACGT")` |
| Ionic fold conditions | `FoldingConditions(Mg=2.5)` | `jl.FoldingConditions(Mg=2.5)` | `julia_call("FoldingConditions", Mg=2.5)` |
| Fold with conditions | `fold(seq; conditions=FoldingConditions(Mg=2.5))` | `jl.fold(seq, conditions=jl.FoldingConditions(Mg=2.5))` | `julia_call("fold", seq, conditions=julia_call("FoldingConditions", Mg=2.5))` |
| Free energy | `dg("GCGCGCGCGCG"; molecule=:dna)` | `jl.dg("GCGCGCGCGCG", molecule="dna")` | `julia_call("dg", "GCGCGCGCGCG", molecule="dna")` |
| Dot-bracket | `dot_bracket(fold("ACGTACGTACGT"))` | `jl.dot_bracket(jl.fold("ACGTACGTACGT"))` | `julia_call("dot_bracket", julia_call("fold", "ACGTACGTACGT"))` |
| Batch | `tm_batch(["GGGGGG", "ACGTACGT"])` | `jl.tm_batch(["GGGGGG", "ACGTACGT"])` | `julia_call("tm_batch", c("GGGGGG", "ACGTACGT"))` |
| Batch workspace | `batch!(out, TmWorkspace(conditions=:pcr), seqs; nthreads=:all)` | `getattr(jl.SeqFold, "batch!")(out, jl.SeqFold.TmWorkspace(conditions="pcr"), seqs, nthreads="all")` | `julia_call("SeqFold.batch!", out, julia_call("SeqFold.TmWorkspace", conditions="pcr"), seqs, nthreads="all")` |

Enum-like keywords accept plain strings from Python/R (`molecule="dna"`,
`conditions="pcr"`, `nthreads="all"`); `nthreads` also accepts integers, `"half"`
and `"all"`. For ionic folding, construct `FoldingConditions` from keyword
arguments or pass a `MeltingConditions` value as `conditions`; `salt` and
`conditions` are mutually exclusive. Batch functions accept a sequence vector/list or a single string;
in R a length-1 vector arrives as a single `String` and is accepted. Set
`JULIA_NUM_THREADS=N` before Julia starts (from Python, before importing
`juliacall`; from R, before `julia_setup()`). Workspaces are reusable but not
safe for concurrent external use; `batch!` writes in place. First calls include
JIT compilation time.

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
jl.FoldingConditions(Mg=2.5, Tris=10)
jl.dg("CGAUCUUCCGAUCG", molecule="rna", conditions=jl.FoldingConditions(Mg=2.5, Tris=10))
# -1.6
jl.dg(jl.fold("ACGTACGTACGT", molecule="dna"))
jl.dot_bracket(jl.fold("ACACGCAGCGGGTGTGGCTGTGGTGC"))
# "((.((...)).))............."
```

Public non-exported helpers are accessed with the `SeqFold.` prefix:

```python
jl.SeqFold.complement("ACGT")       # "TGCA"
jl.SeqFold.revcomp("ACGT")          # "ACGT"
jl.SeqFold.gc_content("ACGT")       # 0.5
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
                               ["GGGGGG", "ACGTACGT"], nthreads="all")
# [12.3, 20.5]

ws_fold = jl.SeqFold.FoldWorkspace(temp=37.0, molecule="dna")
jl.SeqFold.FoldWorkspace(37.0, "dna")          # positional form
out_dg = jl.Vector[jl.Float64]([0.0])
getattr(jl.SeqFold, "batch!")(out_dg, ws_fold, ["GCGCGCGCGCG"])
# [-1.6]
```

`batch!` with a `FoldWorkspace` and an output vector of `FoldResult` computes
folded structures; construct the typed output vector with `jl.seval`:

```python
jl.seval('''
begin
    out = Vector{SeqFold.FoldResult}(undef, 1)
    ws = SeqFold.FoldWorkspace(temp=37.0, molecule="dna")
    SeqFold.batch!(out, ws, ["ACGTACGTACGT"])
    out
end
''')
```

`nthreads` can be `1` (default), an integer up to `Threads.nthreads()`, or
`"half"`/`"all"` (string or `jl.Symbol`). For multi-threaded batches, launch
Python with threads set before importing juliacall:

```bash
JULIA_NUM_THREADS=2 python script.py
# or: PYTHON_JULIACALL_THREADS=2 python script.py
```

```python
from juliacall import Main as jl
jl.seval("Threads.nthreads()")          # 2
jl.tm_batch(["GGGGGG", "ACGTACGT"], nthreads="all")
# [12.3, 20.5]
jl.dg_batch(["GCGCGCGCGCG", "ACGTACGT"], molecule="dna", nthreads=2)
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
julia_call("FoldingConditions", Mg = 2.5, Tris = 10)
julia_call("dg", "CGAUCUUCCGAUCG", molecule = "rna",
           conditions = julia_call("FoldingConditions", Mg = 2.5, Tris = 10))
julia_call("dg", julia_call("fold", "ACGTACGTACGT", molecule = "dna"))
julia_call("dot_bracket", julia_call("fold", "ACACGCAGCGGGTGTGGCTGTGGTGC"))
```

Public non-exported helpers use the `SeqFold.` prefix in the function name:

```r
julia_call("SeqFold.complement", "ACGT")       # [1] "TGCA"
julia_call("SeqFold.revcomp", "ACGT")          # [1] "ACGT"
julia_call("SeqFold.gc_content", "ACGT")       # [1] 0.5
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
           c("GGGGGG", "ACGTACGT"), nthreads = "all")
# [1] 12.3 20.5

ws_fold <- julia_call("SeqFold.FoldWorkspace", temp = 37.0, molecule = "dna")
julia_call("SeqFold.FoldWorkspace", 37.0, "dna")  # positional form
out_dg <- julia_eval("Vector{Float64}(undef, 2)")
julia_call("SeqFold.batch!", out_dg, ws_fold, c("GCGCGCGCGCG", "ACGTACGT"))
# [1] -1.6 2.0
```

For `FoldWorkspace` folding (typed `FoldResult` output), use `julia_eval`:

```r
julia_eval('begin
    out = Vector{SeqFold.FoldResult}(undef, 1)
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
julia_call("tm_batch", c("GGGGGG", "ACGTACGT"), nthreads = "all")
# [1] 12.3 20.5
julia_call("dg_batch", c("GCGCGCGCGCG", "ACGTACGT"), molecule = "dna", nthreads = 2)
# [1] -1.6 2.0
```

For R length-1 inputs, remember that R `c("SEQ")` arrives as a scalar `String`
(accepted by the batch API); use `julia_eval` when constructing a length-1
typed output vector or call a workspace method that returns a fresh vector.

!!! note
    Use `julia_eval("...")` for Julia expressions, `julia_call("Module.name", ...)`
    for direct calls (including public names such as `SeqFold.batch!`), and
    `julia_assign("name", value)` to pass R values into Julia.
