# Calling from other languages

## Python (juliacall)

Install [`juliacall`](https://pypi.org/project/juliacall) with your package
manager:

```bash
pip install juliacall
```

```python
from juliacall import Main as jl

jl.seval('using Pkg; Pkg.add("SeqFold")')  # first run only
jl.seval("using SeqFold")

jl.tm("GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT")
# 79.8

jl.dot_bracket("ACACGCAGCGGGTGTGGCTGTGGTGC", jl.fold("ACACGCAGCGGGTGTGGCTGTGGTGC"))
# "((.((...)).))............."

jl.dg("GCGCGCGCGCG", molecule="dna")  # string form: no jl.Symbol needed
# -1.6

# Batch processing: Python lists are converted automatically
jl.tm_batch(["GGGGGG", "ACGTACGT"], conditions="pcr")
# [12.3, 20.5]
jl.dg_batch(["GCGCGCGCGCG"], molecule="dna")
# [-1.6]
```

!!! note
    The first call to a Julia function takes longer because of JIT compilation.

## R (JuliaCall)

Install [`JuliaCall`](https://cran.r-project.org/package=JuliaCall) from CRAN:

```r
install.packages("JuliaCall")
```

```r
library(JuliaCall)

julia_setup()                        # starts Julia; installs it if needed
julia_install_package("SeqFold")     # first run only
julia_eval("using SeqFold")

julia_call("tm", "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT")
# [1] 79.8

julia_call("dg", "ACACGCAGCGGGTGTGGCTGTGGTGC")
# [1] -2.9
```

!!! note
    The first call to a Julia function takes longer because of JIT compilation.
    Use `julia_eval("...")` for Julia expressions, `julia_call("name", ...)`
    for direct calls, and `julia_assign("name", value)` to pass R values into
    Julia.
