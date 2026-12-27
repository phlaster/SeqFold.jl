# Utility functions

Small sequence helpers used alongside the main `tm`, `fold` and `dg` APIs.

- `complement` and `revcomp` accept case-insensitive ASCII input and return
  uppercase strings; non-ACGT ASCII characters map to `N`.
- `gc_content` is case-insensitive over `G`/`C`/`g`/`c`; other ASCII characters
  count as non-GC and an empty input returns `NaN`.
- All three reject non-ASCII input with `ArgumentError`.

```julia
SeqFold.complement("acgt")   # "TGCA"
SeqFold.revcomp("AcGt")      # "ACGT"
SeqFold.gc_content("GCgc")   # 1.0
```


```@docs
SeqFold.gc_content
SeqFold.complement
SeqFold.revcomp
```