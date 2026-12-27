---
name: microbenchmark
description: Use when measuring SeqFold.jl tm/fold performance or updating docs/src/assets/comparison_benchmark.{csv,png} and docs/src/comparison.md.
---

# Microbenchmark and comparison chart (SeqFold.jl)

The committed artifacts are `docs/src/assets/comparison_benchmark.csv` and
`docs/src/assets/comparison_benchmark.png`; `docs/src/comparison.md` explains
them. Benchmark scripts live in `scripts/` here and are never added to the
package `[deps]` or `[extras]`.

## Rules

- Julia curves are measured with Chairmarks.jl only, never ad-hoc wall-clock
  loops. Install Chairmarks into a scratch environment under `/tmp`
  (`Pkg.develop` the repo checkout) — SeqFold stays dependency-free.
- Protocol: 100 random DNA sequences per length (`MersenneTwister(12345)` in
  Julia; `random.Random(12345)` in Python), lengths
  `5, 10, 20, 40, 80, 160, 320, 640`, fresh input per evaluation.
  Julia sampling is 2 s for 5–160 nt, 10 s for 320 nt and 20 s for 640 nt so
  the quantile band is meaningful. Python `seqfold` uses one timed call per
  sequence after warm-up.
- Plot only the **latest** SeqFold.jl and `seqfold` versions. Do not include
  old baseline/version curves.
- Draw the 2.5–97.5% quantile band (`p025_ms`–`p975_ms`) rather than points or
  lines. Keep `mean_ms,median_ms,p90_ms,p025_ms,p975_ms` in the CSV.
- Label the SeqFold curve with the latest released version from `Project.toml`.
- Do not quote locally computed coverage percentages. Quote medians from the
  CSV when updating prose in `comparison.md`, and update the version mentions
  there.

## Run a Julia measurement

```bash
# scratch environment with Chairmarks and the checkout to measure
uv venv /tmp/sf-bench --python 3.12 -q
julia --startup-file=no --project=/tmp/sf-bench -e 'using Pkg; Pkg.develop(PackageSpec(path=pwd())); Pkg.add("Chairmarks")'
julia --startup-file=no --project=/tmp/sf-bench \
    .agents/skills/microbenchmark/scripts/bench_chairmarks.jl \
    "SeqFold.jl 0.10.0" /tmp/bench_julia.csv
```

`bench_chairmarks.jl` prints one info line per (length, operation) and writes
`length,implementation,operation,mean_ms,median_ms,p90_ms,p025_ms,p975_ms`.

## Run a Python measurement

```bash
# using an environment with seqfold 0.10.2 installed
python .agents/skills/microbenchmark/scripts/bench_python.py \
    "seqfold 0.10.2" /tmp/bench_python.csv
```

## Update the CSV

The committed CSV contains only the latest `SeqFold.jl` and `seqfold` rows.
After measuring both, merge the two fresh CSVs into
`docs/src/assets/comparison_benchmark.csv` (same header, one row per
implementation × operation × length).

## Render the chart

matplotlib is not a project dependency; use any scratch env that has it:

```bash
uv venv /tmp/sf-plot --python 3.12 -q
uv pip install --python /tmp/sf-plot -q matplotlib
/tmp/sf-plot/bin/python .agents/skills/microbenchmark/scripts/render_microbenchmark.py
```

The renderer reads `median_ms`, `p025_ms` and `p975_ms`, draws one subplot per
operation (`tm`, `fold`) with 95% quantile bands on log-log axes for lengths
5–640 nt, and writes `docs/src/assets/comparison_benchmark.png`. Pass
`--csv`/`--png` to override paths.

## Finish

- Update `docs/src/comparison.md`: measurement environment, current version
  labels, 95% quantile band explanation and the median prose numbers observed.
- Run the docs gate (`docs/make.jl` / doctests) when prose changed.
