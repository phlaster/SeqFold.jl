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
  (`Pkg.develop` the repo clone or checkout) — SeqFold stays dependency-free.
- Protocol: 100 random DNA sequences per length, `MersenneTwister(12345)`,
  the benchmarked function cycles through the set (fresh input per call),
  `seconds=2.0` per benchmark. Medians are plotted; keep mean/median/p90 in
  the CSV.
- Python `seqfold` curves use per-call wall-clock timing after warm-up.
- Label the current curve with the latest released version from
  `Project.toml`, not the version where the numbers were first measured.
  When a release changes no folding algorithms, relabel the existing curve
  instead of measuring a duplicate curve, and keep 0.4.0 as the baseline
  before the algorithm changes.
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
    "SeqFold.jl 0.7.0" /tmp/bench_070.csv
```

`bench_chairmarks.jl` prints one info line per (length, operation) and writes
`length,implementation,operation,mean_ms,median_ms,p90_ms`.

## Update the CSV

```bash
# append a new curve
python3 .agents/skills/microbenchmark/scripts/benchmark_csv.py append \
    --csv docs/src/assets/comparison_benchmark.csv \
    --bench /tmp/bench_070.csv --label "SeqFold.jl 0.7.0"

# or replace an existing curve with fresh measurements
python3 .agents/skills/microbenchmark/scripts/benchmark_csv.py replace \
    --csv docs/src/assets/comparison_benchmark.csv \
    --bench /tmp/bench_070.csv --label "SeqFold.jl 0.7.0"

# relabel the current curve when algorithms did not change
python3 .agents/skills/microbenchmark/scripts/benchmark_csv.py relabel \
    --csv docs/src/assets/comparison_benchmark.csv \
    --from "SeqFold.jl 0.6.0" --to "SeqFold.jl 0.7.0"

# inspect current implementations
python3 .agents/skills/microbenchmark/scripts/benchmark_csv.py list \
    --csv docs/src/assets/comparison_benchmark.csv
```

## Render the chart

matplotlib is not a project dependency; use any scratch env that has it:

```bash
uv venv /tmp/sf-plot --python 3.12 -q
uv pip install --python /tmp/sf-plot -q matplotlib
/tmp/sf-plot/bin/python .agents/skills/microbenchmark/scripts/render_microbenchmark.py
```

The renderer reads the CSV, draws one subplot per operation (`tm`, `fold`),
plots medians on log-log axes, styles `seqfold 0.9.0`/`0.10.2`,
`SeqFold.jl 0.4.0` and the newest `SeqFold.jl` version automatically, and
writes `docs/src/assets/comparison_benchmark.png`. Pass `--csv`/`--png` to
override paths.

## Finish

- Update `docs/src/comparison.md`: measurement environment, current version
  label, why medians are plotted, and the prose numbers you actually observed.
- If no algorithm changed since the previous version, say so in the chart
  text and keep the old measurements under the new label.
- Run the docs gate (`docs/make.jl` / doctests) when prose changed.
