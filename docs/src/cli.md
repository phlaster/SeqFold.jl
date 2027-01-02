# Command-line interface

SeqFold.jl provides a dependency-free `seqfold-jl` command-line interface in
the `SeqFold.CLI` submodule. It calls the public `tm`, `dg`, `fold` and batch
APIs; the library API is unchanged.

**The CLI requires Julia 1.12+**. Julia 1.11 remains supported for the Julia
library API only; `SeqFold.CLI` is not loaded there and the `-m` launcher does
not exist.

## Installation

Install the `seqfold-jl` app from the Julia registry on Julia 1.12+:

```julia
using Pkg
Pkg.Apps.add("SeqFold")
```

The app is declared in `Project.toml` (`[apps] seqfold-jl = { submodule = "CLI" }`).
Make sure `~/.julia/bin` is on `PATH`, then verify:

```bash
seqfold-jl --version
seqfold-jl --help
```

For a local checkout without installing the app, Julia 1.12+ can launch the
module directly with `julia --project=/path/to/SeqFold.jl -m SeqFold.CLI ...`;
this is a development/checkout invocation, not required for end users.

The package minimum supported Julia version remains 1.11 for the library API.

## Commands

```text
seqfold-jl tm SEQUENCE [options]
seqfold-jl tm TOP BOTTOM [options]
seqfold-jl tm --fasta FILE|- [options]
seqfold-jl dg SEQUENCE [options]
seqfold-jl dg --fasta FILE|- [options]
seqfold-jl fold SEQUENCE [options]
seqfold-jl fold --fasta FILE|- [options]
```

`SEQUENCE` and pair arguments are literal nucleotide strings. Use
`--fasta FILE` for a FASTA file, or `--fasta -` to read FASTA from standard
input; `-` is not accepted as a positional sequence argument. FASTA record
names come from the first whitespace-delimited token after `>` and appear as
`id` in FASTA-batch TSV output; literal TSV output has no `id` column.

### `tm`

```bash
seqfold-jl tm GGGGGG
seqfold-jl tm ACCCCC GGGGGG
seqfold-jl tm AAAGC .TTCG --overhangs
seqfold-jl tm --fasta primers.fa --format tsv
seqfold-jl tm GGGGGG --conditions std --na 100 --mg 10
```

Options: `--conditions pcr|std` (default `pcr`), `--seq1-conc` and
`--seq2-conc` in nM, `--na`, `--k`, `--tris`, `--mg`, `--dntps` in mM,
`--overhangs` (duplex pair only), `--format text|tsv`, and
`--threads N|half|all` for FASTA batches.

`tm` preset defaults (any individual flag overrides the selected preset):

| parameter | `--conditions pcr` | `--conditions std` | flag | unit |
|---|---:|---:|---|---|
| `seq1_conc` | 250 | 25 | `--seq1-conc` | nM |
| `seq2_conc` | 0 | 25 | `--seq2-conc` | nM |
| Na⁺ | 0 | 50 | `--na` | mM |
| K⁺ | 50 | 0 | `--k` | mM |
| Tris | 2 | 0 | `--tris` | mM |
| Mg²⁺ | 1.5 | 0 | `--mg` | mM |
| dNTPs | 0.8 | 0 | `--dntps` | mM total |

`--overhangs` is accepted only with the duplex-pair form (`tm TOP BOTTOM`)
and is rejected for single sequences and `--fasta` batches.

### `dg` and `fold`

```bash
seqfold-jl dg GGGAAATCC
seqfold-jl dg GCGCGCGCGCG --temp 20 --molecule dna
seqfold-jl dg GGGAAATCC --salt 100
seqfold-jl dg GGGAAATCC --na 100
seqfold-jl dg --fasta seqs.fa --format tsv
seqfold-jl fold GGGAAACCC --format dot-bracket
seqfold-jl fold --fasta seqs.fa --format tsv
```

Options shared by `dg` and `fold`: `--temp` in °C (default `37`),
`--molecule auto|dna|rna` (default `auto`), `--salt` for DNA monovalent salt
in mM (`50–1100`), ionic `--na`, `--k`, `--tris`, `--mg`, `--dntps` in mM
(mutually exclusive with `--salt`), `--fasta FILE|-`, `--format`, and
`--threads N|half|all` for FASTA batches. `dg` supports `--format text|tsv`
and prints the minimum free energy; `fold` supports
`--format text|tsv|dot-bracket` and also prints the predicted structure.

`dg`/`fold` condition details:

| option | default | meaning |
|---|---|---|
| `--temp` | `37` | temperature in °C, valid range `[-50, 150]` |
| `--molecule` | `auto` | `auto` uses DNA when `T` is present, RNA when `U` is present, and RNA for A/C/G-only sequences; use `dna` explicitly for T-less DNA |
| `--salt` | unset (1 M NaCl reference) | DNA-only monovalent salt correction in mM, valid range `50–1100`; explicit salt with `rna` is rejected |
| `--na`, `--k`, `--tris`, `--mg`, `--dntps` | all `0` unless given | opt-in `FoldingConditions` ionic values in mM; `dNTPs` is the **total** dNTP concentration. If any ionic flag is supplied, unspecified fields are 0 and at least one cation must be positive |
| `--fasta FILE` / `--fasta -` | unset | batch input; results use `tm_batch`/`dg_batch`/`fold_batch` and preserve FASTA order |
| `--threads` (`N`, `half`, or `all`) | `1` | batch worker count; accepted for `--fasta` batches (validated on single runs too) |

`--salt` and the individual ionic flags are mutually exclusive; when neither
is given, folding uses the 1 M NaCl reference parameters. There is no
`--conditions pcr|std` preset for `dg`/`fold`; those presets belong to `tm`.

## Output and exit codes

All results, tables, help and version text go to `stdout`; errors and
diagnostics go only to `stderr` (`seqfold-jl: error: ...`). No progress or log
messages are written to `stdout`.

TSV schemas:

- `tm` literal single: `sequence`, `tm_c`;
- `tm` FASTA batch: `id`, `sequence`, `tm_c` (`id` is the FASTA header's first token);
- `tm` duplex pair: `seq1`, `seq2`, `tm_c`;
- `dg` literal single: `sequence`, `dg_kcal_mol`;
- `dg` FASTA batch: `id`, `sequence`, `dg_kcal_mol`;
- `fold` literal single: `sequence`, `dg_kcal_mol`, `dot_bracket`;
- `fold` FASTA batch: `id`, `sequence`, `dg_kcal_mol`, `dot_bracket`.

Exit codes: `0` success, `1` input/data/computation error, `2` command-line
usage error. Expected errors do not print Julia stack traces.
