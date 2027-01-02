# Command-line interface

SeqFold.jl provides a dependency-free `seqfold-jl` command-line interface in
the `SeqFold.CLI` submodule. It calls the public `tm`, `dg`, `fold` and batch
APIs; the library API is unchanged.

## Running

On Julia 1.11, run the CLI through the package entry point:

```bash
julia --startup-file=no --project=/path/to/SeqFold.jl \
    -e 'using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))' -- --help
julia --startup-file=no --project=/path/to/SeqFold.jl \
    -e 'using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))' -- tm GGGGGG
julia --startup-file=no --project=/path/to/SeqFold.jl \
    -e 'using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))' -- dg GGGAAATCC
julia --startup-file=no --project=/path/to/SeqFold.jl \
    -e 'using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))' -- fold GGGAAACCC --format dot-bracket
```

On Julia 1.12+, `-m` can launch the CLI module directly:

```bash
julia --startup-file=no --project=/path/to/SeqFold.jl -m SeqFold.CLI --help
julia --startup-file=no --project=/path/to/SeqFold.jl -m SeqFold.CLI tm GGGGGG
julia --startup-file=no --project=/path/to/SeqFold.jl -m SeqFold.CLI dg GGGAAATCC
julia --startup-file=no --project=/path/to/SeqFold.jl -m SeqFold.CLI fold GGGAAACCC --format dot-bracket
```

On Julia 1.12+, the package also declares the app `seqfold-jl` in
`Project.toml` (`[apps]`). It can be installed with `Pkg.Apps`:

```julia
using Pkg
Pkg.Apps.develop("SeqFold") # development checkout, or Pkg.Apps.add("SeqFold")
```

Make sure `~/.julia/bin` is on `PATH` to call `seqfold-jl` directly. The
minimum supported Julia version remains 1.11.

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
names come from the first whitespace-delimited token after `>`. Literal input
uses the normalized sequence as its `id` in TSV output.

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

## Output and exit codes

All results, tables, help and version text go to `stdout`; errors and
diagnostics go only to `stderr` (`seqfold-jl: error: ...`). No progress or log
messages are written to `stdout`.

TSV schemas:

- `tm` single/batch: `id`, `sequence`, `tm_c`;
- `tm` duplex pair: `seq1`, `seq2`, `tm_c`;
- `dg`: `id`, `sequence`, `dg_kcal_mol`;
- `fold`: `id`, `sequence`, `dg_kcal_mol`, `dot_bracket`.

Exit codes: `0` success, `1` input/data/computation error, `2` command-line
usage error. Expected errors do not print Julia stack traces.
