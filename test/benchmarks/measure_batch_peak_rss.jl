#!/usr/bin/env julia
# Measure process peak RSS (Sys.maxrss) for one batch scenario in a fresh process.
# Usage: julia --startup-file=no --project=. test/benchmarks/measure_batch_peak_rss.jl OP NTASKS
# OP in {tm_batch, dg_batch, fold_batch, tm_workspace_batch, dg_workspace_batch, fold_workspace_batch}
# NTASKS in {1, 2, all}
using SeqFold, Random

const NSEQS = 24
const LENGTHS = [20, 40, 80]

function make_seqs(rng, n, dna)
    bases = dna ? collect("ACGT") : collect("ACGU")
    [String(rand(rng, bases, LENGTHS[mod1(i, length(LENGTHS))])) for i in 1:n]
end

function main()
    length(ARGS) == 2 || error("usage: measure_batch_peak_rss.jl OP NTASKS")
    op = ARGS[1]
    nt = ARGS[2] == "all" ? :all : parse(Int, ARGS[2])
    rng = MersenneTwister(20261226)
    dna_seqs = make_seqs(rng, NSEQS, true)
    rna_seqs = make_seqs(rng, NSEQS, false)
    seqs = vcat(dna_seqs, rna_seqs)
    if op == "baseline"
        # no operation
    elseif op == "tm_batch"
        tm_batch(dna_seqs; nthreads=nt)
    elseif op == "tm_workspace_batch"
        out = Vector{Float64}(undef, NSEQS)
        ws = SeqFold.TmWorkspace(conditions=:pcr)
        SeqFold.batch!(out, ws, dna_seqs; nthreads=nt)
    elseif op == "dg_batch"
        dg_batch(seqs; molecule=:auto, nthreads=nt)
    elseif op == "fold_batch"
        fold_batch(seqs; molecule=:auto, nthreads=nt)
    elseif op == "dg_workspace_batch"
        out = Vector{Float64}(undef, length(seqs))
        ws = SeqFold.FoldWorkspace(temp=37.0, molecule=:auto)
        SeqFold.batch!(out, ws, seqs; nthreads=nt)
    elseif op == "fold_workspace_batch"
        out = Vector{SeqFold.FoldResult}(undef, length(seqs))
        ws = SeqFold.FoldWorkspace(temp=37.0, molecule=:auto)
        SeqFold.batch!(out, ws, seqs; nthreads=nt)
    else
        error("unknown op: $op")
    end
    GC.gc()
    println(join([op, ARGS[2], string(Sys.maxrss())], ","))
end
main()
