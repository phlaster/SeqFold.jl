#!/usr/bin/env julia
# Batch scaling diagnostics: scalar vs *_batch vs reusable batch! vs nthreads.
# Usage: JULIA_NUM_THREADS=4 julia --startup-file=no --project=<scratch-with-Chairmarks> test/benchmarks/measure_batch_scaling.jl OUT.csv
using SeqFold, Chairmarks, Statistics, Random, Printf

const NSEQS = 24
const LENGTHS = [20, 40, 80]
const SECONDS = 0.8

make_seqs(rng, n, dna) = begin
    bases = dna ? collect("ACGT") : collect("ACGU")
    [String(rand(rng, bases, LENGTHS[mod1(i, length(LENGTHS))])) for i in 1:n]
end

bench_med(f; seconds=SECONDS) = median(@be f() seconds=seconds).time * 1e3

function alloc_bytes(f)
    f()
    GC.gc()
    return @allocated f()
end

function emit(io, op, scenario, nseqs, nt, f)
    @printf(io, "%s,%s,%d,%s,%.6g,%.0f\n", op, scenario, nseqs, nt, bench_med(f), alloc_bytes(f))
end

function main()
    length(ARGS) == 1 || error("usage: measure_batch_scaling.jl OUT.csv")
    rng = MersenneTwister(20261226)
    dna_seqs = make_seqs(rng, NSEQS, true)
    rna_seqs = make_seqs(rng, NSEQS, false)
    seqs = vcat(dna_seqs, rna_seqs)
    nt_values = (1, 2, :all)
    open(ARGS[1], "w") do io
        println(io, "operation,scenario,nseqs,nthreads,median_ms,alloc_bytes")
        emit(io, "tm", "scalar", NSEQS, "1", () -> [tm(s) for s in dna_seqs])
        ws_tm = SeqFold.TmWorkspace(conditions=:pcr)
        out_tm = Vector{Float64}(undef, NSEQS)
        for nt in nt_values
            nt_label = nt === :all ? "all" : string(nt)
            emit(io, "tm", "batch", NSEQS, nt_label, () -> tm_batch(dna_seqs; nthreads=nt))
            emit(io, "tm", "workspace_batch", NSEQS, nt_label,
                 () -> SeqFold.batch!(out_tm, ws_tm, dna_seqs; nthreads=nt))
        end
        emit(io, "dg", "scalar", length(seqs), "1", () -> [dg(s; molecule=:auto) for s in seqs])
        emit(io, "fold", "scalar", length(seqs), "1", () -> [fold(s; molecule=:auto) for s in seqs])
        ws_f = SeqFold.FoldWorkspace(temp=37.0, molecule=:auto)
        out_dg = Vector{Float64}(undef, length(seqs))
        out_fold = Vector{SeqFold.FoldResult}(undef, length(seqs))
        for nt in nt_values
            nt_label = nt === :all ? "all" : string(nt)
            emit(io, "dg", "batch", length(seqs), nt_label,
                 () -> dg_batch(seqs; molecule=:auto, nthreads=nt))
            emit(io, "fold", "batch", length(seqs), nt_label,
                 () -> fold_batch(seqs; molecule=:auto, nthreads=nt))
            emit(io, "dg", "workspace_batch", length(seqs), nt_label,
                 () -> SeqFold.batch!(out_dg, ws_f, seqs; nthreads=nt))
            emit(io, "fold", "workspace_batch", length(seqs), nt_label,
                 () -> SeqFold.batch!(out_fold, ws_f, seqs; nthreads=nt))
        end
    end
end
main()
