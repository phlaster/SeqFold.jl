#!/usr/bin/env julia
# Batch scaling diagnostics: scalar vs *_batch vs reusable batch! vs ntasks.
# Usage: julia --startup-file=no --project=<scratch-with-Chairmarks> test/benchmarks/measure_batch_scaling.jl OUT.csv
using SeqFold, Chairmarks, Statistics, Random, Printf

const NSEQS = 24
const LENGTHS = [20, 40, 80]
const SECONDS = 0.8

function make_seqs(rng, n, dna)
    bases = dna ? collect("ACGT") : collect("ACGU")
    [String(rand(rng, bases, LENGTHS[mod1(i, length(LENGTHS))])) for i in 1:n]
end

function bench_med(f; seconds=SECONDS)
    b = @be f() seconds=seconds
    return median(b).time * 1e3
end

function main()
    length(ARGS) == 1 || error("usage: measure_batch_scaling.jl OUT.csv")
    out = ARGS[1]
    rng = MersenneTwister(20261226)
    dna_seqs = make_seqs(rng, NSEQS, true)
    rna_seqs = make_seqs(rng, NSEQS, false)
    open(out, "w") do io
        println(io, "operation,scenario,nseqs,ntasks,median_ms")
        for nt in (1, 2, :all)
            nt_val = nt === :all ? Threads.nthreads() : min(nt, Threads.nthreads())
            nt_label = nt === :all ? "all" : string(nt)
            # tm (DNA only)
            @printf(io, "tm,scalar,%d,1,%.6g\n", NSEQS, bench_med(() -> [tm(s) for s in dna_seqs]))
            @printf(io, "tm,batch,%d,%s,%.6g\n", NSEQS, nt_label, bench_med(() -> tm_batch(dna_seqs; ntasks=nt)))
            ws_tm = SeqFold.TmWorkspace(conditions=:pcr)
            out_tm = Vector{Float64}(undef, NSEQS)
            SeqFold.batch!(out_tm, ws_tm, dna_seqs; ntasks=1)
            @printf(io, "tm,workspace_batch,%d,%s,%.6g\n", NSEQS, nt_label,
                    bench_med(() -> SeqFold.batch!(out_tm, ws_tm, dna_seqs; ntasks=nt)))
            # dg/fold mixed DNA/RNA via :auto
            seqs = vcat(dna_seqs, rna_seqs)
            @printf(io, "dg,scalar,%d,1,%.6g\n", length(seqs), bench_med(() -> [dg(s; molecule=:auto) for s in seqs]))
            @printf(io, "dg,batch,%d,%s,%.6g\n", length(seqs), nt_label, bench_med(() -> dg_batch(seqs; molecule=:auto, ntasks=nt)))
            @printf(io, "fold,scalar,%d,1,%.6g\n", length(seqs), bench_med(() -> [fold(s; molecule=:auto) for s in seqs]))
            @printf(io, "fold,batch,%d,%s,%.6g\n", length(seqs), nt_label, bench_med(() -> fold_batch(seqs; molecule=:auto, ntasks=nt)))
            ws_f = SeqFold.FoldWorkspace(temp=37.0, molecule=:auto)
            out_dg = Vector{Float64}(undef, length(seqs))
            SeqFold.batch!(out_dg, ws_f, seqs; ntasks=1)
            @printf(io, "dg,workspace_batch,%d,%s,%.6g\n", length(seqs), nt_label,
                    bench_med(() -> SeqFold.batch!(out_dg, ws_f, seqs; ntasks=nt)))
            out_fold = Vector{Vector{SeqFold.FoldElement}}(undef, length(seqs))
            SeqFold.batch!(out_fold, ws_f, seqs; ntasks=1)
            @printf(io, "fold,workspace_batch,%d,%s,%.6g\n", length(seqs), nt_label,
                    bench_med(() -> SeqFold.batch!(out_fold, ws_f, seqs; ntasks=nt)))
        end
    end
end
main()
