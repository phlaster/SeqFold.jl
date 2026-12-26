#!/usr/bin/env julia
# Measure process peak RSS (Sys.maxrss) for one operation in a fresh process.
# Usage: julia --startup-file=no --project=. test/benchmarks/measure_peak_rss.jl OP LENGTH MOLECULE
# OP in {baseline, fold, dg, dg_cache}; MOLECULE in {dna, rna}.
using SeqFold, Random

function main()
    length(ARGS) == 3 || error("usage: measure_peak_rss.jl OP LENGTH MOLECULE")
    op = ARGS[1]
    L = parse(Int, ARGS[2])
    mol = Symbol(ARGS[3])
    bases = mol === :dna ? collect("ACGT") : collect("ACGU")
    seq = String(rand(MersenneTwister(12345), bases, L))
    if op == "fold"
        fold(seq; molecule=mol)
    elseif op == "dg"
        dg(seq; molecule=mol)
    elseif op == "dg_cache"
        SeqFold.dg_cache(seq; molecule=mol)
    elseif op != "baseline"
        error("unknown op: $op")
    end
    GC.gc()
    println(join(["$op", string(L), string(mol), string(Sys.maxrss())], ","))
end
main()
