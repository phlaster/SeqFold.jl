#!/usr/bin/env julia
# Chairmarks-based benchmark for SeqFold.jl tm/fold.
# Usage: julia --startup-file=no --project=<env> bench_chairmarks.jl <label> <out.csv>
#
# Protocol: for each length, 100 random DNA sequences (MersenneTwister(12345)).
# Chairmarks benchmarks a nullary function that cycles through the sequence set
# via a counter, so every evaluation uses a fresh (uncached) input -- matching
# the previous wall-clock protocol, which called tm/fold once per sequence.
# Chairmarks auto-calibrates `evals` per sample and collects samples for
# `seconds` (2 s for 5-160 nt, 10 s for 320 nt and 20 s for 640 nt so that the
# 2.5-97.5% quantile band remains meaningful). Statistics.median/mean/quantile
# are field-wise over Chairmarks.Benchmark, so they summarize the
# per-evaluation `time` field.

using SeqFold, Chairmarks, Statistics, Random, Printf

const LENGTHS = [5, 10, 20, 40, 80, 160, 320, 640]
const NSEQS = 100
const SECONDS = 2.0
const _ROT = Ref(0)

next!() = (_ROT[] += 1; _ROT[])

function make_seqs(rng::AbstractRNG, L::Int, n::Int)
    bases = ('A', 'C', 'G', 'T')
    return [join(rand(rng, bases, L)) for _ in 1:n]
end

function sample_seconds(L::Int)
    L >= 640 && return 20.0
    L >= 320 && return 10.0
    return SECONDS
end

function summarize_bench(b::Chairmarks.Benchmark)
    return (mean_ms=mean(b).time * 1e3,
            median_ms=median(b).time * 1e3,
            p90_ms=quantile(b, 0.9).time * 1e3,
            p025_ms=quantile(b, 0.025).time * 1e3,
            p975_ms=quantile(b, 0.975).time * 1e3,
            nsamples=length(b.samples))
end

function bench_tm(seqs::Vector{String}; seconds::Real=SECONDS)
    _ROT[] = 0
    b = @be tm($seqs[mod1(next!(), length($seqs))]) seconds=seconds
    return summarize_bench(b)
end

function bench_fold(seqs::Vector{String}; seconds::Real=SECONDS)
    _ROT[] = 0
    b = @be fold($seqs[mod1(next!(), length($seqs))]) seconds=seconds
    return summarize_bench(b)
end

function main()
    length(ARGS) == 2 || error("usage: bench_chairmarks.jl <label> <out.csv>")
    label, outfile = ARGS
    rng = MersenneTwister(12345)
    open(outfile, "w") do io
        println(io, "length,implementation,operation,mean_ms,median_ms,p90_ms,p025_ms,p975_ms")
        for L in LENGTHS
            seqs = make_seqs(rng, L, NSEQS)
            tm(seqs[1]); fold(seqs[1])  # compile once before timing
            seconds = sample_seconds(L)
            for (op, res) in (("tm", bench_tm(seqs; seconds=seconds)),
                              ("fold", bench_fold(seqs; seconds=seconds)))
                @printf(io, "%d,%s,%s,%.10g,%.10g,%.10g,%.10g,%.10g\n",
                        L, label, op, res.mean_ms, res.median_ms, res.p90_ms,
                        res.p025_ms, res.p975_ms)
                @info "done" label op length=L median_ms=res.median_ms nsamples=res.nsamples
            end
        end
    end
end

main()
