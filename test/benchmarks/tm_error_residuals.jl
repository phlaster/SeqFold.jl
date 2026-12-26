#!/usr/bin/env julia
# Recompute SeqFold Tm predictions against experimental gold datasets.
# Usage:
#   julia --startup-file=no --project=. test/benchmarks/tm_error_residuals.jl > test/benchmarks/tm_error_residuals.tsv
using SeqFold

function main()
    println("dataset\ttable\tseq\ttm_exp\ttm_pred\terr")
    for (dataset, path) in [
        ("Owczarzy2008", joinpath(@__DIR__, "..", "gold", "layer2_tm", "data", "owczarzy2008_tm.tsv")),
        ("Owczarzy2004", joinpath(@__DIR__, "..", "gold", "layer2_tm", "data", "owczarzy2004_tm.tsv")),
    ]
        for line in eachline(path)
            startswith(line, "seq\t") && continue
            isempty(strip(line)) && continue
            p = split(line, '\t'; keepempty=true)
            length(p) == 7 || error("unexpected row: $line")
            seq, mg, na, k, tris, tm_exp, table = String(p[1]),
                parse(Float64, p[2]), parse(Float64, p[3]), parse(Float64, p[4]),
                parse(Float64, p[5]), parse(Float64, p[6]), String(p[7])
            tm_pred = tm(seq; conditions=MeltingConditions(1000.0, 1000.0, na, k, tris, mg, 0.0))
            err = tm_pred - tm_exp
            println(join([dataset, table, seq, string(tm_exp), string(tm_pred), string(err)], '\t'))
        end
    end
    path = joinpath(@__DIR__, "..", "gold", "layer2_tm", "data", "bommarito2000_tm.tsv")
    for line in eachline(path)
        startswith(line, "seq1\t") && continue
        isempty(strip(line)) && continue
        p = split(line, '\t'; keepempty=true)
        length(p) == 5 || error("unexpected row: $line")
        seq1, seq2, tm_exp, kind = String(p[1]), String(p[2]), parse(Float64, p[3]), String(p[4])
        tm_pred = tm(seq1, seq2; conditions=MeltingConditions(100000.0, 0.0, 1000.0, 0.0, 0.0, 0.0, 0.0), overhangs=true)
        err = tm_pred - tm_exp
        println(join(["Bommarito2000", kind, seq1 * "/" * seq2, string(tm_exp), string(tm_pred), string(err)], '\t'))
    end
end

main()
