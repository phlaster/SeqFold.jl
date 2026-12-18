#!/usr/bin/env julia
#
# Heavy ArchiveII structure benchmark: 125-RNA subset including longer-family
# representatives (SRP, RNaseP, tmRNA, 16S, 23S, group I intron, telomerase).
# Standalone benchmark only; not part of the routine Pkg.test() run.
#
# Run with:
#   julia --project=. test/gold/layer3_structure/checks/check_archiveii_heavy.jl

using SeqFold
using Printf

function base_pairs(db::AbstractString)
    stack = Int[]
    pairs = Set{Tuple{Int,Int}}()
    for (i, c) in enumerate(db)
        if c == '('
            push!(stack, i)
        elseif c == ')'
            push!(pairs, (pop!(stack), i))
        end
    end
    return pairs
end

function main()
    path = joinpath(@__DIR__, "..", "data", "archiveii_subset_heavy.csv")
    lines = readlines(path)
    overall_s = Float64[]
    overall_p = Float64[]
    overall_f = Float64[]
    per_family = Dict{String,Vector{Float64}}()
    t0 = time()
    for (lineno, line) in enumerate(lines)
        lineno == 1 && continue
        isempty(strip(line)) && continue
        parts = split(line, ',')
        length(parts) == 5 || error("line $lineno: expected 5 columns")
        family = parts[2]
        seq = parts[4]
        ref_db = parts[5]
        pred_db = dot_bracket(seq, fold(seq))
        rp = base_pairs(ref_db)
        pp = base_pairs(pred_db)
        tp = length(intersect(rp, pp))
        s = tp / max(length(rp), 1)
        p = tp / max(length(pp), 1)
        f = (s + p) == 0 ? 0.0 : 2 * s * p / (s + p)
        push!(overall_s, s)
        push!(overall_p, p)
        push!(overall_f, f)
        push!(get!(per_family, family, Float64[]), f)
    end
    elapsed = time() - t0
    n = length(overall_s)
    println("ArchiveII heavy structure benchmark:")
    println("  n=$n, time=$(round(elapsed; digits=2)) s")
    println(
        "  overall: sens=$(round(sum(overall_s)/n; digits=3)) ppv=$(round(sum(overall_p)/n; digits=3)) f1=$(round(sum(overall_f)/n; digits=3))"
    )
    for family in sort(collect(keys(per_family)))
        fs = per_family[family]
        println("    $family: n=$(length(fs)) mean_f1=$(round(sum(fs)/length(fs); digits=3))")
    end
end

main()
