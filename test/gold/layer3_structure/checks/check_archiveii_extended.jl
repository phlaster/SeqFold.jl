#!/usr/bin/env julia
#
# Extended ArchiveII structure validation benchmark: 234 RNAs covering all
# nine standard families and stratified across their available length ranges.
# Standalone validation benchmark; the routine Pkg.test() gate remains the
# small 80-RNA subset.
#
# Run with:
#   julia --project=. test/gold/layer3_structure/checks/check_archiveii_extended.jl

module GoldArchiveIIExtended

using SeqFold

const MEAN_SENS_LIMIT = 0.28
const MEAN_PPV_LIMIT = 0.28
const MEAN_F1_LIMIT = 0.25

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

function check(; verbose::Bool=true)
    path = joinpath(@__DIR__, "..", "data", "archiveii_extended.csv")
    lines = readlines(path)
    overall_s = Float64[]
    overall_p = Float64[]
    overall_f = Float64[]
    per_family = Dict{String,NamedTuple{(:s, :p, :f),Tuple{Vector{Float64},Vector{Float64},Vector{Float64}}}}()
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
        fam = get!(per_family, family) do
            (s=Float64[], p=Float64[], f=Float64[])
        end
        push!(fam.s, s)
        push!(fam.p, p)
        push!(fam.f, f)
    end
    elapsed = time() - t0
    n = length(overall_s)
    mean_s = sum(overall_s) / n
    mean_p = sum(overall_p) / n
    mean_f = sum(overall_f) / n
    failures = String[]
    mean_s >= MEAN_SENS_LIMIT ||
        push!(failures, "mean sensitivity $(round(mean_s; digits=3)) < $MEAN_SENS_LIMIT")
    mean_p >= MEAN_PPV_LIMIT ||
        push!(failures, "mean PPV $(round(mean_p; digits=3)) < $MEAN_PPV_LIMIT")
    mean_f >= MEAN_F1_LIMIT ||
        push!(failures, "mean F1 $(round(mean_f; digits=3)) < $MEAN_F1_LIMIT")
    if verbose
        println("ArchiveII extended structure benchmark (all families, length-stratified):")
        println("  n=$n, time=$(round(elapsed; digits=2)) s")
        println("  overall: sens=$(round(mean_s; digits=3)) ppv=$(round(mean_p; digits=3)) f1=$(round(mean_f; digits=3))")
        for family in sort(collect(keys(per_family)))
            fam = per_family[family]
            m = length(fam.f)
            println("    $family: n=$m sens=$(round(sum(fam.s)/m; digits=3)) ppv=$(round(sum(fam.p)/m; digits=3)) f1=$(round(sum(fam.f)/m; digits=3))")
        end
        if isempty(failures)
            println("  OK: extended structure benchmark above regression floors")
        else
            for msg in failures
                println("  FAIL: $msg")
            end
        end
    end
    return (; n, mean_s, mean_p, mean_f, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldArchiveIIExtended.check()
    isempty(result.failures) || error("ArchiveII extended structure gold check failed")
end
