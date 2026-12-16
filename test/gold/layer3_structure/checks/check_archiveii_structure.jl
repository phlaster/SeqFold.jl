#!/usr/bin/env julia
#
# Layer-3 gold check: statistical folding accuracy on a fixed subset of the
# ArchiveII benchmark (Sloma & Mathews, 2016; distributed via Q1Fold Zenodo
# record 10.5281/zenodo.24330964).
#
# Run with:
#   julia --project=. test/gold/check_archiveii_structure.jl
#
# This is a regression benchmark, not a strict per-sequence oracle: SeqFold's
# model is a simplified Turner model (no coaxial stacking, simplified
# multibranch/dangle treatment, no special RNA hairpin loops), so accepted
# structures are compared statistically with sensitivity/PPV/F1 thresholds
# set below the observed baseline as regression floors.

module GoldArchiveIIStructures

using SeqFold

const MEAN_SENS_LIMIT = 0.30
const MEAN_PPV_LIMIT = 0.30
const MEAN_F1_LIMIT = 0.30

function base_pairs(db::AbstractString)
    stack = Int[]
    pairs = Tuple{Int,Int}[]
    for (i, c) in enumerate(db)
        if c == '('
            push!(stack, i)
        elseif c == ')'
            j = pop!(stack)
            push!(pairs, (j, i))
        end
    end
    return pairs
end

function check(; verbose::Bool = true)
    path = joinpath(@__DIR__, "..", "data", "archiveii_subset80.csv")
    sens = Float64[]
    ppv = Float64[]
    f1s = Float64[]
    for (lineno, line) in enumerate(eachline(path))
        lineno == 1 && continue
        isempty(strip(line)) && continue
        parts = split(line, ',')
        length(parts) == 5 || error("line $lineno: expected 5 columns")
        seq = parts[4]
        ref_db = parts[5]
        pred_db = dot_bracket(seq, fold(seq))
        ref_pairs = Set(base_pairs(ref_db))
        pred_pairs = Set(base_pairs(pred_db))
        tp = length(intersect(ref_pairs, pred_pairs))
        s = tp / max(length(ref_pairs), 1)
        p = tp / max(length(pred_pairs), 1)
        push!(sens, s)
        push!(ppv, p)
        push!(f1s, (s + p) == 0 ? 0.0 : 2 * s * p / (s + p))
    end

    n = length(sens)
    mean_s = sum(sens) / n
    mean_p = sum(ppv) / n
    mean_f1 = sum(f1s) / n
    failures = String[]
    mean_s >= MEAN_SENS_LIMIT ||
        push!(failures, "mean sensitivity $(round(mean_s; digits=3)) < $MEAN_SENS_LIMIT")
    mean_p >= MEAN_PPV_LIMIT ||
        push!(failures, "mean PPV $(round(mean_p; digits=3)) < $MEAN_PPV_LIMIT")
    mean_f1 >= MEAN_F1_LIMIT ||
        push!(failures, "mean F1 $(round(mean_f1; digits=3)) < $MEAN_F1_LIMIT")

    if verbose
        println("ArchiveII expanded structure benchmark (25 tRNA + 25 5S + 25 SRP + 5 16S):")
        println("  n=$n, mean sensitivity=$(round(mean_s; digits=3)), " *
                "mean PPV=$(round(mean_p; digits=3)), mean F1=$(round(mean_f1; digits=3))")
        if isempty(failures)
            println("  OK: structure benchmark above regression floors")
        else
            for msg in failures
                println("  FAIL: $msg")
            end
        end
    end
    return (; n, mean_s, mean_p, mean_f1, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldArchiveIIStructures.check()
    isempty(result.failures) || error("ArchiveII structure gold check failed")
end
