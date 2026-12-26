#!/usr/bin/env julia
#
# Layer-2 gold check: Bommarito et al. (2000) Table 1 overhang/core duplex Tm.
# The dataset contains 33 duplexes with a single 5'/3' dangling nucleotide on
# each strand plus 5 core self-complementary duplexes (38 rows total), all at
# 10^-4 M total strand concentration in 1 M NaCl.
#
# Run with:
#   julia --startup-file=no --project=. test/gold/layer2_tm/checks/check_bommarito2000_tm.jl

module GoldBommarito2000Tm

using SeqFold

const CONDITIONS = MeltingConditions(100000.0, 0.0, 1000.0, 0.0, 0.0, 0.0, 0.0)
const MAE_LIMIT = 2.0
const RMS_LIMIT = 2.5
const MAX_LIMIT = 5.0

struct TmRow
    seq1::String
    seq2::String
    tm_exp::Float64
    kind::String
    source::String
end

function read_rows()
    path = joinpath(@__DIR__, "..", "data", "bommarito2000_tm.tsv")
    rows = TmRow[]
    for (lineno, line) in enumerate(eachline(path))
        isempty(strip(line)) && continue
        startswith(line, "seq1\t") && continue
        parts = split(line, '\t'; keepempty=true)
        length(parts) == 5 || error("line $lineno: expected 5 columns")
        push!(rows, TmRow(parts[1], parts[2], parse(Float64, parts[3]),
                          parts[4], parts[5]))
    end
    return rows
end

stats(errs) = (
    n = length(errs),
    bias = sum(errs) / length(errs),
    mae = sum(abs, errs) / length(errs),
    rms = sqrt(sum(abs2, errs) / length(errs)),
    maxabs = maximum(abs, errs),
)

function check(; verbose::Bool = true)
    rows = read_rows()
    failures = String[]
    length(rows) == 38 || push!(failures, "expected 38 rows, got $(length(rows))")
    counts = Dict{String,Int}()
    errs_by_kind = Dict{String,Vector{Float64}}()
    errs_overhang = Float64[]
    errs_all = Float64[]
    for (idx, row) in enumerate(rows)
        counts[row.kind] = get(counts, row.kind, 0) + 1
        pred = tm(row.seq1, row.seq2; conditions=CONDITIONS, overhangs=true)
        err = pred - row.tm_exp
        push!(errs_all, err)
        push!(get!(errs_by_kind, row.kind, Float64[]), err)
        if row.kind != "core"
            push!(errs_overhang, err)
        else
            default_pred = tm(row.seq1, row.seq2; conditions=CONDITIONS)
            default_pred == pred ||
                push!(failures, "core row $idx default vs overhangs mismatch")
        end
        cache_pred = SeqFold.tm_cache(row.seq1, row.seq2; conditions=CONDITIONS,
                                      overhangs=true)[1, end]
        cache_pred == pred ||
            push!(failures, "row $idx tm_cache mismatch: $cache_pred vs $pred")
        isfinite(pred) || push!(failures, "row $idx returned non-finite tm")
    end
    counts["core"] == 5 || push!(failures, "expected 5 core rows, got $(get(counts, "core", 0))")
    counts["dangle5"] == 17 || push!(failures, "expected 17 5' dangle rows, got $(get(counts, "dangle5", 0))")
    counts["dangle3"] == 16 || push!(failures, "expected 16 3' dangle rows, got $(get(counts, "dangle3", 0))")

    overall = stats(errs_all)
    overhang = stats(errs_overhang)
    by_kind = Dict(k => stats(v) for (k, v) in errs_by_kind)
    overall.mae <= MAE_LIMIT ||
        push!(failures, "all MAE $(round(overall.mae; digits=2)) > $MAE_LIMIT")
    overall.rms <= RMS_LIMIT ||
        push!(failures, "all RMS $(round(overall.rms; digits=2)) > $RMS_LIMIT")
    overall.maxabs <= MAX_LIMIT ||
        push!(failures, "all max |err| $(round(overall.maxabs; digits=2)) > $MAX_LIMIT")
    overhang.mae <= MAE_LIMIT ||
        push!(failures, "overhang MAE $(round(overhang.mae; digits=2)) > $MAE_LIMIT")
    overhang.rms <= RMS_LIMIT ||
        push!(failures, "overhang RMS $(round(overhang.rms; digits=2)) > $RMS_LIMIT")
    overhang.maxabs <= MAX_LIMIT ||
        push!(failures, "overhang max |err| $(round(overhang.maxabs; digits=2)) > $MAX_LIMIT")

    if verbose
        println("Bommarito 2000 overhang/core Tm benchmark (n=$(overall.n)):")
        println("  overall: bias=$(round(overall.bias; digits=2)) mae=$(round(overall.mae; digits=2)) " *
                "rms=$(round(overall.rms; digits=2)) max=$(round(overall.maxabs; digits=2))")
        println("  overhang: n=$(overhang.n) bias=$(round(overhang.bias; digits=2)) " *
                "mae=$(round(overhang.mae; digits=2)) rms=$(round(overhang.rms; digits=2)) " *
                "max=$(round(overhang.maxabs; digits=2))")
        for k in ("dangle5", "dangle3", "core")
            s = by_kind[k]
            println("  $k: n=$(s.n) bias=$(round(s.bias; digits=2)) mae=$(round(s.mae; digits=2)) " *
                    "rms=$(round(s.rms; digits=2)) max=$(round(s.maxabs; digits=2))")
        end
        isempty(failures) ? println("  OK: Bommarito 2000 gold verified") :
            foreach(f -> println("  FAIL: $f"), failures)
    end
    return (; n=overall.n, overall, overhang, by_kind, counts, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldBommarito2000Tm.check()
    isempty(result.failures) || error("Bommarito 2000 Tm gold check failed")
end
