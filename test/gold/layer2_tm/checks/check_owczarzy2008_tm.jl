#!/usr/bin/env julia
#
# Layer-2 gold check: compare SeqFold.tm against experimental DNA melting
# temperatures from Owczarzy et al. (2008), Biochemistry 47:5336-5353,
# Tables 1 and S1 (92 duplexes, 680 Mg2+ measurements + 74 1 M Na+ references).
#
# Run with:
#   julia --project=. test/gold/check_owczarzy2008_tm.jl
#
# The TSV is produced by test/gold/extract_owczarzy2008_tm.jl.
#
# Two kinds of checks are reported:
#  1. Absolute Tm prediction (sequence + buffer -> Tm) for all 754 points.
#     Expected accuracy is limited by the nearest-neighbour model itself
#     (literature standard error ~1.8 °C); aggregate MAE and RMS thresholds
#     are used rather than a tight per-point tolerance.
#  2. Salt-correction-only accuracy: using the experimentally measured
#     1 M Na+ Tm as reference, apply SeqFold's predicted 1/Tm shift to the
#     Mg2+ buffer and compare with the measured Mg2+ Tm (Table S1, n = 518).
#     The paper reports average error 0.5 °C and max 2.9 °C for this correction.

module GoldOwczarzy2008Tm

using SeqFold

const SEQ_CONC_NM = 1000.0
# Literature standard error of NN Tm predictions (~1.8 °C) -> aggregate bounds.
const ABS_MAE_LIMIT = 2.0
const ABS_RMS_LIMIT = 2.5
const ABS_MAX_LIMIT = 7.0
# Paper reports average 0.5 °C and max 2.9 °C for its salt correction.
const SALT_MAE_LIMIT = 1.0
const SALT_RMS_LIMIT = 1.2
const SALT_MAX_LIMIT = 3.0

struct TmRow
    seq::String
    mg::Float64
    na::Float64
    k::Float64
    tris::Float64
    tm_exp::Float64
    table::String
end

function read_rows()
    path = joinpath(@__DIR__, "..", "data", "owczarzy2008_tm.tsv")
    rows = TmRow[]
    for (lineno, line) in enumerate(eachline(path))
        isempty(strip(line)) && continue
        startswith(line, "seq\t") && continue
        parts = split(line, '\t'; keepempty=true)
        length(parts) == 7 || error("line $lineno: expected 7 columns")
        push!(
            rows,
            TmRow(
                parts[1],
                parse(Float64, parts[2]),
                parse(Float64, parts[3]),
                parse(Float64, parts[4]),
                parse(Float64, parts[5]),
                parse(Float64, parts[6]),
                parts[7],
            ),
        )
    end
    return rows
end

conditions_for(row::TmRow) =
    MeltingConditions(SEQ_CONC_NM, SEQ_CONC_NM, row.na, row.k, row.tris, row.mg, 0.0)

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

    # 1. Absolute prediction.
    abs_errs = Dict{String,Vector{Float64}}()
    abs_all = Float64[]
    for row in rows
        pred = tm(row.seq; conditions = conditions_for(row))
        err = pred - row.tm_exp
        push!(abs_all, err)
        push!(get!(abs_errs, row.table, Float64[]), err)
    end
    abs_overall = stats(abs_all)

    # 2. Salt-correction-only check on TableS1 using experimental 1 M Na+ Tm.
    na_exp = Dict{String,Float64}()
    for row in rows
        row.table == "TableS1_1MNa" && (na_exp[row.seq] = row.tm_exp)
    end
    na_pred_cache = Dict{String,Float64}()
    salt_errs = Float64[]
    for row in rows
        row.table == "TableS1" || continue
        haskey(na_exp, row.seq) || continue
        pred_mg = tm(row.seq; conditions = conditions_for(row))
        pred_na = get!(na_pred_cache, row.seq) do
            tm(
                row.seq;
                conditions = MeltingConditions(
                    SEQ_CONC_NM, SEQ_CONC_NM, 1000.0, 0.0, 0.0, 0.0, 0.0
                ),
            )
        end
        inv_exp_na = 1.0 / (na_exp[row.seq] + 273.15)
        shift = 1.0 / (pred_mg + 273.15) - 1.0 / (pred_na + 273.15)
        pred_from_exp_na = 1.0 / (inv_exp_na + shift) - 273.15
        push!(salt_errs, pred_from_exp_na - row.tm_exp)
    end
    salt = stats(salt_errs)

    if abs_overall.mae > ABS_MAE_LIMIT
        push!(failures, "absolute Tm MAE $(round(abs_overall.mae; digits=2)) > $ABS_MAE_LIMIT °C")
    end
    if abs_overall.rms > ABS_RMS_LIMIT
        push!(failures, "absolute Tm RMS $(round(abs_overall.rms; digits=2)) > $ABS_RMS_LIMIT °C")
    end
    if abs_overall.maxabs > ABS_MAX_LIMIT
        push!(failures, "absolute Tm max |error| $(round(abs_overall.maxabs; digits=2)) > $ABS_MAX_LIMIT °C")
    end
    if salt.mae > SALT_MAE_LIMIT
        push!(failures, "salt-only MAE $(round(salt.mae; digits=2)) > $SALT_MAE_LIMIT °C")
    end
    if salt.rms > SALT_RMS_LIMIT
        push!(failures, "salt-only RMS $(round(salt.rms; digits=2)) > $SALT_RMS_LIMIT °C")
    end
    if salt.maxabs > SALT_MAX_LIMIT
        push!(failures, "salt-only max |error| $(round(salt.maxabs; digits=2)) > $SALT_MAX_LIMIT °C")
    end

    if verbose
        println("Owczarzy et al. 2008 DNA experimental Tm gold check:")
        println("  absolute predictions: n=$(abs_overall.n), bias=$(round(abs_overall.bias; digits=2)), " *
                "MAE=$(round(abs_overall.mae; digits=2)), RMS=$(round(abs_overall.rms; digits=2)), " *
                "max|err|=$(round(abs_overall.maxabs; digits=2)) °C")
        for table in sort(collect(keys(abs_errs)))
            s = stats(abs_errs[table])
            println("    $table: n=$(s.n), bias=$(round(s.bias; digits=2)), MAE=$(round(s.mae; digits=2)), " *
                    "RMS=$(round(s.rms; digits=2)), max|err|=$(round(s.maxabs; digits=2)) °C")
        end
        println("  salt-correction-only (Table S1, exp 1M Na reference): n=$(salt.n), " *
                "MAE=$(round(salt.mae; digits=2)), RMS=$(round(salt.rms; digits=2)), " *
                "max|err|=$(round(salt.maxabs; digits=2)) °C")
        if isempty(failures)
            println("  OK: experimental Tm checks pass within published-accuracy bounds")
        else
            for msg in failures
                println("  FAIL: $msg")
            end
        end
    end
    return (; abs_overall, abs_by_table = abs_errs, salt, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldOwczarzy2008Tm.check()
    isempty(result.failures) || error("Owczarzy 2008 Tm gold check failed")
end
