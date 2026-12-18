#!/usr/bin/env julia
#
# Layer-2 gold check: SeqFold.tm against experimental DNA Tm from Owczarzy
# et al. (2004), Biochemistry 43:3537-3554, Table 2 (92 duplexes x five Na+
# concentrations = 460 measurements).
#
# Run with:
#   julia --project=. test/gold/layer2_tm/checks/check_owczarzy2004_tm.jl

module GoldOwczarzy2004Tm

using SeqFold

const SEQ_CONC_NM = 1000.0
const ABS_MAE_LIMIT = 2.0
const ABS_RMS_LIMIT = 2.5
const ABS_MAX_LIMIT = 7.0
const SALT_MAE_LIMIT = 1.0
const SALT_RMS_LIMIT = 1.2
const SALT_MAX_LIMIT = 3.0

struct TmRow
    seq::String
    na::Float64
    tm_exp::Float64
end

function read_rows()
    path = joinpath(@__DIR__, "..", "data", "owczarzy2004_tm.tsv")
    rows = TmRow[]
    for (lineno, line) in enumerate(eachline(path))
        isempty(strip(line)) && continue
        startswith(line, "seq\t") && continue
        parts = split(line, '\t'; keepempty=true)
        length(parts) == 7 || error("line $lineno: expected 7 columns")
        push!(
            rows,
            TmRow(parts[1], parse(Float64, parts[3]), parse(Float64, parts[6])),
        )
    end
    return rows
end

function conditions_for(row::TmRow)
    return MeltingConditions(SEQ_CONC_NM, SEQ_CONC_NM, row.na, 0.0, 0.0, 0.0, 0.0)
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

    abs_all = Float64[]
    for row in rows
        pred = tm(row.seq; conditions = conditions_for(row))
        push!(abs_all, pred - row.tm_exp)
    end
    abs_stats = stats(abs_all)

    # Salt-correction-only check: use measured 1020 mM Na+ Tm as reference.
    exp_1020 = Dict{String,Float64}()
    for row in rows
        row.na == 1020.0 && (exp_1020[row.seq] = row.tm_exp)
    end
    pred_1020_cache = Dict{String,Float64}()
    salt_errs = Float64[]
    for row in rows
        row.na == 1020.0 && continue
        haskey(exp_1020, row.seq) || continue
        pred = tm(row.seq; conditions = conditions_for(row))
        pred_1020 = get!(pred_1020_cache, row.seq) do
            tm(
                row.seq;
                conditions = MeltingConditions(
                    SEQ_CONC_NM, SEQ_CONC_NM, 1020.0, 0.0, 0.0, 0.0, 0.0
                ),
            )
        end
        inv_exp_ref = 1.0 / (exp_1020[row.seq] + 273.15)
        shift = 1.0 / (pred + 273.15) - 1.0 / (pred_1020 + 273.15)
        pred_from_exp_ref = 1.0 / (inv_exp_ref + shift) - 273.15
        push!(salt_errs, pred_from_exp_ref - row.tm_exp)
    end
    salt = stats(salt_errs)

    if abs_stats.mae > ABS_MAE_LIMIT
        push!(failures, "absolute Tm MAE $(round(abs_stats.mae; digits=2)) > $ABS_MAE_LIMIT °C")
    end
    if abs_stats.rms > ABS_RMS_LIMIT
        push!(failures, "absolute Tm RMS $(round(abs_stats.rms; digits=2)) > $ABS_RMS_LIMIT °C")
    end
    if abs_stats.maxabs > ABS_MAX_LIMIT
        push!(failures, "absolute Tm max |error| $(round(abs_stats.maxabs; digits=2)) > $ABS_MAX_LIMIT °C")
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
        println("Owczarzy et al. 2004 Na+ experimental Tm gold check:")
        println(
            "  absolute predictions: n=$(abs_stats.n), bias=$(round(abs_stats.bias; digits=2)), MAE=$(round(abs_stats.mae; digits=2)), RMS=$(round(abs_stats.rms; digits=2)), max|err|=$(round(abs_stats.maxabs; digits=2)) °C"
        )
        println(
            "  salt-correction-only (measured 1020 mM reference): n=$(salt.n), MAE=$(round(salt.mae; digits=2)), RMS=$(round(salt.rms; digits=2)), max|err|=$(round(salt.maxabs; digits=2)) °C"
        )
        if isempty(failures)
            println("  OK: 2004 Na+ experimental Tm checks pass within bounds")
        else
            for msg in failures
                println("  FAIL: $msg")
            end
        end
    end
    return (; abs_stats, salt, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldOwczarzy2004Tm.check()
    isempty(result.failures) || error("Owczarzy 2004 Tm gold check failed")
end
