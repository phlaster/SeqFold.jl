module GoldVallone1999DNAHairpin

using SeqFold

const TSV = joinpath(@__DIR__, "..", "data", "vallone1999_dna_hairpins.tsv")

function _read_rows(path::AbstractString)
    lines = filter(l -> !isempty(strip(l)), readlines(path))
    header = String.(split(lines[1], '\t'; keepempty = true))
    rows = Dict{String,String}[]
    for line in lines[2:end]
        parts = String.(split(line, '\t'; keepempty = true))
        push!(rows, Dict(zip(header, parts)))
    end
    return rows
end

function _stats(errs::Vector{Float64})
    n = length(errs)
    n == 0 && return (; n = 0, bias = NaN, mae = NaN, rms = NaN, maxabs = NaN)
    return (;
        n,
        bias = sum(errs) / n,
        mae = sum(abs, errs) / n,
        rms = sqrt(sum(abs2, errs) / n),
        maxabs = maximum(abs, errs),
    )
end

"""
Compare SeqFold DNA hairpin folding at 20 °C (293.15 K) with the source's
model-independent calorimetric ΔG and its optical van't Hoff ΔG separately.
The paper's buffer is 115 mM Na+ (100 mM NaCl + 10 mM sodium phosphate + 1 mM
EDTA, pH 7.5); SeqFold is evaluated with its opt-in monovalent `salt=115`,
while phosphate/EDTA/pH remain an explicit limitation. Non-two-state rows are
retained and flagged, not silently dropped.
"""
function check(; verbose::Bool = true)
    rows = _read_rows(TSV)
    errs_vh = Float64[]
    errs_cal = Float64[]
    errs_vh_two_state = Float64[]
    errs_cal_two_state = Float64[]
    failures = String[]
    for r in rows
        seq = r["sequence_5to3"]
        pred = dg(seq; temp = 20.0, molecule = :dna, salt = 115.0)
        exp_vh = parse(Float64, r["deltaG_vH_293K_kcal_mol"])
        exp_cal = parse(Float64, r["deltaG_cal_293K_kcal_mol"])
        ev = pred - exp_vh
        ec = pred - exp_cal
        isfinite(ev) && isfinite(ec) || push!(failures, "non-finite prediction for $(r["hairpin_id"])")
        push!(errs_vh, ev)
        push!(errs_cal, ec)
        if r["non_two_state_flag"] == "no"
            push!(errs_vh_two_state, ev)
            push!(errs_cal_two_state, ec)
        end
    end
    vh = _stats(errs_vh)
    cal = _stats(errs_cal)
    vh_ts = _stats(errs_vh_two_state)
    cal_ts = _stats(errs_cal_two_state)
    if verbose
        println("Vallone 1999 DNA hairpin folding baseline: n=$(vh.n) (two-state n=$(vh_ts.n))")
        println("  vs ΔG_vH:  bias=$(round(vh.bias; digits=2)) MAE=$(round(vh.mae; digits=2)) RMS=$(round(vh.rms; digits=2)) max=$(round(vh.maxabs; digits=2)) kcal/mol")
        println("  vs ΔG_cal: bias=$(round(cal.bias; digits=2)) MAE=$(round(cal.mae; digits=2)) RMS=$(round(cal.rms; digits=2)) max=$(round(cal.maxabs; digits=2)) kcal/mol")
    end
    return (; vs_vh = vh, vs_cal = cal, vs_vh_two_state = vh_ts, vs_cal_two_state = cal_ts, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldVallone1999DNAHairpin.check()
    isempty(result.failures) || error("Vallone 1999 hairpin check failed: $(join(result.failures, "; "))")
end
