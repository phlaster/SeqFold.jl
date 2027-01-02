module GoldOliveira2020MismatchTm

using SeqFold

const FULL_TSV = joinpath(@__DIR__, "..", "data", "oliveira2020_mismatch_tm.tsv")
const CORE_TSV = joinpath(@__DIR__, "..", "data", "oliveira2020_mismatch_tm_core.tsv")

function _read_rows(path::AbstractString)
    lines = filter(l -> !isempty(strip(l)), readlines(path))
    header = String.(split(lines[1], '\t'; keepempty = true))
    col = Dict(h => i for (i, h) in enumerate(header))
    rows = Dict{String,String}[]
    for line in lines[2:end]
        parts = String.(split(line, '\t'; keepempty = true))
        push!(rows, Dict(zip(header, parts)))
    end
    return rows, col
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
Model comparison against Oliveira et al. (2020) ESI Table S1.

Condition mapping (documented in layer5 README):
- total strand concentration 1.0 µM is modeled as 500 nM of each strand;
- only the 50 mM NaCl component is passed to `MeltingConditions`; the 10 mM
  sodium phosphate pH 7.4 buffer and terminal fluorescein/dabcyl labels are not
  represented by SeqFold and remain an explicit limitation of this baseline.
"""
function check(; subset::Symbol = :core, verbose::Bool = true)
    path = subset == :core ? CORE_TSV : subset == :full ? FULL_TSV :
           error("subset must be :core or :full")
    rows, _ = _read_rows(path)
    cond = MeltingConditions(500.0, 500.0, 50.0, 0.0, 0.0, 0.0, 0.0)
    by_class = Dict{String,Vector{Float64}}()
    by_split = Dict{String,Vector{Float64}}()
    all_errs = Float64[]
    failures = String[]
    for r in rows
        pred = tm(r["sequence_top_5to3"], r["sequence_bottom_aligned"]; conditions = cond)
        exp = parse(Float64, r["Tm_measured_C"])
        err = pred - exp
        isfinite(err) || push!(failures, "non-finite prediction for rank $(r["source_rank_1based"])")
        push!(all_errs, err)
        push!(get!(by_class, r["mismatch_class"], Float64[]), err)
        push!(get!(by_split, r["sequence_split"], Float64[]), err)
    end
    overall = _stats(all_errs)
    class_stats = Dict(k => _stats(v) for (k, v) in by_class)
    split_stats = Dict(k => _stats(v) for (k, v) in by_split)
    if verbose
        println("Oliveira 2020 mismatch Tm baseline ($subset): n=$(overall.n), bias=$(round(overall.bias; digits=2)), MAE=$(round(overall.mae; digits=2)), RMS=$(round(overall.rms; digits=2)), max=$(round(overall.maxabs; digits=2)) °C")
        for k in ("canonical", "single", "double", "triple")
            haskey(class_stats, k) || continue
            s = class_stats[k]
            println("  $k n=$(s.n) bias=$(round(s.bias; digits=2)) MAE=$(round(s.mae; digits=2)) RMS=$(round(s.rms; digits=2)) max=$(round(s.maxabs; digits=2))")
        end
    end
    return (; overall, by_class = class_stats, by_split = split_stats, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldOliveira2020MismatchTm.check(; subset = :full)
    isempty(result.failures) || error("Oliveira 2020 mismatch Tm check failed: $(join(result.failures, "; "))")
end
