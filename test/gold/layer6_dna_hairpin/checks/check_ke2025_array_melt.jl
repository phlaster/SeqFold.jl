module GoldKe2025DNAHairpin

using SeqFold

const FULL_TSV = joinpath(@__DIR__, "..", "data", "ke2025_array_melt.tsv")
const CORE_TSV = joinpath(@__DIR__, "..", "data", "ke2025_array_melt_core.tsv")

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
Compare SeqFold DNA folding at 37 °C (default 1 M Na+ reference state) with the
source's 1 M Na+ salt-corrected ΔG_37. Array Melt was measured on a surface in
25 mM NaCl + 50 mM HEPES pH 8.0; the source applied its Eq. 10 salt correction
to 1 M Na+ (paper notes 88 mM assumed Na+), so this is a derived reference
observable and not a direct buffer-condition measurement.
"""
function check(; subset::Symbol = :core, verbose::Bool = true)
    path = subset == :core ? CORE_TSV : subset == :full ? FULL_TSV :
           error("subset must be :core or :full")
    rows = _read_rows(path)
    by_series = Dict{String,Vector{Float64}}()
    by_split = Dict{String,Vector{Float64}}()
    all_errs = Float64[]
    failures = String[]
    for r in rows
        seq = r["sequence_5to3"]
        pred = dg(seq; temp = 37.0, molecule = :dna)
        exp = parse(Float64, r["dG_37_1M_Na_kcal_mol"])
        err = pred - exp
        isfinite(err) || push!(failures, "non-finite prediction for $(r["record_id"])")
        push!(all_errs, err)
        push!(get!(by_series, r["series"], Float64[]), err)
        push!(get!(by_split, r["sequence_split"], Float64[]), err)
    end
    overall = _stats(all_errs)
    series_stats = Dict(k => _stats(v) for (k, v) in by_series)
    split_stats = Dict(k => _stats(v) for (k, v) in by_split)
    if verbose
        println("Ke 2025 DNA hairpin folding baseline ($subset): n=$(overall.n), bias=$(round(overall.bias; digits=2)), MAE=$(round(overall.mae; digits=2)), RMS=$(round(overall.rms; digits=2)), max=$(round(overall.maxabs; digits=2)) kcal/mol")
        for k in sort(collect(keys(series_stats)))
            s = series_stats[k]
            println("  $k n=$(s.n) bias=$(round(s.bias; digits=2)) MAE=$(round(s.mae; digits=2)) RMS=$(round(s.rms; digits=2)) max=$(round(s.maxabs; digits=2))")
        end
    end
    return (; overall, by_series = series_stats, by_split = split_stats, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldKe2025DNAHairpin.check(; subset = :full)
    isempty(result.failures) || error("Ke 2025 DNA hairpin check failed: $(join(result.failures, "; "))")
end
