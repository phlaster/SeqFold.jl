module GoldKe2025DNAHairpinData

const FULL_TSV = joinpath(@__DIR__, "..", "data", "ke2025_array_melt.tsv")
const CORE_TSV = joinpath(@__DIR__, "..", "data", "ke2025_array_melt_core.tsv")
const EXPECTED_HEADER = [
    "record_id", "record_id_1M_Na", "series", "construct_type",
    "sequence_5to3", "target_structure", "sequence_split",
    "dH_kcal_mol", "dH_se_kcal_mol", "dS_kcal_mol_K", "dS_se_kcal_mol_K",
    "Tm_C", "Tm_se_C", "dG_37_kcal_mol", "dG_37_se_kcal_mol",
    "two_state", "fmax", "fmin",
    "dH_1M_Na_kcal_mol", "dH_1M_Na_se_kcal_mol",
    "dS_1M_Na_kcal_mol_K", "dS_1M_Na_se_kcal_mol_K",
    "Tm_1M_Na_C", "Tm_1M_Na_se_C",
    "dG_37_1M_Na_kcal_mol", "dG_37_1M_Na_se_kcal_mol",
    "conditions_tag", "raw_or_derived", "doi",
]
const EXPECTED_SERIES = Dict(
    "MisMatches" => 10725, "Bulges" => 9097, "TETRAloop" => 4691,
    "WatsonCrick" => 2027, "TRIloop" => 1168, "External" => 19, "VARloop" => 5,
)
const EXPECTED_CORE_SERIES = Dict(
    "MisMatches" => 64, "Bulges" => 64, "TETRAloop" => 64, "TRIloop" => 64,
    "WatsonCrick" => 64, "External" => 19, "VARloop" => 5,
)
const SPLITS = Set(["train", "val", "test"])
const NUMERIC_COLS = [
    "dH_kcal_mol", "dH_se_kcal_mol", "dS_kcal_mol_K", "dS_se_kcal_mol_K",
    "Tm_C", "Tm_se_C", "dG_37_kcal_mol", "dG_37_se_kcal_mol",
    "fmax", "fmin", "dH_1M_Na_kcal_mol", "dH_1M_Na_se_kcal_mol",
    "dS_1M_Na_kcal_mol_K", "dS_1M_Na_se_kcal_mol_K",
    "Tm_1M_Na_C", "Tm_1M_Na_se_C",
    "dG_37_1M_Na_kcal_mol", "dG_37_1M_Na_se_kcal_mol",
]

function read_tsv(path::AbstractString)
    lines = filter(l -> !isempty(strip(l)), readlines(path))
    header = String.(split(lines[1], '\t'; keepempty = true))
    rows = Vector{Dict{String,String}}()
    for (lineno, line) in enumerate(lines[2:end])
        parts = String.(split(line, '\t'; keepempty = true))
        length(parts) == length(header) ||
            error("$(basename(path)) line $(lineno + 1): expected $(length(header)) columns, got $(length(parts))")
        push!(rows, Dict(zip(header, parts)))
    end
    return header, rows
end

function check(; verbose::Bool = true)
    failures = String[]
    function expect(cond, msg)
        cond || push!(failures, msg)
    end
    full_header, full = read_tsv(FULL_TSV)
    core_header, core = read_tsv(CORE_TSV)
    expect(full_header == EXPECTED_HEADER, "full header mismatch: $full_header")
    expect(core_header == EXPECTED_HEADER, "core header mismatch: $core_header")
    expect(length(full) == 27732, "expected 27732 full rows, got $(length(full))")
    expect(length(core) == 344, "expected 344 core rows, got $(length(core))")

    ids = Set{String}()
    seqs = Set{String}()
    series_counts = Dict{String,Int}()
    split_counts = Dict{String,Int}()
    renamed = String[]
    for r in full
        id = r["record_id"]
        expect(!(id in ids), "duplicate record_id $id")
        push!(ids, id)
        seq = r["sequence_5to3"]
        expect(!isempty(seq) && all(c -> c in ('A', 'C', 'G', 'T'), seq), "invalid sequence for $id")
        expect(!(seq in seqs), "duplicate sequence $seq")
        push!(seqs, seq)
        expect(all(c -> c in ('(', ')', '.'), r["target_structure"]), "invalid target_structure for $id")
        series = r["series"]
        series_counts[series] = get(series_counts, series, 0) + 1
        split = r["sequence_split"]
        split_counts[split] = get(split_counts, split, 0) + 1
        expect(split in SPLITS, "invalid split $split")
        expect(r["two_state"] == "True", "non-two-state row in arr_v1: $id")
        for col in NUMERIC_COLS
            val = tryparse(Float64, r[col])
            expect(val !== nothing && isfinite(val), "non-finite $col for $id")
        end
        expect(r["conditions_tag"] == "25mM_NaCl_50mM_HEPES_pH8.0_array_surface", "conditions tag mismatch")
        expect(r["raw_or_derived"] == "derived_from_Array_Melt_fit_and_source_1M_Na_salt_correction", "derived tag mismatch")
        expect(r["doi"] == "10.1038/s41467-025-60455-4", "DOI mismatch")
        expect(r["record_id_1M_Na"] != "" && r["dG_37_1M_Na_kcal_mol"] != "", "missing 1M Na fields for $id")
        if r["record_id"] != r["record_id_1M_Na"]
            push!(renamed, r["record_id"])
        end
    end
    expect(length(seqs) == 27732, "expected 27732 unique sequences, got $(length(seqs))")
    expect(series_counts == EXPECTED_SERIES, "series counts mismatch: $series_counts")
    expect(sum(values(split_counts)) == 27732, "split counts do not sum to 27732")
    expect(renamed == ["WB3"], "unexpected record_id_1M naming differences: $renamed")

    full_by_id = Dict(r["record_id"] => r for r in full)
    core_ids = Set{String}()
    core_series = Dict{String,Int}()
    for r in core
        id = r["record_id"]
        expect(!(id in core_ids), "duplicate core record_id $id")
        push!(core_ids, id)
        expect(haskey(full_by_id, id), "core record_id $id not in full table")
        if haskey(full_by_id, id)
            expect(r == full_by_id[id], "core row differs from full row: $id")
        end
        core_series[r["series"]] = get(core_series, r["series"], 0) + 1
    end
    expect(core_series == EXPECTED_CORE_SERIES, "core series counts mismatch: $core_series")

    if verbose
        println("Ke 2025 Array Melt gold data check: full=$(length(full)), core=$(length(core)), series=$series_counts, splits=$split_counts")
    end
    return (; full_n = length(full), core_n = length(core), series_counts, core_series, split_counts, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldKe2025DNAHairpinData.check()
    isempty(result.failures) || error("Ke 2025 Array Melt data check failed: $(join(result.failures, "; "))")
end
