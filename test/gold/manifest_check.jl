module GoldSourceManifest

const TSV = joinpath(@__DIR__, "source_manifest.tsv")
const REQUIRED_COLUMNS = [
    "dataset_id", "publication", "year", "doi", "article_url", "dataset_url",
    "accessed", "paper_license", "dataset_license", "local_source",
    "included_rows", "core_rows", "observable", "conditions", "raw_or_derived",
    "splits_and_holdout", "status", "exclusions_and_uncertainties",
]
const EXPECTED_DATASETS = Set([
    "oliveira2020_mismatch_tm", "ke2025_array_melt", "ke2025_bulk_uv",
    "vallone1999_dna_hairpins",
])
const EXPECTED_ROWS = Dict(
    "oliveira2020_mismatch_tm" => (4096, 256),
    "ke2025_array_melt" => (27732, 344),
    "ke2025_bulk_uv" => (0, 0),
    "vallone1999_dna_hairpins" => (28, 28),
)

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
    header, rows = read_tsv(TSV)
    expect(header == REQUIRED_COLUMNS, "manifest header mismatch")
    ids = Set(r["dataset_id"] for r in rows)
    expect(ids == EXPECTED_DATASETS, "manifest dataset ids mismatch: $ids")
    expect(length(rows) == length(EXPECTED_DATASETS), "expected $(length(EXPECTED_DATASETS)) manifest rows, got $(length(rows))")
    for r in rows
        id = r["dataset_id"]
        expect(!isempty(r["doi"]), "$id missing DOI")
        expect(!isempty(r["paper_license"]), "$id missing paper license")
        expect(!isempty(r["dataset_license"]), "$id missing dataset license")
        expect(!isempty(r["local_source"]), "$id missing local source")
        expect(!isempty(r["conditions"]), "$id missing conditions")
        expect(!isempty(r["raw_or_derived"]), "$id missing raw/derived note")
        expect(!isempty(r["splits_and_holdout"]), "$id missing split/holdout note")
        expect(!isempty(r["status"]), "$id missing status")
        expect(!isempty(r["exclusions_and_uncertainties"]), "$id missing exclusions/uncertainties")
        expect(haskey(EXPECTED_ROWS, id), "unexpected dataset id $id")
        if haskey(EXPECTED_ROWS, id)
            expected = EXPECTED_ROWS[id]
            inc = parse(Int, r["included_rows"])
            core = parse(Int, r["core_rows"])
            expect((inc, core) == expected, "$id row counts $(inc)/$(core) != $(expected)")
        end
    end
    if verbose
        println("Gold source manifest check: $(length(rows)) datasets; ids=$(sort(collect(ids)))")
    end
    return (; n = length(rows), ids, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldSourceManifest.check()
    isempty(result.failures) || error("source manifest check failed: $(join(result.failures, "; "))")
end
