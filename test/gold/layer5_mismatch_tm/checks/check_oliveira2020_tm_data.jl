module GoldOliveira2020MismatchTmData

const FULL_TSV = joinpath(@__DIR__, "..", "data", "oliveira2020_mismatch_tm.tsv")
const CORE_TSV = joinpath(@__DIR__, "..", "data", "oliveira2020_mismatch_tm_core.tsv")
const EXPECTED_HEADER = [
    "source_rank_1based", "center_trimer", "top_trimer", "bottom_trimer",
    "sequence_top_5to3", "sequence_bottom_aligned", "mismatch_class",
    "sequence_split", "mismatch_count", "mismatch_positions_central_1based",
    "mismatch_positions_duplex_1based", "mismatch_pairs", "Tm_measured_C",
    "Tm_uncertainty_C", "Ti0_published_predicted_C", "tau_published",
    "Tm_raw_or_derived", "NaCl_mM", "sodium_phosphate_mM", "pH",
    "total_strand_conc_uM", "labels", "buffer", "method", "doi", "source_table",
]
const EXPECTED_CLASSES = Dict("canonical" => 64, "single" => 576, "double" => 1728, "triple" => 1728)
const EXPECTED_SPLITS = Set(["train", "val", "test"])

@inline function _comp(c::Char)::Char
    c == 'A' && return 'T'
    c == 'C' && return 'G'
    c == 'G' && return 'C'
    c == 'T' && return 'A'
    error("bad base $c")
end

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
    expect(length(full) == 4096, "expected 4096 full rows, got $(length(full))")
    expect(length(core) == 256, "expected 256 core rows, got $(length(core))")

    ranks = sort([parse(Int, r["source_rank_1based"]) for r in full])
    expect(ranks == collect(1:4096), "full source ranks are not a permutation of 1:4096")
    center_count = length(unique(r["center_trimer"] for r in full))
    expect(center_count == 4096, "expected 4096 unique center trimer duplexes, got $center_count")
    seq_count = length(unique(r["sequence_top_5to3"] for r in full))
    expect(seq_count == 64, "expected 64 unique top sequences (64 bottom variants each), got $seq_count")
    duplex_count = length(unique((r["sequence_top_5to3"], r["sequence_bottom_aligned"]) for r in full))
    expect(duplex_count == 4096, "expected 4096 unique aligned duplexes, got $duplex_count")

    class_counts = Dict{String,Int}()
    split_counts = Dict{String,Int}()
    for r in full
        class = r["mismatch_class"]
        class_counts[class] = get(class_counts, class, 0) + 1
        split = r["sequence_split"]
        split_counts[split] = get(split_counts, split, 0) + 1
        expect(split in EXPECTED_SPLITS, "invalid sequence_split $(split)")

        top = r["sequence_top_5to3"]
        bottom = r["sequence_bottom_aligned"]
        trimer_top = r["top_trimer"]
        trimer_bottom = r["bottom_trimer"]
        expect(length(top) == 19 && length(bottom) == 19, "sequence length is not 19 for rank $(r["source_rank_1based"])")
        expect(startswith(top, "CGACGTGC") && endswith(top, "ATGTGCTG"), "top flanks wrong for rank $(r["source_rank_1based"])")
        expect(startswith(bottom, "GCTGCACG") && endswith(bottom, "TACACGAC"), "bottom flanks wrong for rank $(r["source_rank_1based"])")
        expect(r["center_trimer"] == "$(trimer_top)/$(trimer_bottom)", "center_trimer inconsistent")
        positions = String[]
        duplex_positions = String[]
        pairs = String[]
        for k in 1:3
            if trimer_bottom[k] != _comp(trimer_top[k])
                push!(positions, string(k))
                push!(duplex_positions, string(k + 8))
                push!(pairs, "$k:$(trimer_top[k])/$(trimer_bottom[k])")
            end
        end
        n_mismatch = length(positions)
        expected_class = n_mismatch == 0 ? "canonical" :
                         n_mismatch == 1 ? "single" :
                         n_mismatch == 2 ? "double" : "triple"
        expect(class == expected_class, "mismatch class mismatch for rank $(r["source_rank_1based"])")
        expect(parse(Int, r["mismatch_count"]) == n_mismatch, "mismatch_count mismatch for rank $(r["source_rank_1based"])")
        expect(r["mismatch_positions_central_1based"] == join(positions, ';'), "central mismatch positions wrong")
        expect(r["mismatch_positions_duplex_1based"] == join(duplex_positions, ';'), "duplex mismatch positions wrong")
        expect(r["mismatch_pairs"] == join(pairs, ';'), "mismatch_pairs wrong")
        expect(r["Tm_raw_or_derived"] == "measured", "Tm must be measured")
        expect(r["Tm_uncertainty_C"] == "", "source reports no Tm uncertainty; field must be empty")
        tm = parse(Float64, r["Tm_measured_C"])
        expect(isfinite(tm) && 41.0 <= tm <= 70.0, "Tm out of source range at rank $(r["source_rank_1based"])")
        expect(isfinite(parse(Float64, r["Ti0_published_predicted_C"])), "bad published Ti0")
        expect(isfinite(parse(Float64, r["tau_published"])), "bad published tau")
        expect(r["NaCl_mM"] == "50" && r["sodium_phosphate_mM"] == "10" && r["pH"] == "7.4", "conditions mismatch")
        expect(r["total_strand_conc_uM"] == "1.0", "strand concentration mismatch")
        expect(r["labels"] == "5'-fluorescein/3'-dabcyl", "label metadata mismatch")
        expect(r["doi"] == "10.1039/D0SC01700K", "DOI mismatch")
        expect(r["source_table"] == "ESI Table S1", "source table mismatch")
    end
    expect(class_counts == EXPECTED_CLASSES, "class counts mismatch: $class_counts")
    expect(sum(values(split_counts)) == 4096, "split counts do not sum to 4096")

    full_by_rank = Dict(parse(Int, r["source_rank_1based"]) => r for r in full)
    core_class_counts = Dict{String,Int}()
    core_rank_count = 0
    for r in core
        rank = parse(Int, r["source_rank_1based"])
        expect(haskey(full_by_rank, rank), "core rank $rank is not in full table")
        if haskey(full_by_rank, rank)
            expect(r == full_by_rank[rank], "core row differs from full row at rank $rank")
        end
        class = r["mismatch_class"]
        core_class_counts[class] = get(core_class_counts, class, 0) + 1
        core_rank_count += 1
    end
    expect(core_rank_count == 256, "core row count mismatch")
    expect(core_class_counts == Dict("canonical" => 64, "single" => 64, "double" => 64, "triple" => 64),
           "core class counts mismatch: $core_class_counts")
    core_ranks = [parse(Int, r["source_rank_1based"]) for r in core]
    expect(core_ranks == sort(core_ranks), "core ranks not sorted")

    if verbose
        println("Oliveira 2020 gold data check: full=$(length(full)), core=$(length(core)), classes=$class_counts, splits=$split_counts")
    end
    return (; full_n = length(full), core_n = length(core), class_counts, split_counts, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldOliveira2020MismatchTmData.check()
    isempty(result.failures) || error("Oliveira 2020 gold data check failed: $(join(result.failures, "; "))")
end
