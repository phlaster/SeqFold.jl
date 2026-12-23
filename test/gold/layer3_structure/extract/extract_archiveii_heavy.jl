#!/usr/bin/env julia
# Extract the deterministic 125-RNA heavy ArchiveII subset.
# Usage: julia extract_archiveii_heavy.jl ArchiveII_512.csv > .../archiveii_subset_heavy.csv
# Source: Sloma & Mathews (2016), Q1Fold Zenodo record 10.5281/zenodo.24330964.

function read_rows(path)
    lines = readlines(path)
    header = split(strip(lines[1]), ',')
    rows = Dict{String,String}[]
    for line in lines[2:end]
        isempty(strip(line)) && continue
        vals = split(line, ',')
        length(vals) == length(header) || continue
        push!(rows, Dict(header[i] => String(vals[i]) for i in eachindex(header)))
    end
    return rows
end

function main()
    length(ARGS) == 1 || error("usage: extract_archiveii_heavy.jl ArchiveII_512.csv")
    rows = read_rows(ARGS[1])
    selected = Dict{String,String}[]
    selected_ids = Set{String}()

    for (family, max_len, count) in [("tRNA", 90, 25), ("5S_rRNA", 125, 25),
                                      ("SRP", 120, 25), ("16S_rRNA", 140, 5)]
        group = [r for r in rows if r["family"] == family && parse(Int, r["length"]) <= max_len]
        sort!(group, by = r -> r["id"])
        length(group) >= count || error("not enough $(family) sequences: $(length(group))")
        step = div(length(group), count)
        for i in 0:(count - 1)
            r = group[i * step + 1]
            if !(r["id"] in selected_ids)
                push!(selected_ids, r["id"])
                push!(selected, r)
            end
        end
    end

    extra_specs = [("SRP", 140, nothing, 10), ("RNaseP", nothing, nothing, 10),
                   ("tmRNA", nothing, nothing, 10), ("16S_rRNA", nothing, nothing, 8),
                   ("23S_rRNA", nothing, nothing, 3), ("group_I_intron", nothing, nothing, 3),
                   ("telomerase", nothing, nothing, 1)]
    for (family, min_len, max_len, count) in extra_specs
        group = [r for r in rows
                 if r["family"] == family && !(r["id"] in selected_ids) &&
                    (min_len === nothing || parse(Int, r["length"]) > min_len) &&
                    (max_len === nothing || parse(Int, r["length"]) <= max_len)]
        sort!(group, by = r -> (parse(Int, r["length"]), r["id"]))
        for r in group[1:min(count, length(group))]
            push!(selected_ids, r["id"])
            push!(selected, r)
        end
    end

    println("id,family,length,sequence,dotbracket")
    for r in selected
        println(join([r["id"], r["family"], r["length"], r["sequence"], r["dotbracket"]], ','))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
