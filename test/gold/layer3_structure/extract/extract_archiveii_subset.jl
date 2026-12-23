#!/usr/bin/env julia
# Extract a deterministic expanded 80-RNA subset of the ArchiveII benchmark.
# Usage: julia extract_archiveii_subset.jl ArchiveII_512.csv > .../archiveii_subset80.csv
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
    length(ARGS) == 1 || error("usage: extract_archiveii_subset.jl ArchiveII_512.csv")
    rows = read_rows(ARGS[1])
    selected = Dict{String,String}[]
    for (family, max_len, count) in [("tRNA", 90, 25), ("5S_rRNA", 125, 25),
                                      ("SRP", 120, 25), ("16S_rRNA", 140, 5)]
        group = [r for r in rows if r["family"] == family && parse(Int, r["length"]) <= max_len]
        sort!(group, by = r -> r["id"])
        length(group) >= count || error("not enough $(family) sequences: $(length(group))")
        step = div(length(group), count)
        for i in 0:(count - 1)
            push!(selected, group[i * step + 1])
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
