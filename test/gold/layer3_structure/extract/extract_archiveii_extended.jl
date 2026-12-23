#!/usr/bin/env julia
# Extract the deterministic length-stratified 234-RNA extended ArchiveII subset.
# Usage: julia extract_archiveii_extended.jl ArchiveII_512.csv > .../archiveii_extended.csv
# Source: Sloma & Mathews (2016), Q1Fold Zenodo record 10.5281/zenodo.24330964.

const SELECTION = [
    ("tRNA", 30), ("5S_rRNA", 40), ("SRP", 40), ("RNaseP", 35),
    ("tmRNA", 35), ("16S_rRNA", 30), ("group_I_intron", 12),
    ("23S_rRNA", 6), ("telomerase", 6),
]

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
    length(ARGS) == 1 || error("usage: extract_archiveii_extended.jl ArchiveII_512.csv")
    rows = read_rows(ARGS[1])
    selected = Dict{String,String}[]
    for (family, count) in SELECTION
        group = [r for r in rows if r["family"] == family]
        sort!(group, by = r -> (parse(Int, r["length"]), r["id"]))
        length(group) >= count || error("not enough $(family) sequences: $(length(group))")
        if length(group) == count
            append!(selected, group)
        else
            for i in 0:(count - 1)
                idx = round(Int, 1 + i * (length(group) - 1) / (count - 1))
                push!(selected, group[idx])
            end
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
