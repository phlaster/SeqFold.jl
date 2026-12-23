#!/usr/bin/env julia
# Extract DNA tri/tetra loop and multibranch tables from SantaLucia 2004 supplement.
# Usage: julia extract_santalucia2004_supp.jl SUPP_LAYOUT_TXT > .../santalucia2004_dna_supp.tsv
# Source: SantaLucia & Hicks (2004), Annu. Rev. Biophys. Biomol. Struct. 33:415-440,
# file `bb33_santalucia_supmat.pdf` converted with `pdftotext -layout`.

function main()
    length(ARGS) == 1 || error("usage: extract_santalucia2004_supp.jl SUPP_LAYOUT_TXT")
    lines = readlines(ARGS[1])
    tri_re = r"^\s*([ACGTacgt]{5,6})\s+([+-]?\d+(?:\.\d+)?)\s+([+-]?\d+(?:\.\d+)?)\s*$"
    tri = Tuple{String,Float64,Float64}[]
    for line in lines
        m = match(tri_re, line)
        m === nothing && continue
        push!(tri, (uppercase(m.captures[1]), parse(Float64, m.captures[2]), parse(Float64, m.captures[3])))
    end
    length(tri) == 131 || error("expected 131 tri/tetra rows, found $(length(tri))")

    println("lang\ttable\tkey\tdg37\tdh\tsource")
    for (seq, dg, dh) in tri
        println(join(["DNA", "DNA_TRI_TETRA", seq, string(dg), string(dh), "Table S1"], '\t'))
    end

    start = findfirst(line -> occursin("Table S2", line), lines)
    start === nothing && error("Table S2 not found")
    s2_rows = Tuple{Int,Vector{Float64}}[]
    row_re = r"^([3-7])\s+((?:[-+]?\d+\.\d+\s+){6}[-+]?\d+\.\d+)$"
    for line in lines[start:end]
        m = match(row_re, strip(line))
        m === nothing && continue
        vals = parse.(Float64, split(m.captures[2]))
        push!(s2_rows, (parse(Int, m.captures[1]), vals))
    end
    length(s2_rows) == 5 || error("expected 5 multibranch rows, found $(length(s2_rows))")
    for (helices, vals) in s2_rows
        for (idx, val) in enumerate(vals)
            println(join(["DNA", "DNA_MULTIBRANCH_S2", "H$(helices)_SS$(idx - 1)", string(val), "", "Table S2"], '\t'))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
