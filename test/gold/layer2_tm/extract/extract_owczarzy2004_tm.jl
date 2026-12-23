#!/usr/bin/env julia
# Extract experimental Tm data from Owczarzy et al. (2004) Table 2.
# Usage: julia extract_owczarzy2004_tm.jl MAIN_TXT > .../owczarzy2004_tm.tsv
# Source converted with: pdftotext -layout owczarzy2004.pdf owczarzy2004.txt

using Printf

const NA_LEVELS = [69.0, 119.0, 220.0, 621.0, 1020.0]
const ROW = r"^([ACGT]{6,})[a-z]?\s+\d+\.\d+\s+((?:\d+\.\d+\s*){5})$"

function main()
    length(ARGS) == 1 || error("usage: extract_owczarzy2004_tm.jl MAIN_TXT")
    lines = readlines(ARGS[1])
    start = findfirst(l -> occursin("Table 2: Experimentally Measured UV", l), lines)
    start === nothing && error("Table 2 heading not found")
    fin = findnext(l -> strip(l) == "a", lines, start + 1)
    fin === nothing && error("Table 2 terminator not found")

    rows = Tuple{String,Vector{Float64}}[]
    for line in lines[start:fin]
        m = match(ROW, strip(line))
        m === nothing && continue
        vals = parse.(Float64, [x.match for x in eachmatch(r"\d+\.\d+", m.captures[2])])
        length(vals) == 5 || error("expected 5 Tm values, found $(length(vals))")
        push!(rows, (m.captures[1], vals))
    end
    length(rows) == 92 || error("Table 2: expected 92 rows, found $(length(rows))")

    println("seq\tMg_mM\tNa_mM\tK_mM\tTris_mM\ttm_exp_C\ttable")
    for (seq, values) in rows
        for (na, tm) in zip(NA_LEVELS, values)
            @printf("%s\t0\t%g\t0\t0\t%s\tOwczarzy2004_Table2\n", seq, na, string(tm))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
