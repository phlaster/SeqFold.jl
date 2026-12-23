#!/usr/bin/env julia
# Extract experimental Tm data from Owczarzy et al. (2008) Tables 1 and S1.
# Usage: julia extract_owczarzy2008_tm.jl MAIN_TXT SI_TXT > .../owczarzy2008_tm.tsv
# Source converted with pdftotext -layout from bi702363u.pdf and its SI PDF.

using Printf

const MG_TABLE1 = [0.5, 1.5, 3.0, 10.0, 20.0, 50.0, 125.0, 300.0, 600.0]
const MG_S1 = [0.5, 1.5, 3.0, 10.0, 20.0, 50.0, 125.0]
const ROW1 = r"^([ACGT]{8,})\s+((?:\d+\.\d+[a-z]?\s*){9})$"
const ROW_S1 = r"^([ACGT]{8,})\s+((?:\d+\.\d+[a-z]?\s*){8})$"

tris_for_mg(mg) = mg <= 20.0 ? 2.0 : 10.0

function parse_table4(main_lines)
    header_idx = findfirst(l -> occursin("[Mon+]", l) && occursin("0 mM", l) && occursin("125 mM", l), main_lines)
    header_idx === nothing && error("Table 4 header not found")
    stop_idx = findnext(l -> startswith(strip(l), "Table 5:"), main_lines, header_idx)
    stop_idx === nothing && (stop_idx = length(main_lines))

    rows = Tuple{String,Float64,Float64,Float64}[]
    mgs = Tuple{Float64,Float64}[]
    cur_seq = nothing
    plus_mon = r"^(\d+(?:\.\d+)?)\s*(mM|M)\b(.*)$"
    for line in main_lines[header_idx:stop_idx]
        if occursin("[Mon+]", line) && occursin("0 mM", line)
            mgs = Tuple{Float64,Float64}[]
            for m in eachmatch(r"(\d+(?:\.\d+)?)\s*mM", line)
                start0 = m.offset - 1
                center = start0 + ncodeunits(m.match) / 2.0
                push!(mgs, (parse(Float64, m.captures[1]), center))
            end
            continue
        end
        if occursin(r"\(ODN\d+\)", line)
            sm = match(r"^\s*([ACGT]{8,})", line)
            sm !== nothing && (cur_seq = sm.captures[1])
            continue
        end
        (cur_seq === nothing || isempty(mgs)) && continue
        m = match(plus_mon, strip(line))
        m === nothing && continue
        mon_mm = parse(Float64, m.captures[1]) * (m.captures[2] == "M" ? 1000.0 : 1.0)
        rest = m.captures[3]
        fr = findfirst(rest, line)
        fr === nothing && continue
        start_rest = first(fr) - 1
        for nm in eachmatch(r"\d+\.\d+", rest)
            start0 = nm.offset - 1
            center = start_rest + (start0 + start0 + ncodeunits(nm.match)) / 2.0
            best = mgs[argmin([abs(center - item[2]) for item in mgs])]
            push!(rows, (cur_seq, best[1], mon_mm, parse(Float64, nm.match)))
        end
    end
    return rows
end

function main()
    length(ARGS) == 2 || error("usage: extract_owczarzy2008_tm.jl MAIN_TXT SI_TXT")
    main_lines = readlines(ARGS[1])
    si_lines = readlines(ARGS[2])

    start = findfirst(l -> occursin("Table 1: Experimental Melting Temperatures", l), main_lines)
    start === nothing && error("Table 1 heading not found")
    table1 = Tuple{String,Vector{Float64}}[]
    for line in main_lines[(start + 1):min(start + 29, length(main_lines))]
        m = match(ROW1, strip(line))
        m === nothing && continue
        nums = parse.(Float64, [x.match for x in eachmatch(r"\d+\.\d+", m.captures[2])])
        push!(table1, (m.captures[1], nums))
    end
    length(table1) == 18 || error("Table 1: expected 18 rows, found $(length(table1))")

    s1_start = findfirst(l -> startswith(l, "Table S1."), si_lines)
    s1_start === nothing && error("Table S1 heading not found")
    s1_end = findfirst(l -> startswith(l, "Table S2."), si_lines)
    s1_end === nothing && error("Table S2 heading not found")
    table_s1 = Tuple{String,Vector{Float64}}[]
    for line in si_lines[s1_start:s1_end]
        m = match(ROW_S1, strip(line))
        m === nothing && continue
        nums = parse.(Float64, [x.match for x in eachmatch(r"\d+\.\d+", m.captures[2])])
        push!(table_s1, (m.captures[1], nums))
    end
    length(table_s1) == 74 || error("Table S1: expected 74 rows, found $(length(table_s1))")

    println("seq\tMg_mM\tNa_mM\tK_mM\tTris_mM\ttm_exp_C\ttable")
    for (seq, nums) in table1
        for (mg, tm_exp) in zip(MG_TABLE1, nums)
            @printf("%s\t%s\t0\t0\t%g\t%s\tTable1\n", seq, string(mg), tris_for_mg(mg), string(tm_exp))
        end
    end
    for (seq, nums) in table_s1
        tm_1m_na = nums[1]
        @printf("%s\t0\t1000\t0\t0\t%s\tTableS1_1MNa\n", seq, string(tm_1m_na))
        for (mg, tm_exp) in zip(MG_S1, nums[2:end])
            @printf("%s\t%s\t0\t0\t%g\t%s\tTableS1\n", seq, string(mg), tris_for_mg(mg), string(tm_exp))
        end
    end
    for (seq, mg, mon_mm, tm_exp) in parse_table4(main_lines)
        @printf("%s\t%s\t0\t%g\t0\t%s\tTable4\n", seq, string(mg), mon_mm, string(tm_exp))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
