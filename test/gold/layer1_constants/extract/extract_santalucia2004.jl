#!/usr/bin/env julia
# Extract DNA parameter tables from SantaLucia & Hicks (2004) into TSV.
# Usage: julia extract_santalucia2004.jl LAYOUT_TXT > .../santalucia2004_dna.tsv
# Source PDF converted with: pdftotext -layout SantaLucia-DNA-annurev.biophys2004.pdf layout.txt

const MINUS = '\u2212'

to_float(token) = parse(Float64, replace(replace(token, MINUS => '-'), "+" => ""))

function find_line(lines, predicate, start = 1)
    for i in start:length(lines)
        predicate(lines[i]) && return i
    end
    return nothing
end

function putrow!(rows, order, key, value)
    haskey(rows, key) || push!(order, key)
    rows[key] = value
end

function parse_table1(lines)
    start = find_line(lines, s -> occursin("TABLE 1", s) && occursin("Nearest-neighbor", s))
    fin = find_line(lines, s -> occursin("The slash indicates", s), start)
    rows = Dict{String,NTuple{3,Float64}}()
    order = String[]
    for line in lines[start:fin]
        s = strip(line)
        m = match(r"^([ACGT]{2}/[ACGT]{2})\s+([+\-−]?[\d.]+)\s+([+\-−]?[\d.]+)\s+([+\-−]?[\d.]+)", s)
        if m !== nothing
            putrow!(rows, order, m.captures[1],
                    (to_float(m.captures[2]), to_float(m.captures[3]), to_float(m.captures[4])))
        elseif startswith(s, "Initiation")
            parts = split(s)
            putrow!(rows, order, "init", (to_float(parts[2]), to_float(parts[3]), to_float(parts[4])))
        elseif startswith(s, "Terminal AT penalty")
            parts = split(s)
            putrow!(rows, order, "init_A/T", (to_float(parts[4]), to_float(parts[5]), to_float(parts[6])))
        elseif startswith(s, "Symmetry correction")
            parts = split(s)
            putrow!(rows, order, "sym", (to_float(parts[3]), to_float(parts[4]), to_float(parts[5])))
        end
    end
    return [(k => rows[k]) for k in order]
end

function parse_table2(lines)
    start = find_line(lines, s -> occursin("TABLE 2", s) && occursin("Nearest-neighbor", s))
    fin = find_line(lines, s -> startswith(strip(s), "WC indicates"), start)
    rows = Dict{String,Float64}()
    order = String[]
    block_top = nothing
    block_bottom = nothing
    pending = Tuple{Int,String}[]
    is_val_token = t -> t == "WC" || occursin(r"^[+\-−]?[\d.]+$", t)
    for line in lines[start:fin]
        s = strip(line)
        (isempty(s) || occursin("Annu. Rev.", s) || occursin("by UNIVERSITY", s)) && continue
        # A numeric value split onto its own line by a PDF page break.
        if block_top !== nothing && occursin(r"^[+\-−]?\d+\.\d+$", s)
            mm = match(r"\S+", line)
            mm !== nothing && push!(pending, (mm.offset, s))
            continue
        end
        m = match(r"^([ACGT])X/([ACGT])Y\s+([ACGT])\s+(.+)$", s)
        local x, tokens
        if m !== nothing
            block_top, block_bottom = m.captures[1], m.captures[2]
            x = m.captures[3]
            tokens = split(m.captures[4])
        else
            m3 = match(r"^([ACGT])\s+(.+)$", s)
            (m3 === nothing || block_top === nothing) && continue
            x = m3.captures[1]
            toks = [(mm.offset, mm.match) for mm in eachmatch(r"\S+", line)]
            length(toks) >= 2 || continue
            entries = toks[2:end]
            all(e -> is_val_token(e[2]), entries) || continue
            if length(entries) < 4 && !isempty(pending)
                append!(entries, pending)
                sort!(entries, by = e -> e[1])
                empty!(pending)
            end
            length(entries) == 4 || continue
            tokens = [e[2] for e in entries]
        end
        length(tokens) == 4 || continue
        for (y, cell) in zip("ACGT", tokens)
            cell == "WC" && continue
            key = "$(block_top)$(x)/$(block_bottom)$(y)"
            putrow!(rows, order, key, to_float(cell))
        end
    end
    return [(k => rows[k]) for k in order]
end

function parse_table3(lines)
    start = find_line(lines, s -> occursin("TABLE 3", s) && occursin("Nearest-neighbor", s))
    fin = find_line(lines, s -> occursin("The slash indicates", s), start)
    rows = Dict{String,Tuple{Float64,Float64}}()
    order = String[]
    for line in lines[start:fin]
        s = strip(line)
        (isempty(s) || occursin("Annu. Rev.", s) || occursin("by UNIVERSITY", s) || occursin("TABLE 3", s)) && continue
        m = match(r"^([ACGTX]{2,4}/[ACGT])\s+(.+)$", s)
        m === nothing && continue
        label = m.captures[1]
        tokens = split(m.captures[2])
        length(tokens) == 8 || continue
        for (xi, x) in enumerate("ACGT")
            dh = to_float(tokens[2xi - 1])
            dg = to_float(tokens[2xi])
            if startswith(label, "X")
                paired = label[2]
                bottom = label[4]
                key = "$(x)$(paired)/.$(bottom)"
            else
                paired = label[1]
                bottom = label[4]
                key = ".$(bottom)/$(x)$(paired)"
            end
            putrow!(rows, order, key, (dh, dg))
        end
    end
    return [(k => rows[k]) for k in order]
end

function parse_table4(lines)
    start = find_line(lines, s -> occursin("TABLE 4", s) && occursin("1G", s))
    fin = find_line(lines, s -> startswith(strip(s), "A dash indicates"), start)
    rows = Dict{String,Float64}()
    order = String[]
    for line in lines[start:fin]
        s = strip(line)
        (isempty(s) || occursin("Annu. Rev.", s) || occursin("by UNIVERSITY", s) ||
         startswith(s, "Loop size") || startswith(s, "TABLE 4")) && continue
        parts = split(s)
        (isempty(parts) || !all(isdigit, parts[1])) && continue
        size = parse(Int, parts[1])
        values = parts[2:min(4, length(parts))]
        length(values) == 3 || continue
        for (kind, token) in zip(("INTERNAL", "BULGE", "HAIRPIN"), values)
            token in ("\u2014", "-", "(f)") && continue
            putrow!(rows, order, "$(kind):$(size)", to_float(token))
        end
    end
    return [(k => rows[k]) for k in order]
end

function main()
    length(ARGS) == 1 || error("usage: extract_santalucia2004.jl LAYOUT_TXT")
    lines = readlines(ARGS[1])
    for (key, (dh, _ds, dg)) in parse_table1(lines)
        println(join(["DNA", "NN", key, string(dg), string(dh), "Table 1 p.420"], '\t'))
    end
    for (key, dg) in parse_table2(lines)
        println(join(["DNA", "INTERNAL_MM", key, string(dg), "", "Table 2 p.424"], '\t'))
    end
    for (key, (dh, dg)) in parse_table3(lines)
        println(join(["DNA", "DE", key, string(dg), string(dh), "Table 3 p.426"], '\t'))
    end
    for (key, dg) in parse_table4(lines)
        println(join(["DNA", "LOOP", key, string(dg), "0.0", "Table 4 p.427"], '\t'))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
