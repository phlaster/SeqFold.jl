#!/usr/bin/env julia
# Extract NNDB Turner-2004 RNA parameter tables into a compact TSV gold file.
# Usage: julia extract_nndb_turner2004.jl RAW_DIR > .../nndb_turner2004_rna.tsv
# Source: https://rna.urmc.rochester.edu/NNDB/ ; Mathews et al. (2004), PNAS 101:7287-7292.

const FILES = Dict(
    "stack_dg" => "turner_2004_watson_crick_stack_dg.txt",
    "stack_dh" => "turner_2004_watson_crick_stack_dh.txt",
    "tmm_dg" => "turner_2004_terminal_mismatch_dg.txt",
    "tmm_dh" => "turner_2004_terminal_mismatch_dh.txt",
    "de_dg" => "turner_2004_dangle_dg.txt",
    "de_dh" => "turner_2004_dangle_dh.txt",
    "loop_dg" => "turner_2004_loop_dg.txt",
    "loop_dh" => "turner_2004_loop_dh.txt",
    "special_hp" => "turner_2004_special_hairpin.htm",
    "hairpin_mm" => "turner_2004_hairpin_mismatch.htm",
    "wc_html" => "turner_2004_watson_crick_stack.htm",
    "gu_html" => "turner_2004_gu_pair.htm",
    "multibranch_html" => "turner_2004_multi_branch.htm",
    "coax_html" => "turner_2004_coax.html",
    "bulge_html" => "turner_2004_bulge_loop.html",
    "int11_dg" => "turner_2004_int11_dg.txt",
    "int11_dh" => "turner_2004_int11_dh.txt",
    "int21_dg" => "turner_2004_int21_dg.txt",
    "int21_dh" => "turner_2004_int21_dh.txt",
    "int22_dg" => "turner_2004_int22_dg.txt",
    "int22_dh" => "turner_2004_int22_dh.txt",
    "internal_dg" => "turner_2004_internal_loop_dg.txt",
    "internal_dh" => "turner_2004_internal_loop_dh.txt",
)

const HTML_ENTITIES = Dict(
    "amp" => "&", "lt" => "<", "gt" => ">", "quot" => "\"", "apos" => "'",
    "nbsp" => " ", "plusmn" => "±", "minus" => "−", "ndash" => "–",
    "mdash" => "—", "deg" => "°",
)

function html_unescape(s::AbstractString)
    out = IOBuffer()
    pos = 1
    for m in eachmatch(r"&(?:#x([0-9A-Fa-f]+)|#([0-9]+)|([A-Za-z][A-Za-z0-9]*));", s)
        m.offset > pos && write(out, s[pos:prevind(s, m.offset)])
        if m.captures[1] !== nothing
            print(out, Char(parse(UInt32, m.captures[1]; base = 16)))
        elseif m.captures[2] !== nothing
            print(out, Char(parse(UInt32, m.captures[2])))
        else
            print(out, get(HTML_ENTITIES, m.captures[3], m.match))
        end
        pos = m.offset + ncodeunits(m.match)
    end
    pos <= lastindex(s) && write(out, s[pos:end])
    return String(take!(out))
end

clean_lines(path) = [line for line in readlines(path)
                     if !isempty(strip(line)) && !startswith(lstrip(line), "#")]

function parse_blocks_4x4(path)
    lines = clean_lines(path)
    blocks = Tuple{Vector{String},Dict{String,Vector{Union{Nothing,Float64}}}}[]
    i = 1
    while i <= length(lines)
        hdr = String[]
        while i <= length(lines) && !occursin("A\tC\tG\tU", lines[i])
            push!(hdr, strip(lines[i]))
            i += 1
        end
        i > length(lines) && break
        i += 1
        rows = Dict{String,Vector{Union{Nothing,Float64}}}()
        while i <= length(lines)
            occursin("A\tC\tG\tU", lines[i]) && break
            parts = split(lines[i])
            if length(parts) == 5
                rows[parts[1]] = [x == "." ? nothing : parse(Float64, x) for x in parts[2:end]]
                i += 1
            elseif length(parts) == 4
                rows["_"] = [x == "." ? nothing : parse(Float64, x) for x in parts]
                i += 1
            else
                break
            end
        end
        push!(blocks, (hdr, rows))
    end
    return blocks
end

function parse_pair_table(path)
    out = Dict{String,Union{Nothing,Float64}}()
    bases = collect("ACGU")
    for (hdr, rows) in parse_blocks_4x4(path)
        (length(hdr) < 2 || length(hdr[end - 1]) < 2 || length(hdr[end]) < 2) && continue
        top, bot = hdr[end - 1], hdr[end]
        for (x, vals) in rows
            x == "_" && continue
            for (yi, val) in enumerate(vals)
                out["$(top[1])$(x)/$(bot[1])$(bases[yi])"] = val
            end
        end
    end
    return out
end

function parse_dangle_table(path)
    lines = clean_lines(path)
    length(lines) % 4 == 0 || error("unexpected dangle line count in $path")
    out = Dict{String,Union{Nothing,Float64}}()
    bases = collect("ACGU")
    for bi in 0:(div(length(lines), 4) - 1)
        top = strip(lines[4bi + 1])
        bot = strip(lines[4bi + 2])
        vals = split(lines[4bi + 4])
        for (xi, x) in enumerate(bases)
            key = if length(top) == 2 && length(bot) == 1
                "$(top[1])$(x)/$(bot)."
            elseif length(top) == 1 && length(bot) == 2
                "$(top)./$(bot[1])$(x)"
            else
                error("unexpected dangle headers: $(top), $(bot)")
            end
            out[key] = vals[xi] == "." ? nothing : parse(Float64, vals[xi])
        end
    end
    return out
end

function parse_loops(path)
    out = Dict{String,Float64}()
    for line in readlines(path)
        s = strip(line)
        (isempty(s) || startswith(s, "#")) && continue
        parts = split(s)
        (length(parts) != 4 || !all(isdigit, parts[1])) && continue
        size = parse(Int, parts[1])
        for (kind, v) in zip(("INTERNAL", "BULGE", "HAIRPIN"), parts[2:end])
            v != "." && (out["$(kind):$(size)"] = parse(Float64, v))
        end
    end
    return out
end

function clean_cell(c)
    return strip(replace(html_unescape(replace(c, r"<[^>]+>" => "")), r"\s+" => " "))
end

function parse_special_hairpin(path)
    page = read(path, String)
    out = Dict{String,Tuple{Float64,Float64}}()
    for tr in eachmatch(r"<tr>(.*?)</tr>"s, page)
        cells = [m.match for m in eachmatch(r"<td[^>]*>(.*?)</td>"s, tr.captures[1])]
        length(cells) == 3 || continue
        cleaned = clean_cell.(cells)
        seq = replace(uppercase(cleaned[1]), " " => "")
        occursin(r"^[ACGU]+$", seq) || continue
        fixnum = s -> replace(replace(replace(s, '\u2212' => '-'), '\u2013' => '-'), "+" => "")
        out[seq] = (parse(Float64, fixnum(cleaned[2])), parse(Float64, fixnum(cleaned[3])))
    end
    return out
end

function emit(table, key, dg, dh, src)
    dhstr = dh === nothing ? "None" : string(dh)
    println(join(["RNA", table, key, string(dg), dhstr, src], '\t'))
end

function first_float(text)
    m = match(r"[+\-–−]?\d+\.\d+", text)
    m === nothing && return nothing
    return parse(Float64, replace(replace(replace(m.match, '–' => '-'), '−' => '-'), "+" => ""))
end

function parse_numeric_html_table(path)
    page = read(path, String)
    rows = Tuple{String,Float64,Float64}[]
    for tr in eachmatch(r"<tr>(.*?)</tr>"s, page)
        cells = [m.match for m in eachmatch(r"<td[^>]*>(.*?)</td>"s, tr.captures[1])]
        length(cells) < 3 && continue
        cleaned = clean_cell.(cells)
        dg = first_float(cleaned[2])
        dh = first_float(cleaned[3])
        (dg === nothing || dh === nothing) && continue
        push!(rows, (cleaned[1], dg, dh))
    end
    return rows
end

const COAX_KEYS = Dict(
    "Mismatch stack, backbone not continuous" => "MISMATCH_DISCONTINUOUS",
    "\"Mismatch\" is potentially a Watson-Crick pair" => "MISMATCH_WC_BONUS",
    "\"Mismatch is potentially a GU pair" => "MISMATCH_GU_BONUS",
)

function parse_bulge_special_c(path)
    page = read(path, String)
    for tr in eachmatch(r"<tr>(.*?)</tr>"s, page)
        cells = [m.match for m in eachmatch(r"<td[^>]*>(.*?)</td>"s, tr.captures[1])]
        length(cells) == 3 || continue
        cleaned = clean_cell.(cells)
        cleaned[1] == "Special C Bulge" || continue
        dg = first_float(cleaned[2])
        dh = match(r"^[+\-–−]?\d+$", cleaned[3]) !== nothing ?
            parse(Float64, replace(replace(cleaned[3], '–' => '-'), '+' => "")) :
            first_float(cleaned[3])
        (dg === nothing || dh === nothing) && error("unexpected Special C Bulge row: $(cleaned)")
        return dg, dh
    end
    error("Special C Bulge row not found")
end

const HAIRPIN_MM_KEYS = Dict(
    "UU or GA first mismatch" => "UU_GA",
    "GG first mismatch" => "GG",
    "special GU closure" => "SPECIAL_GU_CLOSURE",
    "C3 loop" => "C3_LOOP",
    "All-C loop, A" => "ALL_C_A",
    "All-C loop, B" => "ALL_C_B",
)

function parse_int11(path)
    lines = clean_lines(path)
    out = Dict{String,Float64}()
    bases = collect("ACGU")
    for i in 1:9:length(lines)
        strip(lines[i]) == "X" || error("unexpected int11 header in $path")
        top = split(lines[i + 1])
        bot = split(lines[i + 2])
        for r in 0:3
            parts = split(lines[i + 5 + r])
            x = parts[1]
            for c in 0:3
                val = parts[2 + c]
                val == "." && continue
                out["$(top[1])$(top[2])/$(bot[1])$(bot[2]):$(x)$(bases[c + 1])"] = parse(Float64, val)
            end
        end
    end
    return out
end

function parse_int21(path)
    lines = clean_lines(path)
    out = Dict{String,Float64}()
    bases = collect("ACGU")
    for i in 1:9:length(lines)
        strip(lines[i]) == "X" || error("unexpected int21 header in $path")
        top = split(lines[i + 1])
        bot = split(lines[i + 2])
        z = strip(lines[i + 3])[2]
        for r in 0:3
            parts = split(lines[i + 5 + r])
            x = parts[1]
            for c in 0:3
                val = parts[2 + c]
                val == "." && continue
                out["$(top[1])$(top[2])/$(bot[1])$(bot[2]):$(x)$(bases[c + 1])$(z)"] = parse(Float64, val)
            end
        end
    end
    return out
end

function parse_int22(path)
    lines = clean_lines(path)
    out = Dict{String,Float64}()
    for i in 1:20:length(lines)
        t = split(lines[i])
        b = split(lines[i + 1])
        c1 = [m.match for m in eachmatch(r"[ACGU]", lines[i + 2])]
        c2 = [m.match for m in eachmatch(r"[ACGU]", lines[i + 3])]
        for r in 0:15
            parts = split(lines[i + 4 + r])
            row = parts[1]
            for c in 0:15
                val = parts[2 + c]
                val == "." && continue
                out["$(t[1])$(t[4])/$(b[1])$(b[4]):$(row)/$(c1[c + 1])$(c2[c + 1])"] = parse(Float64, val)
            end
        end
    end
    return out
end

function parse_internal_params(path)
    lines = [strip(line) for line in readlines(path) if !isempty(strip(line))]
    out = Dict{String,Float64}()
    section = nothing
    for line in lines
        low = lowercase(line)
        if startswith(low, "initiation")
            section = "INIT"; continue
        elseif startswith(low, "asymmetry")
            section = "ASYM"; continue
        elseif startswith(low, "au/gu closure")
            section = "CLOSURE"; continue
        elseif startswith(low, "2x3 terminal mismatch")
            section = "MM23"; continue
        elseif startswith(low, "other terminal mismatch")
            section = "MMOTHER"; continue
        elseif startswith(low, "internal loop")
            continue
        end
        parts = split(line)
        if section == "INIT" && length(parts) == 2
            out["INIT_$(parts[1])"] = parse(Float64, parts[2])
        elseif section == "ASYM" && length(parts) == 1
            out["ASYMMETRY"] = parse(Float64, parts[1])
        elseif section == "CLOSURE" && length(parts) == 1
            out["AU_GU_CLOSURE"] = parse(Float64, parts[1])
        elseif section == "MM23" && length(parts) == 2
            mapping = Dict("YR/AG" => "YR_AG", "RY/GA" => "RY_GA",
                           "YR/GA" => "YR_GA", "GG" => "GG", "UU" => "UU")
            key = get(mapping, parts[1], nothing)
            key === nothing && error("unknown 2x3 mismatch label $(parts[1])")
            out["MM23_$(key)"] = parse(Float64, parts[2])
        elseif section == "MMOTHER" && length(parts) == 2
            out["MMOTHER_$(parts[1])"] = parse(Float64, parts[2])
        end
    end
    get!(out, "MM23_RY_AG", 0.0)
    return out
end

function main()
    length(ARGS) == 1 || error("usage: extract_nndb_turner2004.jl RAW_DIR")
    raw_dir = ARGS[1]
    files = Dict(k => joinpath(raw_dir, v) for (k, v) in FILES)

    comp = Dict('A' => 'U', 'U' => 'A', 'G' => 'C', 'C' => 'G')
    stack_dg = parse_pair_table(files["stack_dg"])
    stack_dh = parse_pair_table(files["stack_dh"])
    for (k, dg) in stack_dg
        dg === nothing && continue
        is_nn = get(comp, k[1], '\0') == k[4] && get(comp, k[2], '\0') == k[end]
        table = is_nn ? "NN" : "INTERNAL_MM"
        emit(table, k, dg, stack_dh[k], FILES["stack_dg"])
    end

    tmm_dg = parse_pair_table(files["tmm_dg"])
    tmm_dh = parse_pair_table(files["tmm_dh"])
    for (k, dg) in tmm_dg
        dg !== nothing && emit("TERMINAL_MM", k, dg, tmm_dh[k], FILES["tmm_dg"])
    end

    de_dg = parse_dangle_table(files["de_dg"])
    de_dh = parse_dangle_table(files["de_dh"])
    for (k, dg) in de_dg
        dg !== nothing && emit("DE", k, dg, de_dh[k], FILES["de_dg"])
    end

    loop_dg = parse_loops(files["loop_dg"])
    loop_dh = parse_loops(files["loop_dh"])
    for (k, dg) in loop_dg
        emit("LOOP", k, dg, get(loop_dh, k, nothing), FILES["loop_dg"])
    end

    for (seq, (dg, dh)) in parse_special_hairpin(files["special_hp"])
        emit("SPECIAL_HAIRPIN", seq, dg, dh, FILES["special_hp"])
    end

    for (label, dg, dh) in parse_numeric_html_table(files["hairpin_mm"])
        key = get(HAIRPIN_MM_KEYS, replace(label, "  " => " "), nothing)
        key !== nothing && emit("HAIRPIN_MISMATCH", key, dg, dh, FILES["hairpin_mm"])
    end

    end_penalties = Dict{String,Tuple{Float64,Float64}}()
    for (fkey, label) in [("wc_html", "Per AU end"), ("gu_html", "Per GU end")]
        for (row_label, dg, dh) in parse_numeric_html_table(files[fkey])
            row_label == label && (end_penalties[label] = (dg, dh))
        end
    end
    (length(end_penalties) == 2 && length(unique(values(end_penalties))) == 1) ||
        error("unexpected AU/GU end penalties: $(end_penalties)")
    dg, dh = first(values(end_penalties))
    emit("END_PENALTY", "AU_GU_END", dg, dh, FILES["wc_html"])

    for (label, dg, dh) in parse_numeric_html_table(files["multibranch_html"])
        label in ("a", "b", "c", "strain") &&
            emit("MULTIBRANCH", label, dg, dh, FILES["multibranch_html"])
    end

    for (label, dg, dh) in parse_numeric_html_table(files["coax_html"])
        key = get(COAX_KEYS, label, nothing)
        key !== nothing && emit("COAX", key, dg, dh, FILES["coax_html"])
    end

    dg, dh = parse_bulge_special_c(files["bulge_html"])
    emit("BULGE", "SPECIAL_C", dg, dh, FILES["bulge_html"])

    for (table, dg_key, dh_key) in [("INT11", "int11_dg", "int11_dh"),
                                    ("INT21", "int21_dg", "int21_dh"),
                                    ("INT22", "int22_dg", "int22_dh")]
        parser = table == "INT11" ? parse_int11 : table == "INT21" ? parse_int21 : parse_int22
        dg_map = parser(files[dg_key])
        dh_map = parser(files[dh_key])
        for (key, dg) in dg_map
            emit(table, key, dg, dh_map[key], FILES[dg_key])
        end
    end

    param_dg = parse_internal_params(files["internal_dg"])
    param_dh = parse_internal_params(files["internal_dh"])
    for (key, dg) in param_dg
        emit("INTERNAL_PARAM", key, dg, param_dh[key], FILES["internal_dg"])
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
