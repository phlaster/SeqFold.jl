#!/usr/bin/env julia
# Scrape the 32 DNA dangling-end parameters from Bommarito et al. (2000)
# Table 2 (Nucleic Acids Res 28:1929-1934) into a Layer-1 TSV.
#
# The table is embedded as scanned/stencil images in the PDF, so plain
# pdftotext has no numbers. This script renders page 3 at 600 dpi with
# pdftoppm, runs tesseract on the left/right table crops with two page
# segmentation modes, and normalizes OCR output. Signs are recovered from
# the OCR sign marks and the thermodynamic identity
#   dG37 = dH - 310.15*dS/1000.
#
# Requirements: pdftoppm (poppler-utils), tesseract >= 5.
# Usage:
#   julia --startup-file=no --project=. \
#       test/gold/layer1_constants/extract/extract_bommarito2000.jl \
#       docs/papers/bommarito2000.pdf \
#       > test/gold/layer1_constants/data/bommarito2000_de.tsv

const DG37_TEMP = 310.15

function run_ocr(img::AbstractString, psm::Int)::String
    return read(`tesseract $img stdout --psm $psm -l eng`, String)
end

function parse_num_token(raw::AbstractString, pos::Int)
    s = replace(raw, ',' => '.')
    s = replace(s, 'i' => '1', 'I' => '1', 'l' => '1', 'L' => '1',
                   's' => '5', 'S' => '5', 'O' => '0', 'o' => '0')
    m = match(r"^(-?)(\d+(?:\.\d+)?)$", s)
    m === nothing && return nothing
    neg = !isempty(m.captures[1])
    magstr = m.captures[2]
    mag = parse(Float64, magstr)
    if pos <= 3
        mag = occursin('.', magstr) ? mag : mag / 10.0
    else
        mag = occursin('.', magstr) ? mag : mag / 100.0
    end
    decimals = if occursin('.', magstr)
        length(split(magstr, '.')[2])
    else
        0
    end
    return (mag=mag, neg=neg, decimals=decimals)
end

function extract_tokens(rest::AbstractString)
    s = replace(rest, ',' => '.')
    s = replace(s, 'i' => '1', 'I' => '1', 'l' => '1', 'L' => '1',
                   's' => '5', 'S' => '5', 'O' => '0', 'o' => '0')
    toks = NamedTuple{(:raw, :neg),Tuple{String,Bool}}[]
    for m in eachmatch(r"(-?)(\d+(?:\.\d+)?)", s)
        push!(toks, (raw=string(m.captures[1], m.captures[2]),
                     neg=!isempty(m.captures[1])))
    end
    return toks
end

function clean_label(s::AbstractString)
    u = uppercase(s)
    letters = String([c for c in u if c in "ACGT"])
    isempty(letters) && return ""
    return length(letters) > 2 ? letters[end-1:end] : letters
end

function parse_ocr(text::AbstractString)
    lines = [strip(l) for l in split(text, '\n')]
    rows = NamedTuple[]
    i = 1
    while i <= length(lines)
        line = lines[i]
        i += 1
        isempty(line) && continue
        parts = split(line)
        top_raw = parts[1]
        occursin(r"^[A-Za-z]{1,3}$", top_raw) || continue
        rest = join(parts[2:end], ' ')
        toks = extract_tokens(rest)
        length(toks) >= 6 || continue
        # Drop stray OCR "0" tokens inserted around ± signs.
        if length(toks) > 6
            toks = filter(t -> t.raw != "0" && t.raw != "0.0", toks)
        end
        length(toks) == 6 || continue
        while i <= length(lines) && isempty(lines[i])
            i += 1
        end
        i <= length(lines) || continue
        bot_raw = split(lines[i])[1]
        i += 1
        top = clean_label(top_raw)
        bot = clean_label(bot_raw)
        key = if length(top) == 2 && length(bot) == 1
            string(top, "/.", bot)
        elseif length(top) == 1 && length(bot) == 2
            string(".", top, "/", bot)
        else
            continue
        end
        dh_t = parse_num_token(toks[1].raw, 1)
        edh_t = parse_num_token(toks[2].raw, 2)
        ds_t = parse_num_token(toks[3].raw, 3)
        eds_t = parse_num_token(toks[4].raw, 4)
        dg_t = parse_num_token(toks[5].raw, 5)
        edg_t = parse_num_token(toks[6].raw, 6)
        any(x -> x === nothing, (dh_t, edh_t, ds_t, eds_t, dg_t, edg_t)) && continue
        push!(rows, (key=key, dh=dh_t, ds=ds_t, dg=dg_t, toks=toks))
    end
    return rows
end

function choose_signs(row)
    dh0 = row.dh.mag; ds0 = row.ds.mag; dg0 = row.dg.mag
    best = nothing
    for sh in (-1, 1), ss in (-1, 1), sg in (-1, 1)
        res = abs(sg * dg0 - (sh * dh0 - DG37_TEMP * ss * ds0 / 1000.0))
        # Prefer signs explicitly shown as negative in OCR; if no explicit
        # minus, prefer positive to break the global sign symmetry.
        penalty = 0.0
        matched_neg = 0
        for (neg, sign) in ((row.toks[1].neg, sh),
                            (row.toks[3].neg, ss),
                            (row.toks[5].neg, sg))
            if neg
                if sign < 0
                    matched_neg += 1
                else
                    penalty += 1.0
                end
            elseif sign < 0
                penalty += 0.0001
            end
        end
        score = res + penalty
        if best === nothing || score < best.score
            best = (score=score, res=res, matched_neg=matched_neg,
                    dh=sh * dh0, ds=ss * ds0, dg=sg * dg0)
        end
    end
    return best
end

function main()
    length(ARGS) == 1 || error("usage: extract_bommarito2000.jl BOMMARITO_2000_PDF")
    pdf = ARGS[1]
    isfile(pdf) || error("PDF not found: $pdf")
    mktempdir() do dir
        left_prefix = joinpath(dir, "table2_left")
        right_prefix = joinpath(dir, "table2_right")
        run(`pdftoppm -f 3 -l 3 -png -r 600 -x 120 -y 120 -W 2300 -H 6200 $pdf $left_prefix`)
        run(`pdftoppm -f 3 -l 3 -png -r 600 -x 2380 -y 120 -W 2300 -H 2500 $pdf $right_prefix`)
        # pdftoppm appends -3 to the output prefix.
        left_file = joinpath(dir, "table2_left-3.png")
        right_file = joinpath(dir, "table2_right-3.png")

        candidates = Dict{String,Vector{NamedTuple}}()
        order = String[]
        for (file, side) in ((left_file, :left), (right_file, :right))
            for psm in (6, 4)
                text = run_ocr(file, psm)
                for row in parse_ocr(text)
                    if !haskey(candidates, row.key)
                        candidates[row.key] = NamedTuple[]
                        push!(order, row.key)
                    end
                    sign = choose_signs(row)
                    push!(candidates[row.key],
                          (side=side, psm=psm, res=sign.res, dh=sign.dh,
                           ds=sign.ds, dg=sign.dg,
                           matched_neg=sign.matched_neg,
                           dg_dec=row.dg.decimals, ds_dec=row.ds.decimals))
                end
            end
        end

        length(order) == 32 ||
            error("expected 32 dangling-end rows, parsed $(length(order)): $(order)")

        for key in order
            rows = candidates[key]
            valid = filter(r -> r.res <= 0.12, rows)
            isempty(valid) && error("no thermodynamically consistent OCR candidate for $key")
            # Prefer the candidate with the most matched explicit minus signs,
            # then two-decimal dG, then the lowest identity residual.  This
            # resolves ambiguous OCR where signs were dropped or a decimal was
            # merged.
            best = sort(valid; by = r -> (-r.matched_neg,
                                          r.dg_dec >= 2 ? 0 : 0.05,
                                          r.res))[1]
            dg_s = string(round(best.dg; digits=2))
            dh_s = string(round(best.dh; digits=1))
            println(join(["DNA", "DE", key, dg_s, dh_s, "Bommarito 2000 Table 2"], '\t'))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
