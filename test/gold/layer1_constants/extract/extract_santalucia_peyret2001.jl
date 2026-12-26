#!/usr/bin/env julia
# Extract DNA terminal-mismatch parameters from patent WO2001094611A2.
# Usage: julia extract_santalucia_peyret2001.jl PATENT_HTML > .../santalucia_peyret2001_dna_terminal_mm.tsv
#
# The TSV preserves the literal published Table 2/3 values. A documented
# correction is applied separately by the gold check via
# santalucia_peyret2001_dna_terminal_mm_corrections.tsv (GG/CG ΔH).

const PATENT_KEYS = [
    # Table 2: like-with-like terminal mismatches
    "AA/TA", "TA/AA", "CA/GA", "GA/CA",
    "AC/TC", "TC/AC", "CC/GC", "GC/CC",
    "AG/TG", "TG/AG", "CG/GG", "GG/CG",
    "AT/TT", "TT/AT", "CT/GT", "GT/CT",
    # Table 3: mixed-base terminal mismatches
    "AA/TC", "AC/TA", "CA/GC", "CC/GA",
    "GA/CC", "GC/CA", "TA/AC", "TC/AA",
    "AC/TT", "AT/TC", "CC/GT", "CT/GC",
    "GC/CT", "GT/CC", "TC/AT", "TT/AC",
    "AA/TG", "AG/TA", "CA/GG", "CG/GA",
    "GA/CG", "GG/CA", "TA/AG", "TG/AA",
    "AG/TT", "AT/TG", "CG/GT", "CT/GG",
    "GG/CT", "GT/CG", "TG/AT", "TT/AG",
]

const NUMBER_ROW = r"([+-]?\d+\.\d+)\s*±\s*[\d.]+\s+([+-]?\d+\.\d+)\s*±\s*[\d.]+\s+([+-]?\d+\.\d+)\s*±\s*[\d.]+"

const HTML_ENTITIES = Dict(
    "amp" => "&", "lt" => "<", "gt" => ">", "quot" => "\"", "apos" => "'",
    "nbsp" => " ", "plusmn" => "±", "minus" => "−", "ndash" => "–",
    "mdash" => "—", "deg" => "°",
)

function html_unescape(s::AbstractString)
    out = IOBuffer()
    pos = 1
    for m in eachmatch(r"&(?:#x([0-9A-Fa-f]+)|#([0-9]+)|([A-Za-z][A-Za-z0-9]*));", s)
        if m.offset > pos
            write(out, s[pos:prevind(s, m.offset)])
        end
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

function main()
    length(ARGS) == 1 || error("usage: extract_santalucia_peyret2001.jl PATENT_HTML")
    page = read(ARGS[1], String)
    paragraphs = [m.match for m in eachmatch(r"<div class=\"description-paragraph\"[^>]*>(.*?)</div>"s, page)]
    lines = [
        strip(replace(html_unescape(replace(p, r"<[^>]+>" => "")), r"\s+" => " "))
        for p in paragraphs
    ]

    start = findfirst(l -> startswith(l, "Table 2: Nearest-neighbor thermodynamic paramters"), lines)
    start === nothing && error("Table 2 heading not found")
    fin = findfirst(l -> startswith(l, "Table SI:"), lines)
    fin === nothing && error("Table SI heading not found")

    records = Tuple{Float64,Float64,Float64}[]
    for line in lines[start:fin]
        for m in eachmatch(NUMBER_ROW, line)
            push!(records, (parse(Float64, m.captures[1]), parse(Float64, m.captures[2]),
                            parse(Float64, m.captures[3])))
        end
    end
    length(records) == length(PATENT_KEYS) ||
        error("expected $(length(PATENT_KEYS)) rows, parsed $(length(records))")

    for (index, ((dh, _ds, dg), key)) in enumerate(zip(records, PATENT_KEYS))
        table = index <= 16 ? "Table 2" : "Table 3"
        println(join(["DNA", "TERMINAL_MM", key, string(dg), string(dh), "WO2001094611A2 $table"], '\t'))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
