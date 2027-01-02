#!/usr/bin/env julia
# Extract measured DNA mismatch-duplex Tm values from Oliveira et al. (2020),
# ESI Table S1 (Chemical Science 11:8273-8287, DOI 10.1039/D0SC01700K).
#
# Usage:
#   julia --startup-file=no --project=. test/gold/layer5_mismatch_tm/extract/extract_oliveira2020_tm.jl \
#       docs/papers/text/oliveira2020_si.txt \
#       > test/gold/layer5_mismatch_tm/data/oliveira2020_mismatch_tm.tsv
#
# Source PDF converted with:
#   pdftotext -layout docs/papers/oliveira2020_si.pdf docs/papers/text/oliveira2020_si.txt

const TOP_FLANK_5P = "CGACGTGC"
const TOP_FLANK_3P = "ATGTGCTG"
const BOTTOM_FLANK_3P = "GCTGCACG"
const BOTTOM_FLANK_5P = "TACACGAC"

const ROW_PATTERN = r"(?<![0-9])(\d{1,4})\s+([ACGT]{3})/([ACGT]{3})\s+([0-9]+(?:\.[0-9]+)?)\s+([0-9]+(?:\.[0-9]+)?)\s+([0-9]+(?:\.[0-9]+)?)"

@inline function _comp_char(c::Char)::Char
    c == 'A' && return 'T'
    c == 'C' && return 'G'
    c == 'G' && return 'C'
    c == 'T' && return 'A'
    error("unexpected base '$c'")
end

function _fnv1a64(text::String)::UInt64
    h = UInt64(0xcbf29ce484222325)
    for b in codeunits(text)
        h = xor(h, UInt64(b))
        h *= UInt64(0x100000001b3)
    end
    return h
end

function _sequence_split(top::String, bottom::String)::String
    pct = Int(_fnv1a64(top * "|" * bottom) % UInt64(100))
    pct < 70 && return "train"
    pct < 85 && return "val"
    return "test"
end

function main()
    length(ARGS) == 1 || error("usage: extract_oliveira2020_tm.jl SI_TXT")
    text = read(ARGS[1], String)

    rows = Dict{Int,Tuple{String,String,String,String,String}}()
    for m in eachmatch(ROW_PATTERN, text)
        rank = parse(Int, m.captures[1])
        top = String(m.captures[2])
        bottom = String(m.captures[3])
        ti = String(m.captures[4])
        ti0 = String(m.captures[5])
        tau = String(m.captures[6])
        haskey(rows, rank) && error("duplicate source rank $rank")
        rows[rank] = (top, bottom, ti, ti0, tau)
    end
    length(rows) == 4096 ||
        error("expected 4096 ESI Table S1 rows, found $(length(rows))")
    sort!(collect(keys(rows))) == collect(1:4096) ||
        error("source ranks are not exactly 1:4096")
    sort!(collect(keys(rows))) == collect(1:4096)

    header = [
        "source_rank_1based",
        "center_trimer",
        "top_trimer",
        "bottom_trimer",
        "sequence_top_5to3",
        "sequence_bottom_aligned",
        "mismatch_class",
        "sequence_split",
        "mismatch_count",
        "mismatch_positions_central_1based",
        "mismatch_positions_duplex_1based",
        "mismatch_pairs",
        "Tm_measured_C",
        "Tm_uncertainty_C",
        "Ti0_published_predicted_C",
        "tau_published",
        "Tm_raw_or_derived",
        "NaCl_mM",
        "sodium_phosphate_mM",
        "pH",
        "total_strand_conc_uM",
        "labels",
        "buffer",
        "method",
        "doi",
        "source_table",
    ]
    println(join(header, '\t'))

    for rank in 1:4096
        top, bottom, ti, ti0, tau = rows[rank]
        mismatch_positions = String[]
        mismatch_duplex_positions = String[]
        mismatch_pairs = String[]
        for k in 1:3
            if bottom[k] != _comp_char(top[k])
                push!(mismatch_positions, string(k))
                push!(mismatch_duplex_positions, string(k + 8))
                push!(mismatch_pairs, "$k:$(top[k])/$(bottom[k])")
            end
        end
        n_mismatch = length(mismatch_positions)
        class = n_mismatch == 0 ? "canonical" :
                n_mismatch == 1 ? "single" :
                n_mismatch == 2 ? "double" : "triple"
        top_seq = TOP_FLANK_5P * top * TOP_FLANK_3P
        bottom_seq = BOTTOM_FLANK_3P * bottom * BOTTOM_FLANK_5P
        fields = [
            string(rank),
            "$(top)/$(bottom)",
            top,
            bottom,
            top_seq,
            bottom_seq,
            class,
            _sequence_split(top_seq, bottom_seq),
            string(n_mismatch),
            join(mismatch_positions, ';'),
            join(mismatch_duplex_positions, ';'),
            join(mismatch_pairs, ';'),
            ti,
            "",
            ti0,
            tau,
            "measured",
            "50",
            "10",
            "7.4",
            "1.0",
            "5'-fluorescein/3'-dabcyl",
            "50 mM NaCl + 10 mM sodium phosphate, pH 7.4",
            "Roche LightCycler UV melt, derivative maximum",
            "10.1039/D0SC01700K",
            "ESI Table S1",
        ]
        println(join(fields, '\t'))
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
