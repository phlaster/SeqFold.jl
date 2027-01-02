#!/usr/bin/env julia
# Extract DNA hairpin thermodynamics from Vallone et al. (1999),
# Biopolymers 50:425-442, DOI 10.1002/(SICI)1097-0282(19991005)50:4<425::AID-BIP8>3.0.CO;2-B.
#
# Usage:
#   julia --startup-file=no --project=. test/gold/layer6_dna_hairpin/extract/extract_vallone1999.jl \
#       docs/papers/text/vallone1999.txt \
#       > test/gold/layer6_dna_hairpin/data/vallone1999_dna_hairpins.tsv
#
# Source PDF converted with:
#   pdftotext -layout docs/papers/vallone1999.pdf docs/papers/text/vallone1999.txt
#
# Note: the pdftotext layout renders the minus sign in Tables III/IV as a leading
# '2' (e.g. "238.1" = -38.1 kcal/mol, "2124.7" = -124.7 cal/mol/K). This script
# applies that documented OCR decoding only for the negative-valued thermo tables.

const STACKS = ["AA/TT", "AT", "AG/CT", "AC/GT"]
const LOOPS = ["A4", "G4", "C4", "T4", "TA2T", "TG2T", "TC2T"]
const STACK_SHORT = Dict("AA/TT" => "AA", "AT" => "AT", "AG/CT" => "AG", "AC/GT" => "AC")
const STACK_X = Dict("AA" => 'A', "AT" => 'T', "AG" => 'G', "AC" => 'C')
const GROSS_NON_TWO_STATE = Set([
    "AA-A4", "AG-A4", "AG-G4", "AC-G4", "AC-C4", "AC-T4",
])

@inline function _comp_base(c::Char)::Char
    c == 'A' && return 'T'
    c == 'C' && return 'G'
    c == 'G' && return 'C'
    c == 'T' && return 'A'
    error("unexpected base $c")
end

function _fnv1a64(text::String)::UInt64
    h = UInt64(0xcbf29ce484222325)
    for b in codeunits(text)
        h = xor(h, UInt64(b))
        h *= UInt64(0x100000001b3)
    end
    return h
end

function _sequence_split(seq::String)::String
    pct = Int(_fnv1a64(seq) % UInt64(100))
    pct < 70 && return "train"
    pct < 85 && return "val"
    return "test"
end

function _hairpin_sequence(stack::String, loop::String)
    short = STACK_SHORT[stack]
    x = STACK_X[short]
    stem = "GGATA" * string(x)
    flank3 = reverse([_comp_base(c) for c in stem])
    seq = stem * loop * String(flank3)
    length(seq) == 16 || error("expected 16-nt hairpin for $short-$loop, got $seq")
    return seq
end

function _parse_row(line::AbstractString)
    m = match(r"^\s*(AA/TT|AT|AG/CT|AC/GT)\s+(.+?)\s*$", line)
    m === nothing && return nothing
    tokens = [x.match for x in eachmatch(r"\d+(?:\.\d+)?", m.captures[2])]
    length(tokens) == 7 || return nothing
    return (String(m.captures[1]), tokens)
end

function _decode_negative_tokens(tokens::Vector{String})
    vals = Float64[]
    for tok in tokens
        # Tables III/IV are negative-valued; OCR renders the minus glyph as '2'.
        startswith(tok, "2") || error("expected leading OCR minus '2' in negative thermo value, got $tok")
        push!(vals, -parse(Float64, tok[2:end]))
    end
    return vals
end

function _parse_grid(rows::Vector{Tuple{String,Vector{String}}}, negative::Bool)
    length(rows) == 12 || error("expected 12 rows (3 panels x 4 stacks), got $(length(rows))")
    parsed = [(stack, negative ? _decode_negative_tokens(tokens) : parse.(Float64, tokens))
              for (stack, tokens) in rows]
    panels = [parsed[(4p + 1):(4p + 4)] for p in 0:2]
    for (p, panel) in enumerate(panels)
        [row[1] for row in panel] == STACKS ||
            error("panel $p stack labels are $( [row[1] for row in panel] )")
        all(length(row[2]) == 7 for row in panel) || error("panel $p does not have 7 loops")
    end
    return panels
end

function _rows_between(lines::Vector{String}, start_marker::String, end_marker::String)
    i = findfirst(l -> startswith(strip(l), start_marker), lines)
    i === nothing && error("missing $start_marker")
    j = findnext(l -> startswith(strip(l), end_marker), lines, i + 1)
    j === nothing && error("missing $end_marker")
    rows = Tuple{String,Vector{String}}[]
    for line in lines[i:j]
        r = _parse_row(line)
        r === nothing || push!(rows, r)
    end
    return rows
end

function main()
    length(ARGS) == 1 || error("usage: extract_vallone1999.jl VALLONE_TXT")
    lines = readlines(ARGS[1])

    table2 = _parse_grid(_rows_between(lines, "Table II", "Table III"), false)
    table3 = _parse_grid(_rows_between(lines, "Table III", "Table IV"), true)
    table4 = _parse_grid(_rows_between(lines, "Table IV", "Table V"), true)
    tm_optical = table2[1]
    tm_dsc = table2[2]
    dh_vh = table3[1]
    ds_vh = table3[2]
    dg_vh = table3[3]
    dh_cal = table4[1]
    ds_cal = table4[2]
    dg_cal = table4[3]

    header = [
        "hairpin_id",
        "nucleation_stack",
        "closing_base_pair",
        "loop_sequence_5to3",
        "loop_class",
        "loop_length_nt",
        "stem_length_bp",
        "sequence_5to3",
        "sequence_split",
        "Tm_optical_C",
        "Tm_optical_uncertainty_C",
        "Tm_DSC_C",
        "Tm_DSC_uncertainty_C",
        "deltaH_vH_kcal_mol",
        "deltaH_vH_uncertainty_pct",
        "deltaS_vH_cal_mol_K",
        "deltaS_vH_uncertainty_pct",
        "deltaG_vH_293K_kcal_mol",
        "deltaG_vH_uncertainty_kcal_mol",
        "deltaH_cal_kcal_mol",
        "deltaH_cal_uncertainty_pct",
        "deltaS_cal_cal_mol_K",
        "deltaS_cal_uncertainty_pct",
        "deltaG_cal_293K_kcal_mol",
        "deltaG_cal_uncertainty_kcal_mol",
        "delta_dH_vH_minus_cal_kcal_mol",
        "delta_dS_vH_minus_cal_cal_mol_K",
        "delta_dG_vH_minus_cal_kcal_mol",
        "dH_disagreement_percent",
        "non_two_state_flag",
        "gross_non_two_state_flag",
        "Na_mM",
        "NaCl_mM",
        "sodium_phosphate_mM",
        "EDTA_mM",
        "pH",
        "buffer",
        "optical_method",
        "calorimetry_method",
        "doi",
        "source_tables",
    ]
    println(join(header, '\t'))

    n_non_two_state = 0
    n_gross = 0
    for si in 1:4
        stack, _ = tm_optical[si]
        short = STACK_SHORT[stack]
        for li in 1:7
            loop = LOOPS[li]
            hairpin_id = "$(short)-$(loop)"
            loop_seq = loop == "A4" ? "AAAA" :
                       loop == "G4" ? "GGGG" :
                       loop == "C4" ? "CCCC" :
                       loop == "T4" ? "TTTT" :
                       loop == "TA2T" ? "TAAT" :
                       loop == "TG2T" ? "TGGT" :
                       loop == "TC2T" ? "TCCT" : error("unknown loop $loop")
            seq = _hairpin_sequence(stack, loop_seq)
            x = STACK_X[short]
            closing = string(x, "/", _comp_base(x))
            loop_class = all(==(loop_seq[1]), loop_seq) ? "homogeneous" : "heterogeneous"

            dhv = dh_vh[si][2][li]
            dhc = dh_cal[si][2][li]
            dsv = ds_vh[si][2][li]
            dsc = ds_cal[si][2][li]
            dgv = dg_vh[si][2][li]
            dgc = dg_cal[si][2][li]
            ddH = dhv - dhc
            ddS = dsv - dsc
            ddG = dgv - dgc
            disagreement_pct = 100.0 * abs(ddH) / max(abs(dhv), abs(dhc))
            non_two_state = disagreement_pct > 9.0
            gross = hairpin_id in GROSS_NON_TWO_STATE
            non_two_state && (n_non_two_state += 1)
            gross && (n_gross += 1)

            fields = [
                hairpin_id,
                stack,
                closing,
                loop_seq,
                loop_class,
                "4",
                "6",
                seq,
                _sequence_split(seq),
                string(tm_optical[si][2][li]),
                "0.3",
                string(tm_dsc[si][2][li]),
                "0.2",
                string(dhv),
                "5",
                string(dsv),
                "5",
                string(dgv),
                "0.2",
                string(dhc),
                "4",
                string(dsc),
                "4",
                string(dgc),
                "0.2",
                string(round(ddH; digits = 1)),
                string(round(ddS; digits = 1)),
                string(round(ddG; digits = 1)),
                string(round(disagreement_pct; digits = 1)),
                non_two_state ? "yes" : "no",
                gross ? "yes" : "no",
                "115",
                "100",
                "10",
                "1",
                "7.5",
                "100 mM NaCl + 10 mM sodium phosphate + 1 mM EDTA, pH 7.5 (115 mM Na+)",
                "UV absorbance at 268 nm",
                "DSC (model-independent)",
                "10.1002/(SICI)1097-0282(19991005)50:4<425::AID-BIP8>3.0.CO;2-B",
                "Tables II-IV",
            ]
            println(join(fields, '\t'))
        end
    end
    n_non_two_state >= 6 && n_gross == 6 ||
        error("unexpected non-two-state counts: computed=$n_non_two_state gross=$n_gross")
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
