module GoldVallone1999DNAHairpinData

const TSV = joinpath(@__DIR__, "..", "data", "vallone1999_dna_hairpins.tsv")
const EXPECTED_HEADER = [
    "hairpin_id", "nucleation_stack", "closing_base_pair", "loop_sequence_5to3",
    "loop_class", "loop_length_nt", "stem_length_bp", "sequence_5to3",
    "sequence_split", "Tm_optical_C", "Tm_optical_uncertainty_C",
    "Tm_DSC_C", "Tm_DSC_uncertainty_C", "deltaH_vH_kcal_mol",
    "deltaH_vH_uncertainty_pct", "deltaS_vH_cal_mol_K",
    "deltaS_vH_uncertainty_pct", "deltaG_vH_293K_kcal_mol",
    "deltaG_vH_uncertainty_kcal_mol", "deltaH_cal_kcal_mol",
    "deltaH_cal_uncertainty_pct", "deltaS_cal_cal_mol_K",
    "deltaS_cal_uncertainty_pct", "deltaG_cal_293K_kcal_mol",
    "deltaG_cal_uncertainty_kcal_mol", "delta_dH_vH_minus_cal_kcal_mol",
    "delta_dS_vH_minus_cal_cal_mol_K", "delta_dG_vH_minus_cal_kcal_mol",
    "dH_disagreement_percent", "non_two_state_flag",
    "gross_non_two_state_flag", "Na_mM", "NaCl_mM", "sodium_phosphate_mM",
    "EDTA_mM", "pH", "buffer", "optical_method", "calorimetry_method", "doi",
    "source_tables",
]
const EXPECTED_IDS = Set([
    "$(stack)-$(loop)" for stack in ("AA", "AT", "AG", "AC") for
    loop in ("A4", "G4", "C4", "T4", "TA2T", "TG2T", "TC2T")
])
const GROSS = Set([
    "AA-A4", "AG-A4", "AG-G4", "AC-G4", "AC-C4", "AC-T4",
])
const LOOP_SEQ = Dict(
    "A4" => "AAAA", "G4" => "GGGG", "C4" => "CCCC", "T4" => "TTTT",
    "TA2T" => "TAAT", "TG2T" => "TGGT", "TC2T" => "TCCT",
)

@inline function _comp(c::Char)::Char
    c == 'A' && return 'T'
    c == 'C' && return 'G'
    c == 'G' && return 'C'
    c == 'T' && return 'A'
    error("bad base $c")
end

function read_tsv(path::AbstractString)
    lines = filter(l -> !isempty(strip(l)), readlines(path))
    header = String.(split(lines[1], '\t'; keepempty = true))
    rows = Vector{Dict{String,String}}()
    for (lineno, line) in enumerate(lines[2:end])
        parts = String.(split(line, '\t'; keepempty = true))
        length(parts) == length(header) ||
            error("$(basename(path)) line $(lineno + 1): expected $(length(header)) columns, got $(length(parts))")
        push!(rows, Dict(zip(header, parts)))
    end
    return header, rows
end

function check(; verbose::Bool = true)
    failures = String[]
    function expect(cond, msg)
        cond || push!(failures, msg)
    end
    header, rows = read_tsv(TSV)
    expect(header == EXPECTED_HEADER, "header mismatch: $header")
    expect(length(rows) == 28, "expected 28 rows, got $(length(rows))")
    ids = Set(r["hairpin_id"] for r in rows)
    expect(ids == EXPECTED_IDS, "hairpin ids mismatch: $(setdiff(ids, EXPECTED_IDS)) / $(setdiff(EXPECTED_IDS, ids))")

    non_two = 0
    gross_count = 0
    for r in rows
        id = r["hairpin_id"]
        seq = r["sequence_5to3"]
        loop_seq = r["loop_sequence_5to3"]
        expect(length(seq) == 16, "$id sequence length != 16")
        expect(length(loop_seq) == 4, "$id loop length != 4")
        expect(seq[7:10] == loop_seq, "$id loop is not at positions 7:10")
        # Stem: positions 1:6 must be reverse complements of positions 11:16.
        stem = seq[1:6]
        expect(String([_comp(c) for c in reverse(seq[11:16])]) == stem, "$id stem halves are not reverse complements")
        loop_key = split(id, '-')[2]
        expect(loop_seq == get(LOOP_SEQ, loop_key, ""), "$id loop sequence mismatch")
        expect(r["loop_class"] == (all(==(loop_seq[1]), loop_seq) ? "homogeneous" : "heterogeneous"),
               "$id loop_class mismatch")
        expect(r["closing_base_pair"] == "$(seq[6])/$(seq[11])", "$id closing pair mismatch")
        expect(r["loop_length_nt"] == "4" && r["stem_length_bp"] == "6", "$id geometry mismatch")
        expect(r["sequence_split"] in ("train", "val", "test"), "$id invalid split")
        expect(r["Na_mM"] == "115" && r["NaCl_mM"] == "100" &&
               r["sodium_phosphate_mM"] == "10" && r["EDTA_mM"] == "1" &&
               r["pH"] == "7.5", "$id conditions mismatch")
        expect(r["doi"] == "10.1002/(SICI)1097-0282(19991005)50:4<425::AID-BIP8>3.0.CO;2-B", "$id DOI mismatch")
        expect(r["source_tables"] == "Tables II-IV", "$id source tables mismatch")

        tm_opt = parse(Float64, r["Tm_optical_C"])
        tm_dsc = parse(Float64, r["Tm_DSC_C"])
        dhv = parse(Float64, r["deltaH_vH_kcal_mol"])
        dsv = parse(Float64, r["deltaS_vH_cal_mol_K"])
        dgv = parse(Float64, r["deltaG_vH_293K_kcal_mol"])
        dhc = parse(Float64, r["deltaH_cal_kcal_mol"])
        dsc = parse(Float64, r["deltaS_cal_cal_mol_K"])
        dgc = parse(Float64, r["deltaG_cal_293K_kcal_mol"])
        expect(32.0 <= tm_opt <= 61.0 && 35.0 <= tm_dsc <= 60.0, "$id Tm out of source range")
        expect(dhv < 0 && dsv < 0 && dgv < 0 && dhc < 0 && dsc < 0 && dgc < 0, "$id expected negative folding thermodynamics")
        expect(abs((dhv - 293.15 * dsv / 1000.0) - dgv) <= 0.11, "$id vH ΔG consistency failed")
        expect(abs((dhc - 293.15 * dsc / 1000.0) - dgc) <= 0.11, "$id cal ΔG consistency failed")
        ddH = parse(Float64, r["delta_dH_vH_minus_cal_kcal_mol"])
        pct = parse(Float64, r["dH_disagreement_percent"])
        expect(abs((dhv - dhc) - ddH) <= 0.11, "$id ΔΔH mismatch")
        expected_pct = 100.0 * abs(dhv - dhc) / max(abs(dhv), abs(dhc))
        expect(abs(pct - expected_pct) <= 0.15, "$id disagreement pct mismatch")
        expect(r["non_two_state_flag"] == (pct > 9.0 ? "yes" : "no"), "$id non_two_state flag inconsistent")
        expect(r["gross_non_two_state_flag"] == (id in GROSS ? "yes" : "no"), "$id gross flag inconsistent")
        pct > 9.0 && (non_two += 1)
        id in GROSS && (gross_count += 1)
    end
    expect(gross_count == 6, "expected 6 gross non-two-state hairpins, got $gross_count")
    expect(non_two >= 10, "expected at least 10 non-two-state hairpins by >9% criterion, got $non_two")

    if verbose
        println("Vallone 1999 DNA hairpin data check: rows=$(length(rows)), non_two_by_9pct=$non_two, gross=$gross_count")
    end
    return (; n = length(rows), non_two, gross_count, failures)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldVallone1999DNAHairpinData.check()
    isempty(result.failures) || error("Vallone 1999 data check failed: $(join(result.failures, "; "))")
end
