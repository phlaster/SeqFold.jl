#!/usr/bin/env julia
#
# Layer-1 gold check: compare SeqFold.RNA_ENERGIES against parameter values
# extracted from the NNDB Turner 2004 (Mathews et al., PNAS 2004) tables.
#
# Run with:
#   julia --project=. test/gold/check_nndb_turner2004.jl
#
# The TSV is produced by test/gold/extract_nndb_turner2004.py from the NNDB
# plain-text parameter files. NNDB publishes ΔG°37 and ΔH° to 0.1 kcal/mol;
# our tables store ΔH and ΔS (also rounded to 0.1), so ΔG°37 is compared with
# a tolerance that covers both roundings.

module GoldNNDBTurner2004

using SeqFold

const T_KELVIN = 310.15
const DG_ATOL = 0.08   # kcal/mol; 0.1 rounding in ΔG and in ΔS -> ~0.03 max
const DH_ATOL = 0.11   # kcal/mol; 0.1 rounding in both tables

dg37(dh, ds) = dh - T_KELVIN * ds / 1000.0

function get_table(emap, table::AbstractString)
    table == "NN" && return emap.NN
    table == "INTERNAL_MM" && return emap.INTERNAL_MM
    table == "TERMINAL_MM" && return emap.TERMINAL_MM
    table == "DE" && return emap.DE
    table == "SPECIAL_HAIRPIN" && return emap.SPECIAL_HAIRPIN_LOOPS
    return nothing
end

function loop_value(emap, key::AbstractString)
    kind, size_s = split(key, ':')
    size = parse(Int, size_s)
    if kind == "INTERNAL"
        return emap.INTERNAL_LOOPS[size]
    elseif kind == "BULGE"
        return emap.BULGE_LOOPS[size]
    elseif kind == "HAIRPIN"
        return emap.HAIRPIN_LOOPS[size]
    end
    error("unknown loop kind: $kind")
end

const HAIRPIN_MM_TABLE = Dict(
    "UU_GA" => SeqFold.RNA_HAIRPIN_MISMATCH_UU_GA,
    "GG" => SeqFold.RNA_HAIRPIN_MISMATCH_GG,
    "SPECIAL_GU_CLOSURE" => SeqFold.RNA_HAIRPIN_SPECIAL_GU_CLOSURE,
    "C3_LOOP" => SeqFold.RNA_HAIRPIN_C3_PENALTY,
    "ALL_C_A" => SeqFold.RNA_HAIRPIN_ALL_C_A,
    "ALL_C_B" => SeqFold.RNA_HAIRPIN_ALL_C_B,
)
const END_PENALTY_TABLE = Dict(
    "AU_GU_END" => SeqFold.RNA_HAIRPIN_AU_GU_END_PENALTY,
)

function check(; verbose::Bool = true)
    path = joinpath(@__DIR__, "..", "data", "nndb_turner2004_rna.tsv")
    emap = SeqFold.RNA_ENERGIES
    checked = 0
    skipped_special = 0
    failures = String[]
    max_dg_err = 0.0
    max_dh_err = 0.0

    for (lineno, line) in enumerate(eachline(path))
        isempty(strip(line)) && continue
        parts = split(line, '\t'; keepempty=true)
        length(parts) == 6 || error("line $lineno: expected 6 columns, got $(length(parts))")
        lang, table, key, dg_s, dh_s, _src = parts
        lang == "RNA" || continue
        dg_ref = parse(Float64, dg_s)
        dh_ref = (isempty(dh_s) || dh_s == "None") ? nothing : parse(Float64, dh_s)

        if table == "LOOP"
            dh_ours, ds_ours = loop_value(emap, key)
        elseif table == "HAIRPIN_MISMATCH"
            if !haskey(HAIRPIN_MM_TABLE, key)
                error("line $lineno: unknown HAIRPIN_MISMATCH key $key")
            end
            dh_ours, ds_ours = HAIRPIN_MM_TABLE[key]
        elseif table == "END_PENALTY"
            if !haskey(END_PENALTY_TABLE, key)
                error("line $lineno: unknown END_PENALTY key $key")
            end
            dh_ours, ds_ours = END_PENALTY_TABLE[key]
        else
            d = get_table(emap, table)
            d === nothing && error("line $lineno: unknown table $table")
            if !haskey(d, key)
                push!(failures, "line $lineno: $table missing key $key")
                continue
            end
            dh_ours, ds_ours = d[key]
        end

        dg_ours = dg37(dh_ours, ds_ours)
        dg_err = abs(dg_ours - dg_ref)
        dh_err = dh_ref === nothing ? 0.0 : abs(dh_ours - dh_ref)
        max_dg_err = max(max_dg_err, dg_err)
        max_dh_err = max(max_dh_err, dh_err)

        if dg_err > DG_ATOL
            push!(failures, "line $lineno: $table $key ΔG37 ours=$(round(dg_ours; digits=3)) ref=$dg_ref")
        end
        if dh_err > DH_ATOL
            push!(failures, "line $lineno: $table $key ΔH ours=$dh_ours ref=$dh_ref")
        end
        checked += 1
    end

    # Verify the model applies a special hairpin as total loop stability
    # (NNDB worked example: CcgagG = CCGAGG has ΔG°37 = 3.5 kcal/mol).
    special_hairpin = SeqFold._hairpin("CCGAGG", 1, 6, T_KELVIN, emap)
    if abs(special_hairpin - 3.5) > DG_ATOL
        push!(failures, "SPECIAL_HAIRPIN CCGAGG application: got $special_hairpin, expected 3.5")
    end

    if verbose
        println("NNDB Turner 2004 RNA gold check:")
        println("  checked entries: $checked")
        println("  max |ΔG37| error: $(round(max_dg_err; digits=4)) kcal/mol")
        println("  max |ΔH| error:   $(round(max_dh_err; digits=4)) kcal/mol")
        if !isempty(failures)
            for msg in first(failures, 20)
                println("  FAIL: $msg")
            end
        else
            println("  OK: all checked constants match NNDB Turner 2004 within tolerance")
        end
    end
    return (; checked, skipped_special, failures, max_dg_err, max_dh_err)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldNNDBTurner2004.check()
    isempty(result.failures) || error("NNDB gold check failed with $(length(result.failures)) failure(s)")
end
