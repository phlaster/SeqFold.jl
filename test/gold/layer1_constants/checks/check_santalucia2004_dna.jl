#!/usr/bin/env julia
#
# Layer-1 gold check: compare SeqFold.DNA_ENERGIES against tables 1-4 of
# SantaLucia & Hicks (2004), Annu. Rev. Biophys. Biomol. Struct. 33:415-440.
#
# Run with:
#   julia --project=. test/gold/check_santalucia2004_dna.jl
#
# The TSV is produced by test/gold/extract_santalucia2004.py from the
# layout text of the paper PDF (see README.md in this directory).

module GoldSantaLucia2004DNA

using SeqFold

const T_KELVIN = 310.15
# Table 2 gives ΔG°37 rounded to 0.01; SeqFold stores ΔH/ΔS rounded to 0.1,
# which propagates to ~0.03 kcal/mol in ΔG°37. Observed max deviation is
# 0.063 kcal/mol, so the tolerance is set to 0.08.
const DG_ATOL = 0.08
const DH_ATOL = 0.11

dg37(dh, ds) = dh - T_KELVIN * ds / 1000.0

function get_table(emap, table::AbstractString)
    table == "NN" && return emap.NN
    table == "INTERNAL_MM" && return emap.INTERNAL_MM
    table == "DE" && return emap.DE
    table == "DNA_TRI_TETRA" && return emap.TRI_TETRA_LOOPS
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

function check(; verbose::Bool = true)
    path = joinpath(@__DIR__, "..", "data", "santalucia2004_dna.tsv")
    emap = SeqFold.DNA_ENERGIES
    checked = 0
    failures = String[]
    max_dg_err = 0.0
    max_dh_err = 0.0
    per_table = Dict{String,Tuple{Int,Float64,Float64}}()

    for (lineno, line) in enumerate(eachline(path))
        isempty(strip(line)) && continue
        parts = split(line, '\t'; keepempty=true)
        length(parts) == 6 || error("line $lineno: expected 6 columns, got $(length(parts))")
        lang, table, key, dg_s, dh_s, _source = parts
        lang == "DNA" || continue

        dg_ref = parse(Float64, dg_s)
        dh_ref = isempty(dh_s) ? nothing : parse(Float64, dh_s)

        if table == "LOOP"
            dh_ours, ds_ours = loop_value(emap, key)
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

        n, mdg, mdh = get(per_table, table, (0, 0.0, 0.0))
        per_table[table] = (n + 1, max(mdg, dg_err), max(mdh, dh_err))

        if dg_err > DG_ATOL
            push!(failures, "line $lineno: $table $key ΔG37 ours=$(round(dg_ours; digits=3)) ref=$dg_ref")
        end
        if dh_err > DH_ATOL
            push!(failures, "line $lineno: $table $key ΔH ours=$dh_ours ref=$dh_ref")
        end
        checked += 1
    end

    supp_path = joinpath(@__DIR__, "..", "data", "santalucia2004_dna_supp.tsv")
    s2_entries = 0
    for (lineno, line) in enumerate(eachline(supp_path))
        isempty(strip(line)) && continue
        startswith(line, "lang\t") && continue
        parts = split(line, '\t'; keepempty=true)
        length(parts) == 6 || error("supp line $lineno: expected 6 columns")
        lang, table, key, dg_s, dh_s, _source = parts
        lang == "DNA" || continue
        if table == "DNA_MULTIBRANCH_S2"
            # Table S2 is extracted for reference; the current linear DNA
            # multibranch model is a fit, not a table lookup.
            s2_entries += 1
            continue
        end
        table == "DNA_TRI_TETRA" || error("supp line $lineno: unknown table $table")
        dg_ref = parse(Float64, dg_s)
        dh_ref = parse(Float64, dh_s)
        d = emap.TRI_TETRA_LOOPS
        if !haskey(d, key)
            push!(failures, "supp line $lineno: $table missing key $key")
            continue
        end
        dh_ours, ds_ours = d[key]
        dg_ours = dg37(dh_ours, ds_ours)
        dg_err = abs(dg_ours - dg_ref)
        dh_err = abs(dh_ours - dh_ref)
        max_dg_err = max(max_dg_err, dg_err)
        max_dh_err = max(max_dh_err, dh_err)
        n, mdg, mdh = get(per_table, table, (0, 0.0, 0.0))
        per_table[table] = (n + 1, max(mdg, dg_err), max(mdh, dh_err))
        if dg_err > DG_ATOL
            push!(failures, "supp line $lineno: $table $key ΔG37 ours=$(round(dg_ours; digits=3)) ref=$dg_ref")
        end
        if dh_err > DH_ATOL
            push!(failures, "supp line $lineno: $table $key ΔH ours=$dh_ours ref=$dh_ref")
        end
        checked += 1
    end

    if verbose
        println("SantaLucia & Hicks 2004 DNA gold check:")
        println("  checked entries: $checked")
        println("  Table S2 multibranch rows extracted (not table-checked): $s2_entries")
        for table in sort(collect(keys(per_table)))
            n, mdg, mdh = per_table[table]
            println("  $table: n=$n, max |ΔG37|=$(round(mdg; digits=4)), max |ΔH|=$(round(mdh; digits=4))")
        end
        println("  max |ΔG37| error: $(round(max_dg_err; digits=4)) kcal/mol")
        println("  max |ΔH| error:   $(round(max_dh_err; digits=4)) kcal/mol")
        if !isempty(failures)
            for msg in first(failures, 20)
                println("  FAIL: $msg")
            end
        else
            println("  OK: all checked DNA constants match SantaLucia & Hicks 2004 within tolerance")
        end
    end
    return (; checked, failures, max_dg_err, max_dh_err)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldSantaLucia2004DNA.check()
    isempty(result.failures) || error("SantaLucia & Hicks 2004 gold check failed with $(length(result.failures)) failure(s)")
end
