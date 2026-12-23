#!/usr/bin/env julia
#
# Layer-1 gold check: compare SeqFold.DNA_TERMINAL_MM against the terminal
# mismatch tables 2-3 of patent WO2001094611A2 (SantaLucia & Peyret 2001).
#
# Run with:
#   julia --project=. test/gold/check_santalucia_peyret2001.jl
#
# The TSV is produced by test/gold/extract_santalucia_peyret2001.jl.
#
# Known source inconsistency: the patent row for GG/CG prints
# ΔH = -0.7 ± 0.5, ΔS = -19.2 ± 1.3, ΔG°37 = -0.96 ± 0.06, which violates
# ΔG°37 = ΔH - TΔS (the printed ΔH gives +5.25 kcal/mol). All other 47 rows
# satisfy the identity. The check therefore skips GG/CG and reports it as a
# documented discrepancy rather than silently asserting the inconsistent value.

module GoldSantaLuciaPeyret2001

using SeqFold

const T_KELVIN = 310.15
const DG_ATOL = 0.08
const DH_ATOL = 0.11
const KNOWN_SOURCE_INCONSISTENCIES = Set(["GG/CG"])

dg37(dh, ds) = dh - T_KELVIN * ds / 1000.0

function check(; verbose::Bool = true)
    path = joinpath(@__DIR__, "..", "data", "santalucia_peyret2001_dna_terminal_mm.tsv")
    table = SeqFold.DNA_ENERGIES.TERMINAL_MM
    checked = 0
    known = String[]
    failures = String[]
    max_dg_err = 0.0
    max_dh_err = 0.0

    for (lineno, line) in enumerate(eachline(path))
        isempty(strip(line)) && continue
        parts = split(line, '\t'; keepempty=true)
        length(parts) == 6 || error("line $lineno: expected 6 columns, got $(length(parts))")
        lang, tbl, key, dg_s, dh_s, _source = parts
        lang == "DNA" || continue
        tbl == "TERMINAL_MM" || error("line $lineno: unexpected table $tbl")

        if key in KNOWN_SOURCE_INCONSISTENCIES
            push!(known, key)
            continue
        end

        dg_ref = parse(Float64, dg_s)
        dh_ref = parse(Float64, dh_s)
        if !haskey(table, key)
            push!(failures, "line $lineno: TERMINAL_MM missing key $key")
            continue
        end
        dh_ours, ds_ours = table[key]
        dg_ours = dg37(dh_ours, ds_ours)
        dg_err = abs(dg_ours - dg_ref)
        dh_err = abs(dh_ours - dh_ref)
        max_dg_err = max(max_dg_err, dg_err)
        max_dh_err = max(max_dh_err, dh_err)

        if dg_err > DG_ATOL
            push!(failures, "line $lineno: $key ΔG37 ours=$(round(dg_ours; digits=3)) ref=$dg_ref")
        end
        if dh_err > DH_ATOL
            push!(failures, "line $lineno: $key ΔH ours=$dh_ours ref=$dh_ref")
        end
        checked += 1
    end

    if verbose
        println("SantaLucia & Peyret 2001 (WO2001094611A2) DNA terminal mismatch check:")
        println("  checked entries: $checked")
        println("  known source inconsistencies skipped: $(length(known)) $(known)")
        println("  max |ΔG37| error: $(round(max_dg_err; digits=4)) kcal/mol")
        println("  max |ΔH| error:   $(round(max_dh_err; digits=4)) kcal/mol")
        if !isempty(failures)
            for msg in first(failures, 20)
                println("  FAIL: $msg")
            end
        else
            println("  OK: all checked terminal-mismatch constants match the patent within tolerance")
        end
    end
    return (; checked, known, failures, max_dg_err, max_dh_err)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    result = GoldSantaLuciaPeyret2001.check()
    isempty(result.failures) || error("terminal mismatch gold check failed with $(length(result.failures)) failure(s)")
end
