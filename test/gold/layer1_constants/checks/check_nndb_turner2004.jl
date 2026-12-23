#!/usr/bin/env julia
#
# Layer-1 gold check: compare SeqFold.RNA_ENERGIES against parameter values
# extracted from the NNDB Turner 2004 (Mathews et al., PNAS 2004) tables.
#
# Run with:
#   julia --project=. test/gold/check_nndb_turner2004.jl
#
# The TSV is produced by test/gold/extract_nndb_turner2004.jl from the NNDB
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
const MULTIBRANCH_TABLE = Dict(
    "a" => SeqFold.RNA_MULTIBRANCH_A,
    "b" => SeqFold.RNA_MULTIBRANCH_B,
    "c" => SeqFold.RNA_MULTIBRANCH_C,
    "strain" => SeqFold.RNA_MULTIBRANCH_STRAIN,
)
const BULGE_TABLE = Dict(
    "SPECIAL_C" => SeqFold.RNA_BULGE_SPECIAL_C,
)
const COAX_TABLE = Dict(
    "MISMATCH_DISCONTINUOUS" => SeqFold.RNA_COAX_MISMATCH_DISCONTINUOUS,
    "MISMATCH_WC_BONUS" => SeqFold.RNA_COAX_MISMATCH_WC_BONUS,
    "MISMATCH_GU_BONUS" => SeqFold.RNA_COAX_MISMATCH_GU_BONUS,
)

function lookup_internal_table(table::AbstractString, key::AbstractString)
    if table == "INT11"
        pair_s, xy = split(key, ':')
        a, b = split(pair_s, '/')
        p1 = SeqFold._rna_pair_idx(a[1], b[1])
        p2 = SeqFold._rna_pair_idx(a[2], b[2])
        x = SeqFold._rna_base_idx(xy[1])
        y = SeqFold._rna_base_idx(xy[2])
        idx = (((p1 * 6 + p2) * 4 + x) * 4 + y) + 1
        dg = SeqFold.RNA_INT11_DG[idx] / 10.0
        dh = SeqFold.RNA_INT11_DH[idx] / 10.0
        return dh, (dh - dg) * 1000.0 / 310.15
    elseif table == "INT21"
        pair_s, xyz = split(key, ':')
        a, b = split(pair_s, '/')
        p1 = SeqFold._rna_pair_idx(a[1], b[1])
        p2 = SeqFold._rna_pair_idx(a[2], b[2])
        x = SeqFold._rna_base_idx(xyz[1])
        y = SeqFold._rna_base_idx(xyz[2])
        z = SeqFold._rna_base_idx(xyz[3])
        idx = ((((p1 * 6 + p2) * 4 + x) * 4 + y) * 4 + z) + 1
        dg = SeqFold.RNA_INT21_DG[idx] / 10.0
        dh = SeqFold.RNA_INT21_DH[idx] / 10.0
        return dh, (dh - dg) * 1000.0 / 310.15
    elseif table == "INT22"
        pair_s, rest = split(key, ':')
        top_s, bot_s = split(rest, '/')
        a, b = split(pair_s, '/')
        p1 = SeqFold._rna_pair_idx(a[1], b[1])
        p2 = SeqFold._rna_pair_idx(a[2], b[2])
        x1 = SeqFold._rna_base_idx(top_s[1])
        y1 = SeqFold._rna_base_idx(top_s[2])
        x2 = SeqFold._rna_base_idx(bot_s[1])
        y2 = SeqFold._rna_base_idx(bot_s[2])
        idx = (((((p1 * 6 + p2) * 4 + x1) * 4 + y1) * 4 + x2) * 4 + y2) + 1
        dg = SeqFold.RNA_INT22_DG[idx] / 10.0
        dh = SeqFold.RNA_INT22_DH[idx] / 10.0
        return dh, (dh - dg) * 1000.0 / 310.15
    end
    error("unknown internal table $table")
end

function lookup_internal_param(key::AbstractString, emap)
    if key == "ASYMMETRY"
        return SeqFold.RNA_INTERNAL_ASYMMETRY
    elseif key == "AU_GU_CLOSURE"
        return SeqFold.RNA_INTERNAL_AU_GU_CLOSURE
    elseif startswith(key, "INIT_")
        size = parse(Int, split(key, '_')[2])
        return emap.INTERNAL_LOOPS[size]
    elseif startswith(key, "MMOTHER_")
        return SeqFold.RNA_INTERNAL_MM_OTHER[split(key, '_')[2]]
    elseif startswith(key, "MM23_")
        return SeqFold.RNA_INTERNAL_MM_2X3[split(key, '_', limit=2)[2]]
    end
    error("unknown INTERNAL_PARAM key $key")
end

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
        elseif table == "MULTIBRANCH"
            if !haskey(MULTIBRANCH_TABLE, key)
                error("line $lineno: unknown MULTIBRANCH key $key")
            end
            dh_ours, ds_ours = MULTIBRANCH_TABLE[key]
        elseif table == "BULGE"
            if !haskey(BULGE_TABLE, key)
                error("line $lineno: unknown BULGE key $key")
            end
            dh_ours, ds_ours = BULGE_TABLE[key]
        elseif table == "COAX"
            if !haskey(COAX_TABLE, key)
                error("line $lineno: unknown COAX key $key")
            end
            dh_ours, ds_ours = COAX_TABLE[key]
        elseif table in ("INT11", "INT21", "INT22")
            dh_ours, ds_ours = lookup_internal_table(table, key)
        elseif table == "INTERNAL_PARAM"
            dh_ours, ds_ours = lookup_internal_param(key, emap)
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

    # NNDB internal-loop worked examples: 2x2 (-1.1), 1x5 (+5.1), 2x3 (+1.3).
    function _internal_example(tl, tloop, tr, bl, bloop, br)
        i = 1
        i1 = i + 1 + length(tloop)
        j1 = i1 + 5
        j = j1 + 1 + length(bloop)
        cs = fill('A', j)
        cs[i] = tl
        for (k, c) in enumerate(tloop)
            cs[i + k] = c
        end
        cs[i1] = tr
        cs[j1] = br
        cs[j] = bl
        for (k, c) in enumerate(bloop)
            cs[j - k] = c
        end
        return SeqFold._internal_loop(String(cs), i, i1, j, j1, T_KELVIN, emap)
    end
    for (name, args, expected) in [
        ("2x2", ('A', "GA", 'C', 'U', "AG", 'G'), -1.1),
        ("1x5", ('A', "G", 'C', 'U', "GAAAG", 'G'), 5.1),
        ("2x3", ('A', "GA", 'C', 'U', "GAG", 'G'), 1.3),
    ]
        got = _internal_example(args...)
        if abs(got - expected) > DG_ATOL
            push!(failures, "INTERNAL_LOOP $name worked example: got $got, expected $expected")
        end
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
