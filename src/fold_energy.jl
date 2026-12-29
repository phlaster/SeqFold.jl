
"""
Get the free energy for a stack.
Using the indexes i and j, check whether it's at the end of
the sequence or internal. Then check whether it's a match
or mismatch, and return.
Two edge-cases are terminal mismatches and dangling ends.
The energy of a dangling end is added to the energy of a pair
where i XOR j is at the sequence's end.

Args:
    seq: The full folding sequence (uppercase).
    i: The start index on left side of the pair/stack.
    i1: The index to the right of i.
    j: The end index on right side of the pair/stack.
    j1: The index to the left of j.
    temp: Temperature in Kelvin.
    emap: Energy map for DNA/RNA (`Energies` struct).

Returns:
    Float64: The free energy of the NN pairing.
"""
function _stack(seq::SeqData, i, i1, j, j1, temp, emap)::Float64
    code = seq.code
    n = length(code)
    if i > n || i1 > n || j > n || j1 > n
        return 0.0
    end
    b1 = i < 1 ? 0 : Int(code[i])
    b2 = i1 < 1 ? 0 : Int(code[i1])
    b3 = j < 1 ? 0 : Int(code[j])
    b4 = j1 < 1 ? 0 : Int(code[j1])
    idx = _bp_index(b1, b2, b3, b4)
    ctx = seq.ctx
    use_ctx = (emap === ctx.emap) && (temp == ctx.temp)
    is_rna = emap === RNA_ENERGIES

    if b1 == 0 || b2 == 0 || b3 == 0 || b4 == 0
        if use_ctx
            e = ctx.de_e[idx]
            isnan(e) && error("missing dangling-end energy entry")
            return e
        end
        lut = is_rna ? RNA_DE_LUT : DNA_DE_LUT
        h = @inbounds lut.dh[idx]
        isnan(h) && error("missing dangling-end energy entry")
        return _d_g(h, @inbounds(lut.ds[idx]), temp)
    end

    if use_ctx
        if i > 1 && j < n
            e = @inbounds ctx.nn_e[idx]
            if isnan(e)
                e = @inbounds ctx.imm_e[idx]
                isnan(e) && error("missing internal-mismatch energy entry")
            end
            return e
        elseif i == 1 && j == n
            e = @inbounds ctx.nn_e[idx]
            if isnan(e)
                e = @inbounds ctx.tmm_e[idx]
                isnan(e) && error("missing terminal-mismatch energy entry")
            end
            return e
        elseif i > 1 && j == n
            e = @inbounds ctx.nn_e[idx]
            if isnan(e)
                e = @inbounds ctx.tmm_e[idx]
                isnan(e) && error("missing terminal-mismatch energy entry")
            end
            d_g = e
            de_idx = _bp_index(Int(code[i - 1]), b1, 0, b3)
            e_de = @inbounds ctx.de_e[de_idx]
            if !isnan(e_de)
                d_g += e_de
            end
            return d_g
        elseif i == 1 && j < n
            e = @inbounds ctx.nn_e[idx]
            if isnan(e)
                e = @inbounds ctx.tmm_e[idx]
                isnan(e) && error("missing terminal-mismatch energy entry")
            end
            d_g = e
            de_idx = _bp_index(0, b1, Int(code[j + 1]), b3)
            e_de = @inbounds ctx.de_e[de_idx]
            if !isnan(e_de)
                d_g += e_de
            end
            return d_g
        end
        return 0.0
    end

    nn = is_rna ? RNA_NN_LUT : DNA_NN_LUT
    tmm = is_rna ? RNA_TMM_LUT : DNA_TMM_LUT
    imm = is_rna ? RNA_IMM_LUT : DNA_IMM_LUT

    if i > 1 && j < n
        h = nn.dh[idx]
        if isnan(h)
            h = imm.dh[idx]
            isnan(h) && error("missing internal-mismatch energy entry")
            return _d_g(h, imm.ds[idx], temp)
        end
        return _d_g(h, nn.ds[idx], temp)
    elseif i == 1 && j == n
        h = nn.dh[idx]
        if isnan(h)
            h = tmm.dh[idx]
            isnan(h) && error("missing terminal-mismatch energy entry")
            return _d_g(h, tmm.ds[idx], temp)
        end
        return _d_g(h, nn.ds[idx], temp)
    elseif i > 1 && j == n
        h = nn.dh[idx]
        if isnan(h)
            h = tmm.dh[idx]
            isnan(h) && error("missing terminal-mismatch energy entry")
            d_g = _d_g(h, tmm.ds[idx], temp)
        else
            d_g = _d_g(h, nn.ds[idx], temp)
        end
        de_idx = _bp_index(Int(code[i - 1]), b1, 0, b3)
        de_lut = is_rna ? RNA_DE_LUT : DNA_DE_LUT
        h_de = de_lut.dh[de_idx]
        if !isnan(h_de)
            d_g += _d_g(h_de, de_lut.ds[de_idx], temp)
        end
        return d_g
    elseif i == 1 && j < n
        h = nn.dh[idx]
        if isnan(h)
            h = tmm.dh[idx]
            isnan(h) && error("missing terminal-mismatch energy entry")
            d_g = _d_g(h, tmm.ds[idx], temp)
        else
            d_g = _d_g(h, nn.ds[idx], temp)
        end
        de_idx = _bp_index(0, b1, Int(code[j + 1]), b3)
        de_lut = is_rna ? RNA_DE_LUT : DNA_DE_LUT
        h_de = de_lut.dh[de_idx]
        if !isnan(h_de)
            d_g += _d_g(h_de, de_lut.ds[de_idx], temp)
        end
        return d_g
    end
    return 0.0
end

@inline function _stack_internal4(seq::SeqData, i, i1, j, j1, temp, emap)::Float64
    n = length(seq.code)
    if i > 1 && j < n && i <= n && i1 >= 1 && i1 <= n && j1 >= 1 && j1 <= n
        code = seq.code
        b1 = Int(@inbounds code[i])
        b2 = Int(@inbounds code[i1])
        b3 = Int(@inbounds code[j])
        b4 = Int(@inbounds code[j1])
        if b1 != 0 && b2 != 0 && b3 != 0 && b4 != 0
            ctx = seq.ctx
            if emap === ctx.emap && temp == ctx.temp
                idx = _bp_index(b1, b2, b3, b4)
                e = @inbounds ctx.nn_e[idx]
                if isnan(e)
                    e = @inbounds ctx.imm_e[idx]
                    isnan(e) && error("missing internal-mismatch energy entry")
                end
                return e
            end
            idx = _bp_index(b1, b2, b3, b4)
            is_rna = emap === RNA_ENERGIES
            nn = is_rna ? RNA_NN_LUT : DNA_NN_LUT
            imm = is_rna ? RNA_IMM_LUT : DNA_IMM_LUT
            h = @inbounds nn.dh[idx]
            if isnan(h)
                h = @inbounds imm.dh[idx]
                isnan(h) && error("missing internal-mismatch energy entry")
                return _d_g(h, @inbounds(imm.ds[idx]), temp)
            end
            return _d_g(h, @inbounds(nn.ds[idx]), temp)
        end
    end
    return _stack(seq, i, i1, j, j1, temp, emap)
end

# Fast path for `_w_core!`: the fold context already matches `seq.ctx`.
@inline function _stack_internal4_ctx(seq::SeqData, i1, j1)::Float64
    code = seq.code
    n = length(code)
    if i1 > 2 && j1 < n - 1
        @inbounds begin
            b1 = Int(code[i1 - 1])
            b2 = Int(code[i1])
            b3 = Int(code[j1 + 1])
            b4 = Int(code[j1])
            if b1 != 0 && b2 != 0 && b3 != 0 && b4 != 0
                ctx = seq.ctx
                idx = _bp_index(b1, b2, b3, b4)
                e = ctx.nn_e[idx]
                if isnan(e)
                    e = ctx.imm_e[idx]
                    isnan(e) && error("missing internal-mismatch energy entry")
                end
                return e
            end
        end
    end
    return _stack_internal4(seq, i1 - 1, i1, j1 + 1, j1, seq.ctx.temp, seq.ctx.emap)
end

function _stack(seq::AbstractString, i, i1, j, j1, temp, emap)::Float64
    sd = _seqdata(seq, _thermo_context(temp, emap))
    return _stack(sd, i, i1, j, j1, temp, emap)
end

@inline function _terminal_mm_energy(seq::SeqData, idx::Int, temp::Float64, emap::Energies)::Float64
    ctx = seq.ctx
    if emap === ctx.emap && temp == ctx.temp
        return @inbounds ctx.tmm_e[idx]
    end
    lut = emap === RNA_ENERGIES ? RNA_TMM_LUT : DNA_TMM_LUT
    h = @inbounds lut.dh[idx]
    isnan(h) && return NaN
    return _d_g(h, @inbounds(lut.ds[idx]), temp)
end

@inline function _all_c_code(code, lo, hi)
    @inbounds for k in lo:hi
        code[k] == 2 || return false
    end
    return true
end

"""
Calculate the free energy of a hairpin.

Args:
    seq: The sequence we're folding (uppercase).
    i: The index of the start of hairpin.
    j: The index of the end of hairpin (1-based, inclusive).
    temp: Temperature in Kelvin.
    emap: Energy map for DNA/RNA (`Energies` struct).

Returns:
    Float64: The free energy increment from the hairpin structure.
"""
function _hairpin(seq::SeqData, i, j, temp, emap)::Float64
    if j - i < 4
        return Inf
    end

    code = seq.code
    bi = Int(@inbounds code[i])
    bj = Int(@inbounds code[j])
    hairpin_len = j - i - 1

    if @inbounds(_comp_code(bi)) != bj
        throw(ErrorException("Hairpin terminal pair does not match complement rules."))
    end

    if emap === DNA_ENERGIES
        found, d_h, d_s = _lookup_hairpin(DNA_SPECIAL_HAIRPIN_LUT, code, i, j)
        found && return _d_g(d_h, d_s, temp) +
                     _hairpin_ion_correction(seq.ctx.conditions, hairpin_len)
    elseif emap === RNA_ENERGIES
        found, d_h, d_s = _lookup_hairpin(RNA_SPECIAL_HAIRPIN_LUT, code, i, j)
        found && return _d_g(d_h, d_s, temp) +
                     _hairpin_ion_correction(seq.ctx.conditions, hairpin_len)
    end

    is_rna = emap === RNA_ENERGIES

    d_g::Float64 = 0.0

    if emap === DNA_ENERGIES
        found, d_h, d_s = _lookup_hairpin(DNA_TRI_TETRA_LUT, code, i, j)
        found && (d_g = _d_g(d_h, d_s, temp))
    elseif emap === RNA_ENERGIES
        found, d_h, d_s = _lookup_hairpin(RNA_TRI_TETRA_LUT, code, i, j)
        found && (d_g = _d_g(d_h, d_s, temp))
    end

    if 1 <= hairpin_len <= 30
        d_h, d_s = emap.HAIRPIN_LOOPS[hairpin_len]
        d_g += _d_g(d_h, d_s, temp)
    else
        d_h, d_s = emap.HAIRPIN_LOOPS[30]
        d_g_inc = _d_g(d_h, d_s, temp)
        d_g += _j_s(hairpin_len, 30, d_g_inc, temp, is_rna ? 1.75 : 2.44)
    end

    if hairpin_len > 3
        pair_idx = _bp_index(bi, Int(@inbounds code[i + 1]), bj, Int(@inbounds code[j - 1]))
        tmm = _terminal_mm_energy(seq, pair_idx, temp, emap)
        if !isnan(tmm)
            d_g += tmm
        end
    end

    if is_rna
        # AU/GU closing-pair end penalty (NNDB per AU/GU end: +0.45 kcal/mol)
        closes_au_gu = (bi == 1 && bj == 4) || (bi == 4 && bj == 1) ||
                       (bi == 3 && bj == 4) || (bi == 4 && bj == 3)
        if closes_au_gu
            d_h, d_s = RNA_HAIRPIN_AU_GU_END_PENALTY
            d_g += _d_g(d_h, d_s, temp)
        end

        if hairpin_len == 3
            if _all_c_code(code, i + 1, j - 1)
                d_h, d_s = RNA_HAIRPIN_C3_PENALTY
                d_g += _d_g(d_h, d_s, temp)
            end
        elseif hairpin_len > 3
            mi = Int(@inbounds code[i + 1])
            mj = Int(@inbounds code[j - 1])
            if (mi == 4 && mj == 4) || (mi == 3 && mj == 1)
                d_h, d_s = RNA_HAIRPIN_MISMATCH_UU_GA
                d_g += _d_g(d_h, d_s, temp)
            elseif mi == 3 && mj == 3
                d_h, d_s = RNA_HAIRPIN_MISMATCH_GG
                d_g += _d_g(d_h, d_s, temp)
            end

            if bi == 3 && bj == 4 && mi == 3 && mj == 3
                d_h, d_s = RNA_HAIRPIN_SPECIAL_GU_CLOSURE
                d_g += _d_g(d_h, d_s, temp)
            end

            if _all_c_code(code, i + 1, j - 1)
                na, sa = RNA_HAIRPIN_ALL_C_A
                nb, sb = RNA_HAIRPIN_ALL_C_B
                d_h = na * hairpin_len + nb
                d_s = sa * hairpin_len + sb
                d_g += _d_g(d_h, d_s, temp)
            end
        end
    else
        # --- Special AT Closing Penalty (SantaLucia 2004, DNA) ---
        if hairpin_len == 3 && (bi == 1 || bj == 1)
            d_g += 0.5 # kcal/mol
        end
    end

    return d_g + _hairpin_ion_correction(seq.ctx.conditions, hairpin_len)
end

function _hairpin(seq::AbstractString, i, j, temp, emap)::Float64
    sd = _seqdata(seq, _thermo_context(temp, emap))
    return _hairpin(sd, i, j, temp, emap)
end

"""
Calculate the free energy associated with a bulge.

Args:
    seq: The full folding DNA/RNA sequence (uppercase).
    i: The start index of the bulge.
    i1: The index to the right of i.
    j: The end index of the bulge.
    j1: The index to the left of j.
    temp: Temperature in Kelvin.
    emap: Map to DNA/RNA energies (`Energies` struct).

Returns:
    Float64: The increment in free energy from the bulge.
"""
function _bulge(seq, i, i1, j, j1, temp, emap)::Float64
    loop_len = max(i1 - i - 1, j - j1 - 1)
    if loop_len <= 0
       throw(ErrorException("Bulge loop length must be positive."))
    end

    d_g = 0.0
    is_rna = emap === RNA_ENERGIES

    if 1 <= loop_len <= 30
        d_h, d_s = emap.BULGE_LOOPS[loop_len]
        d_g = _d_g(d_h, d_s, temp)
    else
        d_h, d_s = emap.BULGE_LOOPS[30]
        d_g = _d_g(d_h, d_s, temp)
        d_g = _j_s(loop_len, 30, d_g, temp, is_rna ? 1.75 : 2.44)
    end

    if loop_len == 1
        # if len 1, include the delta G of intervening NN (SantaLucia 2004)
        d_g += _stack(seq, i, i1, j, j1, temp, emap)
        if is_rna
            if i1 > i + 1
                bulged = seq[i + 1]
                adjacent = seq[i] == 'C' || seq[i1] == 'C'
            else
                bulged = seq[j - 1]
                adjacent = seq[j] == 'C' || seq[j1] == 'C'
            end
            if bulged == 'C' && adjacent
                d_g += _d_g(RNA_BULGE_SPECIAL_C[1], RNA_BULGE_SPECIAL_C[2], temp)
            end
            p = i1 > i + 1 ? i + 1 : j - 1
            nstates = 1
            q = p - 1
            while q >= 1 && seq[q] == seq[p]
                nstates += 1; q -= 1
            end
            q = p + 1
            while q <= length(seq) && seq[q] == seq[p]
                nstates += 1; q += 1
            end
            if nstates > 1
                d_g -= 1.9872e-3 * temp * log(nstates)
            end
        end
    end
    if is_rna
        if loop_len > 1
            # NNDB Turner 2004: bulges of 2+ nt carry the terminal AU/GU
            for (a, b) in ((seq[i], seq[j]), (seq[i1], seq[j1]))
                if (a == 'A' && b == 'U') || (a == 'U' && b == 'A') ||
                   (a == 'G' && b == 'U') || (a == 'U' && b == 'G')
                    d_g += _d_g(RNA_HAIRPIN_AU_GU_END_PENALTY[1],
                                RNA_HAIRPIN_AU_GU_END_PENALTY[2], temp)
                end
            end
        end
    elseif any(k->(seq[k]=='A'), (i, i1, j, j1))
        d_g += 0.5
    end
    return d_g
end

"""
Calculate the free energy of an internal loop.

The first and last bp of both left and right sequences
are not themselves parts of the loop, but are the terminal
bp on either side of it. They are needed for when there's
a single internal looping bp (where just the mismatching
free energies are used).

Note that both left and right sequences are in 5' to 3' direction.

This is adapted from the "Internal Loops" section of SantaLucia/Hicks, 2004.

Args:
    seq: The sequence we're folding (uppercase).
    i: The index of the start of structure on left side.
    i1: The index to the right of i.
    j: The index of the end of structure on right side.
    j1: The index to the left of j.
    temp: Temperature in Kelvin.
    emap: Dictionary mapping to energies for DNA/RNA (`Energies` struct).

Returns:
    Float64: The free energy associated with the internal loop.
"""
@inline function _rna_base_idx(c::AbstractChar)
    return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : 3
end

@inline function _rna_pair_idx(a::AbstractChar, b::AbstractChar)
    if a == 'A' && b == 'U'
        return 0
    elseif a == 'U' && b == 'A'
        return 1
    elseif a == 'C' && b == 'G'
        return 2
    elseif a == 'G' && b == 'C'
        return 3
    elseif a == 'G' && b == 'U'
        return 4
    elseif a == 'U' && b == 'G'
        return 5
    end
    throw(ArgumentError("invalid RNA base pair $(a)$(b)"))
end

@inline function _dg37_from_table(dg37::Float64, dh::Float64, temp::Float64)
    return dg37 + (dh - dg37) * (310.15 - temp) / 310.15
end

const _RNA_PAIR_IDX_CODE = (
    -1, -1, -1, 0,
    -1, -1, 2, -1,
    -1, 3, -1, 4,
    1, -1, 5, -1,
)

@inline function _rna_pair_idx_code(a::Int, b::Int)
    v = @inbounds _RNA_PAIR_IDX_CODE[((a - 1) << 2) + b]
    v < 0 && throw(ArgumentError("invalid RNA base pair $(a),$(b)"))
    return v
end

@inline function _rna_mm_other_code(c1::Int, c2::Int, ctx::FoldThermoContext)
    if c1 == 1 && c2 == 3
        return ctx.mm_ag_e
    elseif c1 == 3 && c2 == 1
        return ctx.mm_ga_e
    elseif c1 == 3 && c2 == 3
        return ctx.mm_gg_e
    elseif c1 == 4 && c2 == 4
        return ctx.mm_uu_e
    end
    return 0.0
end

@inline function _rna_mm_2x3_code(ct::Int, cb::Int, mt::Int, mb::Int, ctx::FoldThermoContext)
    closing_purine = ct == 1 || ct == 3
    closing_pyrimidine = cb == 2 || cb == 4
    rY = closing_purine && closing_pyrimidine
    yR = (ct == 2 || ct == 4) && (cb == 1 || cb == 3)
    if mt == 3 && mb == 3
        return ctx.mm23_gg_e
    elseif mt == 4 && mb == 4
        return ctx.mm23_uu_e
    elseif mt == 1 && mb == 3
        return rY ? ctx.mm23_ry_ag_e : (yR ? ctx.mm23_yr_ag_e : 0.0)
    elseif mt == 3 && mb == 1
        return rY ? ctx.mm23_ry_ga_e : (yR ? ctx.mm23_yr_ga_e : 0.0)
    end
    return 0.0
end

@inline function _is_au_gu_code(a::Int, b::Int)
    return (a == 1 && b == 4) || (a == 4 && b == 1) ||
           (a == 3 && b == 4) || (a == 4 && b == 3)
end

@inline function _internal_loop_rna_code_inner(code::Vector{UInt8}, ctx::FoldThermoContext,
        i::Int, i1::Int, j::Int, j1::Int, temp::Float64, emap::Energies,
        loop_left::Int, loop_right::Int, p1::Int, q2::Int,
        outer_closure::Float64, outer_mm_other::Float64, outer_mm23::Float64)
    @inbounds begin
        if loop_left == 1 && loop_right == 1
            p2 = _rna_pair_idx_code(Int(code[i1]), Int(code[j1]))
            x = Int(code[i + 1]) - 1
            y = Int(code[j - 1]) - 1
            idx = (((p1 * 6 + p2) * 4 + x) * 4 + y) + 1
            dg = RNA_INT11_DG[idx] / 10.0
            dh = RNA_INT11_DH[idx] / 10.0
            return _dg37_from_table(dg, dh, temp)
        elseif loop_left == 1 && loop_right == 2
            p2 = _rna_pair_idx_code(Int(code[i1]), Int(code[j1]))
            x = Int(code[i + 1]) - 1
            y = Int(code[j - 1]) - 1
            z = Int(code[j - 2]) - 1
            idx = ((((p1 * 6 + p2) * 4 + x) * 4 + y) * 4 + z) + 1
            dg = RNA_INT21_DG[idx] / 10.0
            dh = RNA_INT21_DH[idx] / 10.0
            return _dg37_from_table(dg, dh, temp)
        elseif loop_left == 2 && loop_right == 1
            q1 = _rna_pair_idx_code(Int(code[j1]), Int(code[i1]))
            x = Int(code[j - 1]) - 1
            y = Int(code[i + 2]) - 1
            z = Int(code[i + 1]) - 1
            idx = ((((q1 * 6 + q2) * 4 + x) * 4 + y) * 4 + z) + 1
            dg = RNA_INT21_DG[idx] / 10.0
            dh = RNA_INT21_DH[idx] / 10.0
            return _dg37_from_table(dg, dh, temp)
        elseif loop_left == 2 && loop_right == 2
            p2 = _rna_pair_idx_code(Int(code[i1]), Int(code[j1]))
            x1 = Int(code[i + 1]) - 1
            y1 = Int(code[i + 2]) - 1
            x2 = Int(code[j - 1]) - 1
            y2 = Int(code[j - 2]) - 1
            idx = (((((p1 * 6 + p2) * 4 + x1) * 4 + y1) * 4 + x2) * 4 + y2) + 1
            dg = RNA_INT22_DG[idx] / 10.0
            dh = RNA_INT22_DH[idx] / 10.0
            return _dg37_from_table(dg, dh, temp)
        end

        loop_len = loop_left + loop_right
        d_g = 0.0
        if 1 <= loop_len <= 30
            d_g += ctx.int_loop_e[loop_len]
        else
            d_g += _j_s(loop_len, 30, ctx.int_loop_e[30], temp, 1.75)
        end

        asym = abs(loop_left - loop_right)
        if asym > 0
            d_g += asym * ctx.asym_e
        end

        if outer_closure != 0.0
            d_g += outer_closure
        end
        if _is_au_gu_code(Int(code[i1]), Int(code[j1]))
            d_g += ctx.closure_e
        end

        if loop_left > 1 && loop_right > 1
            is_2x3 = (loop_left == 2 && loop_right == 3) ||
                     (loop_left == 3 && loop_right == 2)
            if is_2x3
                d_g += outer_mm23
                d_g += _rna_mm_2x3_code(Int(code[j1]), Int(code[i1]),
                                        Int(code[j1 + 1]), Int(code[i1 - 1]), ctx)
            else
                d_g += outer_mm_other
                d_g += _rna_mm_other_code(Int(code[j1 + 1]), Int(code[i1 - 1]), ctx)
            end
        end
        return d_g
    end
end

function _internal_loop_rna_code(code::Vector{UInt8}, ctx::FoldThermoContext, i, i1, j, j1,
                                 temp, emap, loop_left, loop_right)
    ci = Int(code[i])
    cj = Int(code[j])
    p1 = _rna_pair_idx_code(ci, cj)
    q2 = _rna_pair_idx_code(cj, ci)
    outer_closure = _is_au_gu_code(ci, cj) ? ctx.closure_e : 0.0
    outer_mm_other = _rna_mm_other_code(Int(code[i + 1]), Int(code[j - 1]), ctx)
    outer_mm23 = _rna_mm_2x3_code(ci, cj, Int(code[i + 1]), Int(code[j - 1]), ctx)
    return _internal_loop_rna_code_inner(code, ctx, i, i1, j, j1, temp, emap,
                                         loop_left, loop_right, p1, q2,
                                         outer_closure, outer_mm_other, outer_mm23)
end
function _internal_loop_rna(seq::SeqData, i, i1, j, j1, temp, emap, loop_left, loop_right)
    return _internal_loop_rna_code(seq.code, seq.ctx, i, i1, j, j1, temp, emap, loop_left, loop_right)
end

function _internal_loop_rna(seq, i, i1, j, j1, temp, emap, loop_left, loop_right)
    sd = _seqdata(seq, _thermo_context(temp, emap))
    return _internal_loop_rna_code(sd.code, sd.ctx, i, i1, j, j1, temp, emap, loop_left, loop_right)
end

function _internal_loop(seq, i, i1, j, j1, temp, emap)::Float64
    loop_left = i1 - i - 1
    loop_right = j - j1 - 1
    loop_len = loop_left + loop_right

    if loop_left < 1 || loop_right < 1
        throw(ErrorException("Internal loop sides must each have at least one unpaired base."))
    end

    if emap === RNA_ENERGIES
        return _internal_loop_rna(seq, i, i1, j, j1, temp, emap, loop_left, loop_right)
    end

    if loop_left == 1 && loop_right == 1
        mm_left = _stack(seq, i, i1, j, j1, temp, emap)
        mm_right = _stack(seq, i1 - 1, i1, j1 + 1, j1, temp, emap)
        return mm_left + mm_right
    end

    d_g::Float64 = 0.0

    if 1 <= loop_len <= 30
        d_h, d_s = emap.INTERNAL_LOOPS[loop_len]
        d_g = _d_g(d_h, d_s, temp)
    else
        d_h, d_s = emap.INTERNAL_LOOPS[30]
        d_g_base = _d_g(d_h, d_s, temp)
        d_g = _j_s(loop_len, 30, d_g_base, temp)
    end

    loop_asymmetry = abs(loop_left - loop_right)
    d_g += 0.3 * loop_asymmetry # kcal/mol penalty per asymmetric base

    sd = seq isa SeqData ? seq : _seqdata(seq, _thermo_context(temp, emap))
    code = sd.code

    pair_left_idx = _bp_index(Int(@inbounds code[i]), Int(@inbounds code[i + 1]),
                              Int(@inbounds code[j]), Int(@inbounds code[j - 1]))
    e_left = _terminal_mm_energy(sd, pair_left_idx, temp, emap)
    isnan(e_left) && _missing_terminal_mm_error(sd, i, i + 1, j, j - 1)
    d_g += e_left

    pair_right_idx = _bp_index(Int(@inbounds code[i1 - 1]), Int(@inbounds code[i1]),
                               Int(@inbounds code[j1 + 1]), Int(@inbounds code[j1]))
    e_right = _terminal_mm_energy(sd, pair_right_idx, temp, emap)
    isnan(e_right) && _missing_terminal_mm_error(sd, i1 - 1, i1, j1 + 1, j1)
    d_g += e_right

    return d_g
end
