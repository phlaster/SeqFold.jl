
"""Create caches for the w_cache and v_cache

The Structs is useful for gathering many possible energies
between a series of `(i,j)` combinations.

Args:
    seq: The sequence to fold

Keyword Args:
    temp: The temperature to fold at

Returns:
    `(w_cache, v_cache)` tuple
"""
function _normalize_molecule(molecule)
    mol = molecule isa Symbol ? molecule :
          molecule isa AbstractString ? Symbol(molecule) :
          throw(ArgumentError("molecule must be :auto, :dna or :rna, got $molecule"))
    if mol === :dna || mol === :rna || mol === :auto
        return mol
    end
    throw(ArgumentError("molecule must be :auto, :dna or :rna, got :$mol"))
end

@inline function _dp_detail_int(st::DPState)
    return (Int(get_detail(st)[1]), Int(get_detail(st)[2]))
end

@inline function _dp_equal(store::DPStore, a::DPState, b::DPState)::Bool
    get_energy(a) == get_energy(b) || return false
    get_kind(a) == get_kind(b) || return false
    get_detail(a) == get_detail(b) || return false
    _dp_a(a) == _dp_a(b) && _dp_b(a) == _dp_b(b) || return false
    get_kind(a) === BIFURCATION || return true
    len = Int(_dp_b(a))
    len == 0 && return true
    off_a = Int(_dp_a(a))
    off_b = Int(_dp_a(b))
    @inbounds for k in 0:(len - 1)
        store.branches[off_a + k] == store.branches[off_b + k] || return false
    end
    return true
end

function _normalize_salt(salt, is_dna::Bool)
    salt === nothing && return nothing
    salt isa Real || throw(ArgumentError("salt must be a Real value in mM or nothing, got $salt"))
    s = Float64(salt)
    isfinite(s) || throw(ArgumentError("salt must be finite, got $salt"))
    (50.0 <= s <= 1100.0) || throw(ArgumentError("salt must be between 50 and 1100 mM (0.05–1.1 M monovalent cations), got $salt"))
    is_dna || throw(ArgumentError("salt correction is not supported for RNA folding"))
    return s
end

function _normalize_folding_conditions(conditions)
    conditions === nothing && return nothing
    conditions isa FoldingConditions && return conditions
    conditions isa MeltingConditions && return FoldingConditions(conditions)
    throw(ArgumentError("conditions must be FoldingConditions, MeltingConditions, or nothing, got $conditions"))
end

function _resolve_folding_conditions(salt, conditions, is_dna::Bool)
    if salt !== nothing && conditions !== nothing
        throw(ArgumentError("pass either salt or conditions, not both"))
    end
    salt_mM = _normalize_salt(salt, is_dna)
    cond = _normalize_folding_conditions(conditions)
    return salt_mM, cond
end

function _cache_with_sequence(seq, temp; molecule=:auto, salt=nothing, conditions=nothing)
    if !(-50 ≤ temp ≤ 150)
        throw(ArgumentError("Temperature in °C is outside reasonable [-50, 150] range"))
    end
    temp_K = temp + 273.15

    mol = _normalize_molecule(molecule)
    is_dna = if mol === :dna
        true
    elseif mol === :rna
        false
    else
        nothing
    end
    seq, n, _, is_dna = _parse_input(seq, is_dna=is_dna)

    emap = is_dna ? DNA_ENERGIES : RNA_ENERGIES
    salt_mM, cond = _resolve_folding_conditions(salt, conditions, is_dna)

    ctx = _thermo_context(temp_K, emap; salt=salt_mM, conditions=cond)
    sd = _seqdata(seq, ctx, FoldScratch(n))
    v_cache, w_cache = _new_caches(n)

    _fill_caches!(sd, n, temp_K, v_cache, w_cache, emap)

    return v_cache, w_cache, seq, n
end

function _cache(seq, temp; molecule=:auto, salt=nothing, conditions=nothing)
    v_cache, w_cache, _, _ = _cache_with_sequence(seq, temp; molecule=molecule,
                                                    salt=salt, conditions=conditions)
    return v_cache, w_cache
end

"""
Find and return the lowest free energy structure in Sij subsequence (1-based indices).
This function calculates and stores results in `w_cache` to avoid recomputation.
Figure 2B in Zuker and Stiegler, 1981.

Args:
    seq: The sequence being folded.
    i: The start index.
    j: The end index (1-based, inclusive).
    temp: The temperature in Kelvin.
    v_cache: Free energy cache for if `i` and `j` base pair. Stores `DPState`.
    w_cache: Free energy cache for lowest energy structure from `i` to `j`. Stores `DPState`.
    emap: Energy map for DNA/RNA (`Energies` struct).

Returns:
    DPState: The minimum free energy compact DP state for the subsequence from `i` to `j`.
"""
function _w!(seq::SeqData, i, j, temp, v_cache, w_cache, emap)::DPState
    cached = w_cache[i][j]
    cached !== STRUCT_DEFAULT && return cached
    if j - i < 4
        w_cache[i][j] = STRUCT_NULL
        return w_cache[i][j]
    end
    _fill_range!(seq, i, j, temp, v_cache, w_cache, emap)
    return w_cache[i][j]
end

function _w!(seq::AbstractString, i, j, temp, v_cache, w_cache, emap)::DPState
    sd = _seqdata(seq, _thermo_context(temp, emap))
    return _w!(sd, i, j, temp, v_cache, w_cache, emap)
end

"""
Find, store and return the minimum free energy of the structure between i and j.
If i and j don't base pair, store and return INF.
See: Figure 2B of Zuker, 1981

Args:
    seq: The sequence being folded (uppercase).
    i: The start index.
    j: The end index (1-based, inclusive).
    temp: The temperature in Kelvin.
    v_cache: Free energy cache for if i and j base pair. Stores `DPState`.
    w_cache: Free energy cache for lowest energy structure from i to j. Stores `DPState`.
    emap: Energy map for DNA/RNA (`Energies` struct).

Returns:
    DPState: The minimum free energy compact DP state possible between i and j.
"""
function _v!(seq::SeqData, i, j, temp, v_cache, w_cache, emap)::DPState
    cached = v_cache[i][j]
    cached !== STRUCT_DEFAULT && return cached
    _fill_range!(seq, i, j, temp, v_cache, w_cache, emap)
    return v_cache[i][j]
end

function _v!(seq::AbstractString, i, j, temp, v_cache, w_cache, emap)::DPState
    sd = _seqdata(seq, _thermo_context(temp, emap))
    return _v!(sd, i, j, temp, v_cache, w_cache, emap)
end

function _fill_range!(seq::SeqData, lo, hi, temp, v_cache, w_cache, emap)
    if hi - lo < 4
        if w_cache[lo][hi] === STRUCT_DEFAULT
            w_cache[lo][hi] = STRUCT_NULL
        end
        return nothing
    end
    @inbounds for ii in lo:(hi - 3)
        if w_cache[ii][ii + 3] === STRUCT_DEFAULT
            w_cache[ii][ii + 3] = STRUCT_NULL
        end
    end
    for span in 4:(hi - lo)
        @inbounds for ii in lo:(hi - span)
            jj = ii + span
            if v_cache[ii][jj] === STRUCT_DEFAULT
                _v_core!(seq, ii, jj, temp, v_cache, w_cache, emap)
            end
            if w_cache[ii][jj] === STRUCT_DEFAULT
                _w_core!(seq, ii, jj, temp, v_cache, w_cache, emap)
            end
        end
    end
    return nothing
end

function _fill_caches!(seq::SeqData, n, temp, v_cache, w_cache, emap)
    if n >= 4
        @inbounds for i in 1:(n - 3)
            w_cache[i][i + 3] = STRUCT_NULL
        end
    elseif n >= 1
        w_cache[1][n] = STRUCT_NULL
    end
    for span in 4:(n - 1)
        @inbounds for i in 1:(n - span)
            j = i + span
            _v_core!(seq, i, j, temp, v_cache, w_cache, emap)
            _w_core!(seq, i, j, temp, v_cache, w_cache, emap)
        end
    end
    return nothing
end

function _w_core!(seq::SeqData, i, j, temp, v_cache, w_cache, emap)::DPState


    w1 = w_cache[i + 1][j]
    w2 = w_cache[i][j - 1]
    w3 = v_cache[i][j]

    best123 = _min_struct(w1, w2, w3)
    branches_buf = nothing
    best_w4_e = Inf
    best_w4_k = 0
    best_w4_unpaired::Int = 0
    is_rna = emap === RNA_ENERGIES
    mb_a = seq.ctx.mb_a
    mb_b = seq.ctx.mb_b
    mb_c = seq.ctx.mb_c
    ma, mb, mc, md = is_rna ? (0.0, 0.0, 0.0, 0.0) : emap.MULTIBRANCH
    w_cells = w_cache.cells
    n = length(seq.code)
    wleft_base = _rowbase(n, i) - i + 1
    @inbounds for k in (i + 1):(j - 2)
        k1 = k + 1
        left = w_cells[wleft_base + k]
        right = w_cells[_rowbase(n, k1) + j - k]
        if !isfinite(get_energy(left)) || !isfinite(get_energy(right)) ||
           _dp_empty(left) || _dp_empty(right)
            continue
        end
        if _dp_single(left) && _dp_single(right)
            i1, j1 = Int(_dp_a(left)), Int(_dp_b(left))
            i2, j2 = Int(_dp_a(right)), Int(_dp_b(right))
            ur = i2 - j1 - 1
            de = ur != 0 ? _stack_internal4_ctx(seq, i1, j1) : 0.0
            e_sum = de + get_energy(w_cells[_rowbase(n, i1) + j1 - i1 + 1]) +
                    get_energy(w_cells[_rowbase(n, i2) + j2 - i2 + 1])
            if is_rna
                asym = abs((i1 - j2 - 1) - ur)
                avg_asym = min(2.0, asym / 2)
                e_mb = mb_a + avg_asym * mb_b + 2 * mb_c
            else
                e_mb = ur == 0 ? ma + md : ma + 2 * mb + mc * ur
            end
            e = e_mb + e_sum
            unpaired = ur
        else
            if isnothing(branches_buf)
                branches_buf = _acquire_branch_buf!(seq.scratch)
            end
            e, unpaired = _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                             temp, v_cache, w_cache, emap, false)
        end
        if e < best_w4_e
            best_w4_e = e
            best_w4_k = k
            best_w4_unpaired = unpaired
        end
    end
    if best_w4_k != 0 && best_w4_e < get_energy(best123)
        left = w_cache[i][best_w4_k]
        right = w_cache[best_w4_k + 1][j]
        if isnothing(branches_buf)
            branches_buf = _acquire_branch_buf!(seq.scratch)
        end
        _multi_branch_from!(branches_buf, left, right, seq, i, j,
                            temp, v_cache, w_cache, emap, false)
        best_w4_count = length(branches_buf)
        store = w_cache.store
        off = length(store.branches) + 1
        append!(store.branches, branches_buf)
        w4 = _dp_branch_state(best_w4_e, BIFURCATION,
                              (best_w4_unpaired, best_w4_count), off, best_w4_count)
        _release_branch_buf!(seq.scratch)
        return w_cache[i][j] = w4
    end
    if !isnothing(branches_buf)
        _release_branch_buf!(seq.scratch)
    end
    return w_cache[i][j] = best123
end


function _v_core!(seq::SeqData, i, j, temp, v_cache, w_cache, emap)::DPState
    s = seq.s
    code = seq.code
    bi = Int(code[i])
    bj = Int(code[j])
    if _comp_code(bi) != bj
        v_cache[i][j] = STRUCT_NULL
        return v_cache[i][j]
    end

    n = length(code)

    isolated_outer = true
    if i > 1 && j < n
        isolated_outer = _comp_code(Int(code[i - 1])) != Int(code[j + 1])
    end
    isolated_inner = _comp_code(Int(code[i + 1])) != Int(code[j - 1])

    if isolated_outer && isolated_inner
        v_cache[i][j] = DPState(1600.0) # kcal/mol
        return v_cache[i][j]
    end

    e1_energy = _hairpin(seq, i, j, temp, emap)
    if j - i == 4
        e1 = DPState(e1_energy, HAIRPIN, (_pair_detail_code(s, i, i + 1, j, j - 1), 0))
        v_cache[i][j] = e1
        w_cache[i][j] = e1
        return v_cache[i][j]
    end

    is_rna = emap === RNA_ENERGIES
    nn_lut = is_rna ? RNA_NN_LUT : DNA_NN_LUT
    pair_left_idx = _bp_index(bi, Int(code[i + 1]), bj, Int(code[j - 1]))
    pair_left_present = !isnan(nn_lut.dh[pair_left_idx])

    best_e2_e = Inf
    best_kind = 0
    best_i1 = 0
    best_j1 = 0
    v_cells = v_cache.cells
    kends = (searchsortedlast(seq.pos[1], j - 1),
             searchsortedlast(seq.pos[2], j - 1),
             searchsortedlast(seq.pos[3], j - 1),
             searchsortedlast(seq.pos[4], j - 1))
    @inbounds begin
        if i + 1 <= j - 3
            i1 = i + 1
            bi1 = Int(code[i1])
            pos = seq.pos[Int(_comp_code(bi1))]
            kend = kends[Int(_comp_code(bi1))]
            valid_bulge = kend >= 1 && pos[kend] >= i1 + 4
            if valid_bulge
                kstart = searchsortedfirst(pos, i1 + 4)
                has_end = pos[kend] == j - 1
                last = kend - (has_end ? 1 : 0)
                for kk in kstart:last
                    j1 = pos[kk]
                    e2_test_energy = _bulge(seq, i, i1, j, j1, temp, emap)
                    kind = 4
                    e2_test_energy += get_energy(v_cells[_rowbase(n, i1) + j1 - i1 + 1])
                    if e2_test_energy < best_e2_e
                        best_e2_e = e2_test_energy
                        best_kind = kind
                        best_i1 = i1
                        best_j1 = j1
                    end
                end
                if has_end
                    j1 = j - 1
                    e2_test_energy = _stack_internal4(seq, i, i1, j, j1, temp, emap)
                    e2_test_energy += get_energy(v_cells[_rowbase(n, i1) + j1 - i1 + 1])
                    salt_dg = seq.ctx.salt_dg_step
                    salt_dg != 0.0 && (e2_test_energy += salt_dg)
                    if e2_test_energy < best_e2_e
                        best_e2_e = e2_test_energy
                        best_kind = 1
                        best_i1 = i1
                        best_j1 = j1
                    end
                end
            end
        end
    end

    @inbounds for i1 in (i + 2):(j - 3)
        bi1 = Int(code[i1])
        pos = seq.pos[Int(_comp_code(bi1))]
        kend = kends[Int(_comp_code(bi1))]
        kend == 0 && continue
        pk = pos[kend]
        pk < i1 + 4 && continue
        has_end = pk == j - 1
        last = kend - (has_end ? 1 : 0)
        vbase = _rowbase(n, i1) - i1 + 1
        if !pair_left_present
            ipos = seq.inner_pos
            istart = ipos[i1]
            istop = ipos[i1 + 1] - 1
            ilast = istart > istop ? istart - 1 : searchsortedlast(ipos, j - 2, istart, istop, Base.Order.Forward)
            if is_rna
                ctx = seq.ctx
                ci = bi
                cj = bj
                p1 = _rna_pair_idx_code(ci, cj)
                q2 = _rna_pair_idx_code(cj, ci)
                outer_closure = _is_au_gu_code(ci, cj) ? ctx.closure_e : 0.0
                outer_mm_other = _rna_mm_other_code(Int(code[i + 1]), Int(code[j - 1]), ctx)
                outer_mm23 = _rna_mm_2x3_code(ci, cj, Int(code[i + 1]), Int(code[j - 1]), ctx)
                for kk in istart:ilast
                    j1 = ipos[kk]
                    v_e = get_energy(v_cells[vbase + j1])
                    (!isfinite(v_e)) && continue
                    e2_test_energy = _internal_loop_rna_code_inner(
                        seq.code, ctx, i, i1, j, j1, temp, emap,
                        i1 - i - 1, j - j1 - 1, p1, q2,
                        outer_closure, outer_mm_other, outer_mm23)
                    e2_test_energy += v_e
                    if e2_test_energy < best_e2_e
                        best_e2_e = e2_test_energy
                        best_kind = 2
                        best_i1 = i1
                        best_j1 = j1
                    end
                end
            else
                for kk in istart:ilast
                    j1 = ipos[kk]
                    v_e = get_energy(v_cells[vbase + j1])
                    (!isfinite(v_e)) && continue
                    e2_test_energy = _internal_loop(seq, i, i1, j, j1, temp, emap)
                    e2_test_energy += v_e
                    if e2_test_energy < best_e2_e
                        best_e2_e = e2_test_energy
                        best_kind = 2
                        best_i1 = i1
                        best_j1 = j1
                    end
                end
            end
        end
        if has_end
            j1 = j - 1
            e2_test_energy = _bulge(seq, i, i1, j, j1, temp, emap)
            e2_test_energy += get_energy(v_cells[vbase + j1])
            if e2_test_energy < best_e2_e
                best_e2_e = e2_test_energy
                best_kind = 3
                best_i1 = i1
                best_j1 = j1
            end
        end
    end
    best12 = 1
    best12_e = e1_energy
    if best_kind != 0 && best_e2_e < best12_e
        best12 = 2
        best12_e = best_e2_e
    end

    if !isolated_outer || i == 1 || j == n
        branches_buf = _acquire_branch_buf!(seq.scratch)
        best_e3_e = Inf
        best_e3_k = 0
        best_e3_unpaired::Int = 0
        mb_a = seq.ctx.mb_a
        mb_b = seq.ctx.mb_b
        mb_c = seq.ctx.mb_c
        mb_strain = seq.ctx.mb_strain
        ma, mb, mc, md = is_rna ? (0.0, 0.0, 0.0, 0.0) : emap.MULTIBRANCH
        @inbounds for k in (i + 1):(j - 2)
            left = w_cache[i + 1][k]
            right = w_cache[k + 1][j - 1]
            if !isfinite(get_energy(left)) || !isfinite(get_energy(right)) ||
               _dp_empty(left) || _dp_empty(right)
                continue
            end
            if _dp_single(left) && _dp_single(right)
                i1, j1 = Int(_dp_a(left)), Int(_dp_b(left))
                i2, j2 = Int(_dp_a(right)), Int(_dp_b(right))
                ul1 = i1 - j - 1
                ur1 = i2 - j1 - 1
                de1 = ur1 != 0 ? _stack_internal4(seq, i1 - 1, i1, j1 + 1, j1, temp, emap) : 0.0
                e_sum = de1
                unpaired = ur1
                asym_sum = abs(ul1 - ur1)
                e_sum += get_energy(w_cache[i1][j1])
                ul2 = i2 - j1 - 1
                ur2 = j - j2 - 1
                if ul2 != 0 && ur2 != 0
                    de2 = _stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap)
                elseif ur2 != 0
                    de2 = _stack(seq, -1, i2, j2 + 1, j2, temp, emap)
                    if ur2 == 1
                        de2 = min(_stack(seq, i, -1, j, j - 1, temp, emap), de2)
                    end
                else
                    de2 = 0.0
                end
                e_sum += de2
                unpaired += ur2
                asym_sum += abs(ul2 - ur2)
                e_sum += get_energy(w_cache[i2][j2])
                ul3 = j - j2 - 1
                ur3 = i1 - i - 1
                if ul3 != 0 && ur3 != 0
                    de3 = _stack_internal4(seq, i - 1, i, j + 1, j, temp, emap)
                elseif ur3 != 0
                    de3 = _stack(seq, i, i + 1, j, -1, temp, emap)
                    if ur3 == 1
                        de3 = min(_stack(seq, i1 - 1, i1, -1, j1, temp, emap), de3)
                    end
                else
                    de3 = 0.0
                end
                e_sum += de3
                unpaired += ur3
                asym_sum += abs(ul3 - ur3)
                if is_rna
                    avg_asym = min(2.0, asym_sum / 3)
                    e_mb = mb_a + avg_asym * mb_b + 3 * mb_c
                    if unpaired < 2
                        e_mb += mb_strain
                    end
                else
                    e_mb = unpaired == 0 ? ma + md : ma + 3 * mb + mc * unpaired
                end
                e = e_mb + e_sum
            else
                e, unpaired = _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                                 temp, v_cache, w_cache, emap, true)
            end
            if e < best_e3_e
                best_e3_e = e
                best_e3_k = k
                best_e3_unpaired = unpaired
            end
        end
        if best_e3_k != 0 && best_e3_e < best12_e
            left = w_cache[i + 1][best_e3_k]
            right = w_cache[best_e3_k + 1][j - 1]
            _multi_branch_from!(branches_buf, left, right, seq, i, j,
                                temp, v_cache, w_cache, emap, true)
            e3_count = length(branches_buf) + 1
            store = v_cache.store
            off = length(store.branches) + 1
            append!(store.branches, branches_buf)
            e3 = _dp_branch_state(best_e3_e, BIFURCATION,
                                  (best_e3_unpaired, e3_count), off, length(branches_buf))
            _release_branch_buf!(seq.scratch)
            return v_cache[i][j] = e3
        end
        _release_branch_buf!(seq.scratch)
    end

    if best12 == 2
        if best_kind == 1
            kind = (i > 1 && j == n) || (i == 1 && j < n) ? STACK_DE : STACK
            detail = (_pair_detail_code(s, i, best_i1, j, best_j1), 0)
        elseif best_kind == 2
            loop_size_left = best_i1 - i
            loop_size_right = j - best_j1
            if loop_size_left == 2 && loop_size_right == 2
                kind = STACK
                detail = _segment_detail_code(s, i, best_i1, j, best_j1)
            else
                kind = INTERIOR_LOOP
                detail = (loop_size_left, loop_size_right)
            end
        elseif best_kind == 3
            kind = BULGE
            detail = (best_i1 - i, 0)
        else
            kind = BULGE
            detail = (j - best_j1, 0)
        end
        return v_cache[i][j] = DPState(best_e2_e, kind, detail, best_i1, best_j1)
    end

    return v_cache[i][j] = DPState(e1_energy, HAIRPIN, (_pair_detail_code(s, i, i + 1, j, j - 1), 0))
end

"""
Calculate a multi-branch energy penalty using a linear formula.

From Jaeger, Turner, and Zuker, 1989.
Found to be better than logarithmic in Ward, et al. 2017.

Args:
    seq: The sequence being folded (uppercase).
    i: The left starting index.
    k: The mid-point in the search.
    j: The right ending index.
    temp: Folding temp in Kelvin.
    v_cache: Cache of energies where V(i,j) bond. Stores `DPState`.
    w_cache: Cache of min energy of substructures between W(i,j). Stores `DPState`.
    emap: Map to DNA/RNA energies (`Energies` struct).
    helix: Whether this multibranch is enclosed by a helix (V(i,j) forms a base pair).

Returns:
    DPState: A multi-branch compact DP state.
"""
function _add_branch!(branches, s::DPState, seq, temp, v_cache, w_cache, emap)
    if !isfinite(get_energy(s)) || _dp_empty(s)
        return
    end
    if _dp_single(s)
        push!(branches, (Int(_dp_a(s)), Int(_dp_b(s))))
        return
    end
    store = w_cache.store
    off = Int(_dp_a(s))
    len = Int(_dp_b(s))
    @inbounds for k in 0:(len - 1)
        i1, j1 = store.branches[off + k]
        sub_struct = w_cache[i1][j1]
        if sub_struct === STRUCT_DEFAULT
            sub_struct = _w!(seq, i1, j1, temp, v_cache, w_cache, emap)
        end
        _add_branch!(branches, sub_struct, seq, temp, v_cache, w_cache, emap)
    end
    return
end

function _multi_branch_from!(branches::Vector{Tuple{Int,Int}}, left::DPState, right::DPState,
                             seq::SeqData, i, j, temp, v_cache, w_cache, emap, helix)::Tuple{Float64,Int}
    empty!(branches)
    if !isfinite(get_energy(left)) || !isfinite(get_energy(right))
        return (Inf, 0)
    end

    if _dp_single(left)
        push!(branches, (Int(_dp_a(left)), Int(_dp_b(left))))
    else
        _add_branch!(branches, left, seq, temp, v_cache, w_cache, emap)
    end
    if _dp_single(right)
        push!(branches, (Int(_dp_a(right)), Int(_dp_b(right))))
    else
        _add_branch!(branches, right, seq, temp, v_cache, w_cache, emap)
    end

    if length(branches) < 2
        return (Inf, 0)
    end

    if helix
        push!(branches, (i, j))
    end

    branches_count = length(branches)
    unpaired = 0
    asym_sum = 0
    e_sum = 0.0

    loop_count = helix ? branches_count : branches_count - 1
    @inbounds for index in 1:loop_count
        i2, j2 = branches[index]
        prev_idx = index == 1 ? branches_count : index - 1
        next_idx = index == branches_count ? 1 : index + 1
        j1 = branches[prev_idx][2]
        i3, j3 = branches[next_idx]

        unpaired_left = 0
        unpaired_right = 0
        de = 0.0
        is_enclosing = helix && (index == branches_count)
        next_is_enclosing = helix && (index == branches_count - 1)

        if next_is_enclosing
            unpaired_left = i2 - j1 - 1
            unpaired_right = j3 - j2 - 1

            if unpaired_left != 0 && unpaired_right != 0
                de = _stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap)
            elseif unpaired_right != 0
                de = _stack(seq, -1, i2, j2 + 1, j2, temp, emap)
                if unpaired_right == 1
                    de = min(_stack(seq, i3, -1, j3, j3 - 1, temp, emap), de)
                end
            end
        elseif is_enclosing
            unpaired_left = j2 - j1 - 1
            unpaired_right = i3 - i2 - 1

            if unpaired_left != 0 && unpaired_right != 0
                de = _stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap)
            elseif unpaired_right != 0
                de = _stack(seq, i2, i2 + 1, j2, -1, temp, emap)
                if unpaired_right == 1
                    de = min(_stack(seq, i3 - 1, i3, -1, j3, temp, emap), de)
                end
            end
        else
            unpaired_left = i2 - j1 - 1
            unpaired_right = i3 - j2 - 1

            if unpaired_left != 0 && unpaired_right != 0
                de = _stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap)
            elseif unpaired_right != 0
                de = _stack(seq, -1, i2, j2 + 1, j2, temp, emap)
                if unpaired_right == 1
                    de = min(_stack_internal4(seq, i2 - 1, i2, j2 + 1, j2, temp, emap), de)
                end
            end
        end

        e_sum += de
        unpaired += unpaired_right
        asym_sum += abs(unpaired_left - unpaired_right)

        if !is_enclosing
            bs = w_cache[i2][j2]
            if bs === STRUCT_DEFAULT
                bs = _w!(seq, i2, j2, temp, v_cache, w_cache, emap)
            end
            e_sum += get_energy(bs)
        end
    end
    if !helix
        @inbounds i2, j2 = branches[branches_count]
        if !((i2 == i) && (j2 == j))
            bs = w_cache[i2][j2]
            if bs === STRUCT_DEFAULT
                bs = _w!(seq, i2, j2, temp, v_cache, w_cache, emap)
            end
            e_sum += get_energy(bs)
        end
    end

    if emap === RNA_ENERGIES
        avg_asym = min(2.0, asym_sum / branches_count)
        e_multibranch = seq.ctx.mb_a + avg_asym * seq.ctx.mb_b + branches_count * seq.ctx.mb_c
        if branches_count == 3 && unpaired < 2
            e_multibranch += seq.ctx.mb_strain
        end
    else
        a, b, c, d = emap.MULTIBRANCH
        e_multibranch = unpaired == 0 ? a + d : a + b * length(branches) + c * unpaired
    end
    e = e_multibranch + e_sum

    if helix
        pop!(branches)
    end

    return (e, unpaired)
end

function _multi_branch_raw!(branches::Vector{Tuple{Int,Int}}, seq::SeqData, i, k, j,
                             temp, v_cache, w_cache, emap, helix)::Tuple{Float64,Int}
    left = helix ?
        _w!(seq, i + 1, k, temp, v_cache, w_cache, emap) :
        _w!(seq, i, k, temp, v_cache, w_cache, emap)
    right = helix ?
        _w!(seq, k + 1, j - 1, temp, v_cache, w_cache, emap) :
        _w!(seq, k + 1, j, temp, v_cache, w_cache, emap)
    return _multi_branch_from!(branches, left, right, seq, i, j, temp,
                               v_cache, w_cache, emap, helix)
end

function _multi_branch(seq, i, k, j, temp, v_cache, w_cache, emap, helix=false)::DPState
    branches = Tuple{Int,Int}[]
    e, unpaired = _multi_branch_raw!(branches, seq, i, k, j, temp, v_cache, w_cache, emap, helix)
    isfinite(e) || return STRUCT_NULL
    branches_count = length(branches) + (helix ? 1 : 0)
    store = w_cache.store
    off = length(store.branches) + 1
    append!(store.branches, branches)
    return _dp_branch_state(e, BIFURCATION, (unpaired, branches_count), off, length(branches))
end

"""Return the first output pair of traceback after shifting through W ties."""
@inline function _traceback_root_pair(i, j, w_cache)
    store = w_cache.store
    s_w = w_cache[i][j]
    if get_kind(s_w) !== HAIRPIN
        while _dp_equal(store, w_cache[i + 1][j], s_w)
            i += 1
        end
        while _dp_equal(store, w_cache[i][j - 1], s_w)
            j -= 1
        end
    end
    return (i, j)
end

function _traceback_energy_accum(acc::Float64, i, j, v_cache, w_cache)::Float64
    store = w_cache.store
    s_w = w_cache[i][j]
    if get_kind(s_w) !== HAIRPIN
        while _dp_equal(store, w_cache[i + 1][j], s_w)
            i += 1
        end
        while _dp_equal(store, w_cache[i][j - 1], s_w)
            j -= 1
        end
    end
    prev = 0.0
    have_prev = false
    while true
        s_v = v_cache[i][j]
        if _dp_has_branches(s_w)
            s_v = s_w
        end
        cur = get_energy(s_v)
        if have_prev
            acc += round(prev - cur, digits=1)
        end
        prev = cur
        have_prev = true

        if _dp_has_branches(s_v)
            base = round(prev, digits=1)
            off = Int(_dp_a(s_v))
            len = Int(_dp_b(s_v))
            e_sum = 0.0
            @inbounds for k in 0:(len - 1)
                i1, j1 = store.branches[off + k]
                bi, bj = _traceback_root_pair(i1, j1, w_cache)
                e_sum += get_energy(w_cache[bi][bj])
            end
            corrected = round(base - e_sum, digits=1)
            acc += corrected
            @inbounds for k in 0:(len - 1)
                i1, j1 = store.branches[off + k]
                acc = _traceback_energy_accum(acc, i1, j1, v_cache, w_cache)
            end
            return acc
        end
        if get_kind(s_v) !== BIFURCATION && _dp_a(s_v) != 0
            i, j = Int(_dp_a(s_v)), Int(_dp_b(s_v))
            continue
        end
        return acc + round(prev, digits=1)
    end
end

"""Energy-only traceback over compact DP states.

Returns the exact rounded-energy sum of `_traceback(i, j, v_cache, w_cache)`
without allocating the public `FoldElement` list, plus the root pair of the
branch for multibranch energy correction.
"""
function _traceback_energy_sum(i, j, v_cache, w_cache)::Tuple{Float64,Int,Int}
    root_i, root_j = _traceback_root_pair(i, j, w_cache)
    total = _traceback_energy_accum(0.0, i, j, v_cache, w_cache)
    return (total, root_i, root_j)
end

"""
Traceback thru the V(i,j) and W(i,j) caches to find the structure.

For each step, get to the lowest energy W(i,j) within that block.
Store the structure in W(i,j).
Inc i and j.
If the next structure is viable according to V(i,j), store as well.
Repeat.

Args:
    i: The leftmost index to start searching in.
    j: The rightmost index to start searching in.
    v_cache: Cache of energies where i and j bond. Stores `DPState`.
    w_cache: Cache of energies/sub-structures between or with i and j. Stores `DPState`.

Returns:
    Vector{FoldElement}: A list of structures in the final secondary structure.
"""
function _traceback( i, j, v_cache, w_cache)::Vector{FoldElement}
    store = w_cache.store
    s_w = w_cache[i][j]
    if get_kind(s_w) !== HAIRPIN
        while _dp_equal(store, w_cache[i + 1][j], s_w)
            i += 1
        end
        while _dp_equal(store, w_cache[i][j - 1], s_w)
            j -= 1
        end
    end

    structs::Vector{FoldElement} = FoldElement[]
    while true
        s_v = v_cache[i][j]

        if _dp_has_branches(s_w)
            s_v = s_w
        end

        push!(structs, FoldElement(get_energy(s_v), get_kind(s_v), [(i, j)], _dp_detail_int(s_v)))

        if _dp_has_branches(s_v)
            e_sum = 0.0
            structs = _trackback_energy(structs)
            branches = FoldElement[]
            off = Int(_dp_a(s_v))
            len = Int(_dp_b(s_v))
            @inbounds for k in 0:(len - 1)
                i1, j1 = store.branches[off + k]
                tb = _traceback(i1, j1, v_cache, w_cache)
                if !isempty(tb) && !isempty(tb[1].pairs)
                    i2, j2 = tb[1].pairs[1]
                    e_sum += get_energy(w_cache[i2][j2])
                    append!(branches, tb)
                end
            end
            last_struct = last(structs)
            corrected_energy = round(last_struct.energy - e_sum, digits=1)
            structs[end] = FoldElement(corrected_energy, last_struct.kind,
                                       collect(last_struct.pairs), last_struct._detail)
            return vcat(structs, branches)
        end

        if get_kind(s_v) !== BIFURCATION && _dp_a(s_v) != 0
            i, j = Int(_dp_a(s_v)), Int(_dp_b(s_v))
            continue
        end

        return _trackback_energy(structs)
    end
end

"""
Add energy to each structure, based on how it's W(i,j) differs from the one after.

Args:
    structs: The structures for whom energy is being calculated.

Returns:
    Vector{FoldElement}: Structures in the folded DNA with energy.
"""
function _trackback_energy(structs)::Vector{FoldElement}
    n = length(structs)
    structs_e = Vector{FoldElement}(undef, n)

    @inbounds for (i, str) in enumerate(structs)
        e_next = i == n ? 0.0 : structs[i+1].energy
        e_corrected = round(str.energy - e_next, digits=1)
        corrected_struct = FoldElement(e_corrected, str.kind, copy(str.pairs), str._detail)
        structs_e[i] = corrected_struct
    end

    return structs_e
end
