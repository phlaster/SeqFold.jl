const _TM_DNA_INIT = DNA_ENERGIES.NN["init"]
const _TM_DNA_INIT_AT = DNA_ENERGIES.NN["init_A/T"]
const _TM_DNA_INIT_GC = DNA_ENERGIES.NN["init_G/C"]
const _TM_DNA_SYM = DNA_ENERGIES.NN["sym"]

const _TM_BASE_CODE = let lut = fill(UInt8(0), 256)
    for (ch, code) in (('A', 1), ('C', 2), ('G', 3), ('T', 4),
                       ('a', 1), ('c', 2), ('g', 3), ('t', 4))
        lut[Int(UInt8(ch)) + 1] = UInt8(code)
    end
    lut
end

@inline _tm_code(b::UInt8)::UInt8 = @inbounds _TM_BASE_CODE[Int(b) + 1]
@inline _tm_comp_code(b::UInt8)::UInt8 = b == 0x01 ? 0x04 : b == 0x02 ? 0x03 : b == 0x03 ? 0x02 : 0x01

@inline function _tm_bad_char(b::UInt8)
    ch = uppercase(Char(b))
    throw(ArgumentError("Incorrect character '$ch' in DNA sequence"))
end

struct TmConditionsCache
    mode::UInt8
    logmon::Float64
    logmg::Float64
    a::Float64
    d::Float64
    g::Float64
    k_self::Float64
    k_non::Float64
end

function _prepare_tm_conditions(cond::MeltingConditions)
    Mon = get_na(cond) + get_k(cond) + get_tris(cond) / 2.0
    mg = get_mg(cond) * 1e-3
    mon = Mon * 1e-3
    a, b, c, d, e, f, g = 3.92, -0.911, 6.26, 1.42, -48.2, 52.5, 8.31
    if get_dntps(cond) > 0.0
        dntps = get_dntps(cond) * 1e-3
        ka = 3e4
        mg = (-(ka * dntps - ka * mg + 1.0) + sqrt((ka * dntps - ka * mg + 1.0)^2 + 4.0 * ka * mg)) / (2.0 * ka)
    end
    mode = UInt8(0)
    logmon = 0.0
    logmg = 0.0
    if isapprox(mg, 0.0, atol=1e-7)
        isapprox(mon, 0.0, atol=1e-7) && error("No cations for salt correction")
        mode = UInt8(1)
        logmon = log(mon)
    else
        logmg = log(mg)
        if isapprox(mon, 0.0, atol=1e-7)
            mode = UInt8(2)
        else
            R = sqrt(mg) / mon
            if R < 0.22
                mode = UInt8(1)
                logmon = log(mon)
            else
                if R < 6.0
                    logmon = log(mon)
                    a = 3.92 * (0.843 - 0.352 * sqrt(mon) * logmon)
                    d = 1.42 * (1.279 - 4.03e-3 * logmon - 8.03e-3 * logmon ^ 2)
                    g = 8.31 * (0.486 - 0.258 * logmon + 5.25e-3 * logmon ^ 3)
                end
                mode = UInt8(3)
            end
        end
    end
    k_self = (get_seq1_conc(cond) > 0.0 ? get_seq1_conc(cond) : get_seq2_conc(cond)) * 1e-9 + 1e-15
    k_non = abs((get_seq1_conc(cond) - (get_seq2_conc(cond) / 2.0)) * 1e-9) + 1e-15
    return TmConditionsCache(mode, logmon, logmg, a, d, g, k_self, k_non)
end

function _calc_tm_cached(dh::Float64, ds::Float64, gc::Float64, seq_len::Int,
                         cache::TmConditionsCache; selfcomp::Bool=false)::Float64
    corr = if cache.mode == UInt8(1)
        (4.29 * gc - 3.95) * 1e-5 * cache.logmon + 9.4e-6 * cache.logmon ^ 2
    else
        (
            cache.a
            + (-0.911) * cache.logmg
            + gc * (6.26 + cache.d * cache.logmg)
            + inv(2.0 * (seq_len - 1)) * (-48.2 + 52.5 * cache.logmg + cache.g * cache.logmg ^ 2)
        ) * 1e-5
    end
    k = selfcomp ? cache.k_self : cache.k_non
    inv_est = (ds + 1.9872 * log(k)) / (dh * 1000.0)
    est = inv(inv_est + corr) - 273.15
    return round(max(est, -273.2), digits=1)
end

@inline function _tm_pair_value(idx::Int, terminal::Bool)
    if terminal
        dh = @inbounds DNA_TMM_LUT.dh[idx]
        isnan(dh) || return dh, @inbounds DNA_TMM_LUT.ds[idx]
    end
    dh = @inbounds DNA_NN_LUT.dh[idx]
    isnan(dh) || return dh, @inbounds DNA_NN_LUT.ds[idx]
    dh = @inbounds DNA_IMM_LUT.dh[idx]
    isnan(dh) || return dh, @inbounds DNA_IMM_LUT.ds[idx]
    return 0.0, 0.0
end

function _tm_add_pairs(dh::Float64, ds::Float64, seq1::String, seq2::String, n::Int)
    cu1 = codeunits(seq1)
    cu2 = codeunits(seq2)
    @inbounds begin
        if n == 2
            b1 = Int(_tm_code(cu1[1])); b2 = Int(_tm_code(cu1[2]))
            b3 = Int(_tm_code(cu2[1])); b4 = Int(_tm_code(cu2[2]))
            ph, ps = _tm_pair_value(_bp_index(b1, b2, b3, b4), true)
            dh += ph; ds += ps
        else
            b1 = Int(_tm_code(cu1[1])); b2 = Int(_tm_code(cu1[2]))
            b3 = Int(_tm_code(cu2[1])); b4 = Int(_tm_code(cu2[2]))
            ph, ps = _tm_pair_value(_bp_index(b1, b2, b3, b4), true)
            dh += ph; ds += ps
            for i in 2:(n - 2)
                b1 = Int(_tm_code(cu1[i])); b2 = Int(_tm_code(cu1[i + 1]))
                b3 = Int(_tm_code(cu2[i])); b4 = Int(_tm_code(cu2[i + 1]))
                ph, ps = _tm_pair_value(_bp_index(b1, b2, b3, b4), false)
                dh += ph; ds += ps
            end
            i = n - 1
            b1 = Int(_tm_code(cu1[i])); b2 = Int(_tm_code(cu1[i + 1]))
            b3 = Int(_tm_code(cu2[i])); b4 = Int(_tm_code(cu2[i + 1]))
            ph, ps = _tm_pair_value(_bp_index(b1, b2, b3, b4), true)
            dh += ph; ds += ps
        end
    end
    return dh, ds
end

function _tm_add_pairs_single(dh::Float64, ds::Float64, seq::String, n::Int)
    cu = codeunits(seq)
    @inbounds begin
        if n == 2
            b1 = _tm_code(cu[1]); b2 = _tm_code(cu[2])
            ph, ps = _tm_pair_value(_bp_index(Int(b1), Int(b2), Int(_tm_comp_code(b1)), Int(_tm_comp_code(b2))), true)
            dh += ph; ds += ps
        else
            b1 = _tm_code(cu[1]); b2 = _tm_code(cu[2])
            ph, ps = _tm_pair_value(_bp_index(Int(b1), Int(b2), Int(_tm_comp_code(b1)), Int(_tm_comp_code(b2))), true)
            dh += ph; ds += ps
            for i in 2:(n - 2)
                b1 = _tm_code(cu[i]); b2 = _tm_code(cu[i + 1])
                ph, ps = _tm_pair_value(_bp_index(Int(b1), Int(b2), Int(_tm_comp_code(b1)), Int(_tm_comp_code(b2))), false)
                dh += ph; ds += ps
            end
            i = n - 1
            b1 = _tm_code(cu[i]); b2 = _tm_code(cu[i + 1])
            ph, ps = _tm_pair_value(_bp_index(Int(b1), Int(b2), Int(_tm_comp_code(b1)), Int(_tm_comp_code(b2))), true)
            dh += ph; ds += ps
        end
    end
    return dh, ds
end

@inline function _tm_dangle_value(idx::Int)
    dh = @inbounds DNA_DE_LUT.dh[idx]
    isnan(dh) && error("missing dangling-end energy entry")
    return dh, @inbounds DNA_DE_LUT.ds[idx]
end

function _tm_add_pairs_codes(dh::Float64, ds::Float64, top::Vector{UInt8},
                             bot::Vector{UInt8}, lo::Int, n::Int)
    @inbounds begin
        if n == 2
            i = lo
            ph, ps = _tm_pair_value(
                _bp_index(Int(top[i]), Int(top[i + 1]), Int(bot[i]), Int(bot[i + 1])), true)
            dh += ph; ds += ps
        else
            i = lo
            ph, ps = _tm_pair_value(
                _bp_index(Int(top[i]), Int(top[i + 1]), Int(bot[i]), Int(bot[i + 1])), true)
            dh += ph; ds += ps
            for i in (lo + 1):(lo + n - 3)
                ph, ps = _tm_pair_value(
                    _bp_index(Int(top[i]), Int(top[i + 1]), Int(bot[i]), Int(bot[i + 1])), false)
                dh += ph; ds += ps
            end
            i = lo + n - 2
            ph, ps = _tm_pair_value(
                _bp_index(Int(top[i]), Int(top[i + 1]), Int(bot[i]), Int(bot[i + 1])), true)
            dh += ph; ds += ps
        end
    end
    return dh, ds
end

function _tm_gapped_codes(seq1::AbstractString, seq2::AbstractString)
    n1 = length(seq1)
    n2 = length(seq2)
    n1 < 2 && throw(ArgumentError("Sequences lengths have to be at least 2bp"))
    n1 == n2 || throw(DimensionMismatch("Length mismatch between sequences: $n1 vs $n2"))
    s1 = String(seq1)
    s2 = String(seq2)
    (ncodeunits(s1) == n1 && ncodeunits(s2) == n2) ||
        throw(ArgumentError("Overhang alignment requires ASCII DNA sequences and '.' gaps"))
    cu1 = codeunits(s1)
    cu2 = codeunits(s2)
    top = Vector{UInt8}(undef, n1)
    bot = Vector{UInt8}(undef, n2)
    @inbounds for i in 1:n1
        b1 = cu1[i] == UInt8('.') ? UInt8(0) : _tm_code(cu1[i])
        b1 == 0 && cu1[i] != UInt8('.') && _tm_bad_char(cu1[i])
        b2 = cu2[i] == UInt8('.') ? UInt8(0) : _tm_code(cu2[i])
        b2 == 0 && cu2[i] != UInt8('.') && _tm_bad_char(cu2[i])
        (b1 == 0 && b2 == 0) &&
            throw(ArgumentError("A gap column cannot have '.' in both sequences"))
        top[i] = b1
        bot[i] = b2
    end
    return top, bot
end

function _tm_overhang_layout(top::Vector{UInt8}, bot::Vector{UInt8}, lo::Int, hi::Int;
                             strict::Bool=false)
    p = 0
    q = 0
    @inbounds for k in lo:hi
        if top[k] != 0 && bot[k] != 0
            p == 0 && (p = k)
            q = k
        end
    end
    if p == 0
        strict && throw(ArgumentError("No base pairs in aligned duplex"))
        return nothing
    end
    core_len = q - p + 1
    if core_len < 2
        strict && throw(ArgumentError("Paired duplex region must be at least 2bp"))
        return nothing
    end
    @inbounds for k in p:q
        if top[k] == 0 || bot[k] == 0
            strict && throw(ArgumentError("Gaps are only allowed at terminal overhang positions"))
            return nothing
        end
    end
    left_strand = 0
    if p > lo
        @inbounds for k in lo:(p - 1)
            t = top[k]; b = bot[k]
            if (t != 0) == (b != 0)
                strict && throw(ArgumentError("Invalid terminal overhang alignment"))
                return nothing
            end
            s = t != 0 ? 1 : 2
            if left_strand == 0
                left_strand = s
            elseif left_strand != s
                strict && throw(ArgumentError("Only one strand may have a terminal overhang at each end"))
                return nothing
            end
        end
    end
    right_strand = 0
    if q < hi
        @inbounds for k in (q + 1):hi
            t = top[k]; b = bot[k]
            if (t != 0) == (b != 0)
                strict && throw(ArgumentError("Invalid terminal overhang alignment"))
                return nothing
            end
            s = t != 0 ? 1 : 2
            if right_strand == 0
                right_strand = s
            elseif right_strand != s
                strict && throw(ArgumentError("Only one strand may have a terminal overhang at each end"))
                return nothing
            end
        end
    end
    return (p, q, core_len)
end

function _tm_overhang_thermo(top::Vector{UInt8}, bot::Vector{UInt8},
                             p::Int, q::Int, core_len::Int, lo::Int, hi::Int)
    dh, ds = _TM_DNA_INIT
    c_first = @inbounds top[p]
    c_last = @inbounds top[q]
    init_at = Int(c_first == 0x01 || c_first == 0x04) +
              Int(c_last == 0x01 || c_last == 0x04)
    init_gc = 2 - init_at
    dh += init_at * _TM_DNA_INIT_AT[1] + init_gc * _TM_DNA_INIT_GC[1]
    ds += init_at * _TM_DNA_INIT_AT[2] + init_gc * _TM_DNA_INIT_GC[2]
    dh, ds = _tm_add_pairs_codes(dh, ds, top, bot, p, core_len)

    if p > lo
        @inbounds if top[p - 1] != 0
            idx = _bp_index(Int(top[p - 1]), Int(top[p]), 0, Int(bot[p]))
        else
            idx = _bp_index(0, Int(top[p]), Int(bot[p - 1]), Int(bot[p]))
        end
        h, s = _tm_dangle_value(idx)
        dh += h; ds += s
    end
    if q < hi
        @inbounds if top[q + 1] != 0
            idx = _bp_index(Int(top[q]), Int(top[q + 1]), Int(bot[q]), 0)
        else
            idx = _bp_index(Int(top[q]), 0, Int(bot[q]), Int(bot[q + 1]))
        end
        h, s = _tm_dangle_value(idx)
        dh += h; ds += s
    end

    sc = true
    @inbounds for k in 1:core_len
        if top[p + core_len - k] != bot[p + k - 1]
            sc = false
            break
        end
    end
    if sc
        dh += _TM_DNA_SYM[1]
        ds += _TM_DNA_SYM[2]
    end

    gc_count = 0
    @inbounds for k in p:q
        b = top[k]
        if b == 0x02 || b == 0x03
            gc_count += 1
        end
    end
    return dh, ds, gc_count / core_len, core_len, sc
end

function _tm_overhang_with_conditions(seq1::AbstractString, seq2::AbstractString,
                                      cache::TmConditionsCache)
    top, bot = _tm_gapped_codes(seq1, seq2)
    p, q, core_len = _tm_overhang_layout(top, bot, 1, length(top); strict=true)
    dh, ds, gc, n, sc = _tm_overhang_thermo(top, bot, p, q, core_len, 1, length(top))
    return _calc_tm_cached(dh, ds, gc, n, cache; selfcomp=sc)
end

function _tm_cache_overhang(seq1::AbstractString, seq2::AbstractString, cond::MeltingConditions)
    top, bot = _tm_gapped_codes(seq1, seq2)
    _tm_overhang_layout(top, bot, 1, length(top); strict=true)
    n = length(top)
    cache = fill(NaN64, n, n)
    cond_cache = _prepare_tm_conditions(cond)
    @inbounds for L in 2:n
        for i in 1:(n - L + 1)
            j = i + L - 1
            layout = _tm_overhang_layout(top, bot, i, j; strict=false)
            layout === nothing && continue
            p, q, core_len = layout
            dh, ds, gc, clen, sc = _tm_overhang_thermo(top, bot, p, q, core_len, i, j)
            cache[i, j] = _calc_tm_cached(dh, ds, gc, clen, cond_cache; selfcomp=sc)
        end
    end
    return cache
end

function _parse_tm_seq(seq::AbstractString; count_gc::Bool=true)
    n = length(seq)
    n < 2 && throw(ArgumentError("Sequences lengths have to be at least 2bp"))
    if ncodeunits(seq) != n
        u, n2, gc, _ = _parse_input(seq; is_dna=true)
        return u, n2, count_gc ? gc : 0
    end
    st = seq isa String ? seq : String(seq)
    cu = codeunits(st)
    gc = 0
    @inbounds for i in 1:n
        b = _tm_code(cu[i])
        b == 0 && _tm_bad_char(cu[i])
        if count_gc && (b == UInt8(2) || b == UInt8(3))
            gc += 1
        end
    end
    return st, n, gc
end

function _parse_tm_pair(seq1::AbstractString, seq2::AbstractString)
    s1, n1, gc = _parse_tm_seq(seq1; count_gc=true)
    n2 = length(seq2)
    n2 < 2 && throw(ArgumentError("Sequences lengths have to be at least 2bp"))
    if ncodeunits(seq2) != n2
        s2, n2p, _, _ = _parse_input(seq2; is_dna=true)
        n1 == n2p || throw(DimensionMismatch("Length mismatch between sequences: $n1 vs $n2p"))
        sc = _is_self_complementary(s1, s2)
        return s1, s2, n1, gc, sc
    end
    st2 = seq2 isa String ? seq2 : String(seq2)
    cu1 = codeunits(s1)
    cu2 = codeunits(st2)
    sc = n1 == n2
    @inbounds for i in 1:n2
        b = _tm_code(cu2[i])
        b == 0 && _tm_bad_char(cu2[i])
        if sc && _tm_code(cu1[n1 + 1 - i]) != b
            sc = false
        end
    end
    n1 == n2 || throw(DimensionMismatch("Length mismatch between sequences: $n1 vs $n2"))
    return s1, st2, n1, gc, sc
end

function _parse_tm_single(seq::AbstractString)
    n = length(seq)
    if ncodeunits(seq) != n
        throw(ErrorException("Some characters in $seq occupy >1 codeunits. ASCII characters only!"))
    end
    n < 2 && throw(ArgumentError("Sequences lengths have to be at least 2bp"))
    st = seq isa String ? seq : String(seq)
    cu = codeunits(st)
    gc = 0
    sc = true
    @inbounds for i in 1:n
        b = _tm_code(cu[i])
        b == 0 && _tm_bad_char(cu[i])
        if b == UInt8(2) || b == UInt8(3)
            gc += 1
        end
        if sc && b != _tm_comp_code(_tm_code(cu[n + 1 - i]))
            sc = false
        end
    end
    return st, n, gc, sc
end

"""
    tm(seq1, seq2; conditions=:pcr, overhangs=false, kwargs...) -> Float64
    tm(seq; conditions=:pcr, kwargs...)  -> Float64

Calculate melting temperature (Tm °C) for DNA duplex formation using nearest-neighbor thermodynamics.

# Arguments
- `seq1::AbstractString`: DNA sequence (top strand, 5′→3′);
- `seq2::AbstractString`: Another DNA sequence, aligned with `seq1` (bottom strand,
  same index alignment; for a perfectly paired duplex this is the same-order
  complement of `seq1`);
- `overhangs::Bool=false`: opt-in terminal dangling-end support for Bommarito
  et al. (2000). With `overhangs=true`, `seq1` and `seq2` must still have equal
  string length, with `.` used only as a terminal gap in one strand (for
  example `tm("AAAGC", ".TTCG"; overhangs=true)` is a top 5′ dangling `A`).
  Only the dangling nucleotide adjacent to the terminal base pair contributes;
  extra overhang bases are ignored and both-end terms are additive. Default
  `overhangs=false` keeps the strict equal-length contract and
  `DimensionMismatch` for unequal inputs;
- `seq::AbstractString`: Single DNA sequence to be matched with its exact complement;
- `conditions`: Buffer conditions specification (see below);
- `kwargs...`: Additional parameters to override preset conditions in place.

# Conditions Specification
The `conditions` parameter can be:
- `:pcr` (default) or `:std`: Use preset conditions (as a `Symbol` or a `String`, `"pcr"`/`"std"`, for juliacall/JuliaCall callers);
- `MeltingConditions` object: Custom conditions (for more info see: [`MeltingConditions`](@ref));
- `NTuple{7, Float64}`: `(seq1_conc, seq2_conc, Na, K, Tris, Mg, dNTPs)`;
- `NamedTuple` with condition fields.

# Examples
```jldoctest
julia> tm("GGGGGG")
12.3

julia> tm("GGGGGG", conditions=:pcr)
12.3

julia> tm("GGGGGG", Mg=10)
22.9

julia> tm("GGGGGG", conditions=:std)
2.6

julia> tm("GGGGGG", conditions=:std, Na=100)
5.1

julia> tm("GGGGGG", conditions=MeltingConditions(150, 150, 20, 0, 0, 10, 0))
16.8

julia> tm("ACCCCC", "GGGGGG")
3.0
```
# Implementation
The calculation uses nearest-neighbor thermodynamic parameters from related literature (follow links below to see sources),
accounting for initialization terms, nearest-neighbor pairs, and terminal mismatches when present.

Self-complementary duplexes (where `seq1 == reverse(seq2)`, i.e. the sequence is
its own reverse complement) are detected automatically: the symmetry entropy
correction from SantaLucia & Hicks 2004 (Table 1, `sym` term) is applied and the
concentration term uses `seq1_conc` only, following the Biopython `Tm_NN`
`selfcomp` convention. A single mismatch breaks the symmetry, so nearly
self-complementary sequences are instead treated as ordinary mismatch duplexes.

# See also
[`MeltingConditions`](@ref)
"""
function tm(seq1::AbstractString, seq2::AbstractString; conditions=:pcr, overhangs::Bool=false, kwargs...)
    base_cond = MeltingConditions(conditions)
    cond = isempty(kwargs) ? base_cond : MeltingConditions(base_cond; kwargs...)
    cache = _prepare_tm_conditions(cond)
    return overhangs ? _tm_overhang_with_conditions(seq1, seq2, cache) :
                       _tm_with_conditions(seq1, seq2, cache)
end

function _tm_with_conditions(seq1::AbstractString, seq2::AbstractString, cond::MeltingConditions)
    return _tm_with_conditions(seq1, seq2, _prepare_tm_conditions(cond))
end

function _tm_with_conditions(seq1::AbstractString, seq2::AbstractString, cache::TmConditionsCache)
    s1, s2, seq_len, gc_count, selfcomp = _parse_tm_pair(seq1, seq2)
    gc = gc_count / seq_len
    dh, ds = _TM_DNA_INIT
    c_first = _tm_code(codeunit(s1, 1))
    c_last = _tm_code(codeunit(s1, seq_len))
    init_at = Int(c_first == UInt8(1) || c_first == UInt8(4)) +
              Int(c_last == UInt8(1) || c_last == UInt8(4))
    init_gc = 2 - init_at
    init_at_h, init_at_s = _TM_DNA_INIT_AT
    init_gc_h, init_gc_s = _TM_DNA_INIT_GC
    dh += init_at * init_at_h + init_gc * init_gc_h
    ds += init_at * init_at_s + init_gc * init_gc_s
    dh, ds = _tm_add_pairs(dh, ds, s1, s2, seq_len)
    if selfcomp
        sym_h, sym_s = _TM_DNA_SYM
        dh += sym_h; ds += sym_s
    end
    return _calc_tm_cached(dh, ds, gc, seq_len, cache; selfcomp=selfcomp)
end

function _tm_with_conditions_single(seq::AbstractString, cache::TmConditionsCache)
    s, seq_len, gc_count, selfcomp = _parse_tm_single(seq)
    gc = gc_count / seq_len
    dh, ds = _TM_DNA_INIT
    c_first = _tm_code(codeunit(s, 1))
    c_last = _tm_code(codeunit(s, seq_len))
    init_at = Int(c_first == UInt8(1) || c_first == UInt8(4)) +
              Int(c_last == UInt8(1) || c_last == UInt8(4))
    init_gc = 2 - init_at
    init_at_h, init_at_s = _TM_DNA_INIT_AT
    init_gc_h, init_gc_s = _TM_DNA_INIT_GC
    dh += init_at * init_at_h + init_gc * init_gc_h
    ds += init_at * init_at_s + init_gc * init_gc_s
    dh, ds = _tm_add_pairs_single(dh, ds, s, seq_len)
    if selfcomp
        sym_h, sym_s = _TM_DNA_SYM
        dh += sym_h; ds += sym_s
    end
    return _calc_tm_cached(dh, ds, gc, seq_len, cache; selfcomp=selfcomp)
end

function tm(seq::AbstractString; conditions=:pcr, kwargs...)
    base_cond = MeltingConditions(conditions)
    cond = isempty(kwargs) ? base_cond : MeltingConditions(base_cond; kwargs...)
    return _tm_with_conditions_single(seq, _prepare_tm_conditions(cond))
end

# True iff the duplex `seq1`/`seq2` is self-complementary, i.e. `seq1 == reverse(seq2)`
# (the two strands carry the same 5'->3' sequence). Allocation-free, O(n).
function _is_self_complementary(seq1::AbstractString, seq2::AbstractString)::Bool
    n = length(seq1)
    @inbounds for k in 1:n
        seq1[k] == seq2[n + 1 - k] || return false
    end
    return true
end


"""
    SeqFold.tm_cache(seq1, seq2; conditions=:pcr, overhangs=false, kwargs...) -> Matrix{Float64}
    SeqFold.tm_cache(seq; conditions=:pcr, kwargs...) -> Matrix{Float64}

Compute a matrix of melting temperatures for all possible subsequences of a DNA sequence pair.

# Arguments
- `seq1::AbstractString`: DNA sequence (top strand, 5′→3′);
- `seq2::AbstractString`: Another DNA sequence aligned with `seq1`; same length
  requirement and alignment convention as `tm`. With `overhangs=true`, terminal
  `.` gaps are accepted and matrix entries are computed for every valid aligned
  subsequence; invalid slices remain `NaN`;
- `overhangs::Bool=false`: opt-in terminal dangling-end support
  (Bommarito et al., 2000), same semantics as [`tm`](@ref);
- `seq::AbstractString`: Single DNA sequence to be matched with its exact complement;
- `conditions`: Buffer conditions specification (see `tm` docstrings);
- `kwargs...`: Additional parameters to override preset conditions in place.

# Returns
A `Matrix{Float64}` where element `[i, j]` contains the melting temperature (in °C) of the subsequence
from position `i` to position `j`, inclusive. Elements where `j < i` contain `NaN` as they represent
invalid ranges, and single-nucleotide subsequences also have `NaN` as they don't have meaningful Tm values.

# Examples
```jldoctest
julia> SeqFold.tm_cache("ATCC")
4×4 Matrix{Float64}:
 NaN  -215.3   -98.8   -52.3
 NaN   NaN    -164.3   -86.5
 NaN   NaN     NaN    -139.4
 NaN   NaN     NaN     NaN

julia> SeqFold.tm_cache("AAGC", "TTCG")
4×4 Matrix{Float64}:
 NaN  -205.8   -98.1   -44.2
 NaN   NaN    -169.2   -77.1
 NaN   NaN     NaN    -125.0
 NaN   NaN     NaN     NaN

julia> SeqFold.tm_cache("AAGC", "TTCG"; conditions=:std)
4×4 Matrix{Float64}:
 NaN  -213.1  -109.3   -55.6
 NaN   NaN    -177.9   -88.1
 NaN   NaN     NaN    -129.9
 NaN   NaN     NaN     NaN
```

# Implementation
The function uses dynamic programming to build a cache of Tm values for all subsequences.
The algorithm has `O(n²)` time and space complexity, where `n` is the sequence length.
This approach avoids redundant calculations when multiple Tm values for different subsequences are needed.

# See also
[`tm`](@ref), [`SeqFold.gc_cache`](@ref), [`SeqFold.dg_cache`](@ref)
"""
function tm_cache(seq1::AbstractString, seq2::AbstractString; conditions=:pcr, overhangs::Bool=false, kwargs...)::Matrix{Float64}
    base_cond = MeltingConditions(conditions)
    cond = isempty(kwargs) ? base_cond : MeltingConditions(base_cond; kwargs...)
    overhangs && return _tm_cache_overhang(seq1, seq2, cond)
    seq1, seq2, n, _ = _parse_input(seq1, seq2)

    # selfcomp[i, j]: subsequence seq1[i:j] == reverse(seq2[i:j]); DP over length,
    # O(n^2) time and space, matching the cache construction below.
    selfcomp = falses(n, n)
    @inbounds for L in 1:n
        for i in 1:(n - L + 1)
            j = i + L - 1
            selfcomp[i, j] = seq1[i] == seq2[j] && seq1[j] == seq2[i] &&
                             (L <= 2 || selfcomp[i + 1, j - 1])
        end
    end

    sym_h, sym_s = DNA_ENERGIES.NN["sym"]
    base_dh, base_ds = DNA_ENERGIES.NN["init"]
    init_at_h, init_at_s = DNA_ENERGIES.NN["init_A/T"]
    init_gc_h, init_gc_s = DNA_ENERGIES.NN["init_G/C"]
    
    term_pair_h = zeros(Float64, n-1)
    term_pair_s = zeros(Float64, n-1)
    non_term_pair_h = zeros(Float64, n-1)
    non_term_pair_s = zeros(Float64, n-1)
    
    @inbounds for k in 1:(n-1)
        pair = string(seq1[k], seq1[k+1], '/', seq2[k], seq2[k+1])
        
        if haskey(DNA_ENERGIES.NN, pair)
            non_term_pair_h[k], non_term_pair_s[k] = DNA_ENERGIES.NN[pair]
        elseif haskey(DNA_ENERGIES.INTERNAL_MM, pair)
            non_term_pair_h[k], non_term_pair_s[k] = DNA_ENERGIES.INTERNAL_MM[pair]
        else
            non_term_pair_h[k], non_term_pair_s[k] = 0.0, 0.0
        end
        
        if haskey(DNA_ENERGIES.TERMINAL_MM, pair)
            term_pair_h[k], term_pair_s[k] = DNA_ENERGIES.TERMINAL_MM[pair]
        else
            term_pair_h[k], term_pair_s[k] = non_term_pair_h[k], non_term_pair_s[k]
        end
    end
    
    prefix_non_term_h = zeros(Float64, n)
    prefix_non_term_s = zeros(Float64, n)
    
    @inbounds for k in 2:n
        prefix_non_term_h[k] = prefix_non_term_h[k-1] + non_term_pair_h[k-1]
        prefix_non_term_s[k] = prefix_non_term_s[k-1] + non_term_pair_s[k-1]
    end
    
    gc_matrix = gc_cache(seq1)
    
    cache = fill(NaN64, n, n)
    
    @inbounds for L in 2:n
        for i in 1:(n - L + 1)
            j = i + L - 1
            
            init = string(seq1[i], seq1[j])
            init_at = count(c -> c in "AT", init)
            init_gc = count(c -> c in "GC", init)
            dh = base_dh + init_at * init_at_h + init_gc * init_gc_h
            ds = base_ds + init_at * init_at_s + init_gc * init_gc_s
            
            dh += prefix_non_term_h[j] - prefix_non_term_h[i]
            ds += prefix_non_term_s[j] - prefix_non_term_s[i]
            
            dh += term_pair_h[i] - non_term_pair_h[i]
            ds += term_pair_s[i] - non_term_pair_s[i]
            
            if L > 2
                dh += term_pair_h[j-1] - non_term_pair_h[j-1]
                ds += term_pair_s[j-1] - non_term_pair_s[j-1]
            end
            
            if selfcomp[i, j]
                dh += sym_h
                ds += sym_s
            end

            gc = gc_matrix[i, j]
            cache[i, j] = _calc_tm(dh, ds, gc, L, cond; selfcomp=selfcomp[i, j])
        end
    end
    
    return cache
end

function tm_cache(seq::AbstractString; conditions=:pcr, kwargs...)::Matrix{Float64}
    tm_cache(seq, complement(seq); conditions=conditions, kwargs...)
end

"""
    SeqFold.gc_cache(seq) -> Matrix{Float64}

Compute a matrix of GC scores for all possible subsequences of a DNA sequence.

The resulting matrix has element `[i, j]` representing the GC score
of the DNA subsequence from position `i` to position `j`. This cache enables efficient
GC ratio calculations for various subsequences without redundant computations.

# Arguments
- `seq::AbstractString`: The DNA sequence to analyze

# Returns
A `Matrix{Float64}` where element `[i, j]` contains the GC ratio of the subsequence from position `i` to `j`.
Elements where `j < i` contain `NaN` as they represent invalid ranges.

# Examples
```jldoctest
julia> SeqFold.gc_cache("GGAA")
4×4 Matrix{Float64}:
   1.0    1.0    0.666667  0.5
 NaN      1.0    0.5       0.333333
 NaN    NaN      0.0       0.0
 NaN    NaN    NaN         0.0

julia> SeqFold.gc_cache("GAAA")
4×4 Matrix{Float64}:
   1.0    0.5    0.333333  0.25
 NaN      0.0    0.0       0.0
 NaN    NaN      0.0       0.0
 NaN    NaN    NaN         0.0

julia> SeqFold.gc_cache("ATA")
3×3 Matrix{Float64}:
   0.0    0.0  0.0
 NaN      0.0  0.0
 NaN    NaN    0.0
```

# See also
[`SeqFold.tm_cache`](@ref), [`tm`](@ref), [`SeqFold.dg_cache`](@ref)
"""
function gc_cache(seq::AbstractString)::Matrix{Float64}
    n = length(seq)
    prefix = zeros(Int, n+1)
    @inbounds @simd for i in 1:n
        prefix[i+1] = prefix[i] + (seq[i] in "GC" ? 1 : 0)
    end
    
    M = fill(NaN64, n, n)
    
    @inbounds @simd for i in 1:n
        for j in i:n
            len = j - i + 1
            gc_count = prefix[j+1] - prefix[i]
            M[i, j] = gc_count / len
        end
    end
    
    return M
end

function _calc_tm(
    dh::Float64,
    ds::Float64,
    gc::Float64,
    seq_len::Int,
    cond::MeltingConditions;
    selfcomp::Bool=false
    )::Float64

    # salt correction for deltaS
    # copied-pasted from Bio.SeqUtils' use of a decision tree by:
    # Owczarzy et al. (2008), Biochemistry 4 7: 5336-5353
    Mon = get_na(cond) + get_k(cond) + get_tris(cond) / 2.0
    mg = get_mg(cond) * 1e-3 # Lowercase ions (mg, mon, dntps) are molar
    mon = Mon * 1e-3
    
    # coefficients to a multi-variate from the paper
    a, b, c, d, e, f, g = 3.92, -0.911, 6.26, 1.42, -48.2, 52.5, 8.31
    
    if get_dntps(cond) > 0.0
        dntps = get_dntps(cond) * 1e-3
        ka = 3e4 # Dissociation constant for Mg:dNTP
        # Free Mg2+ calculation:
        mg = (-(ka * dntps - ka * mg + 1.0) + sqrt((ka * dntps - ka * mg + 1.0)^2 + 4.0 * ka * mg)) / (2.0 * ka)
    end
    
    if isapprox(mg, 0.0, atol=1e-7)
        if isapprox(mon, 0.0, atol=1e-7)
            error("No cations for salt correction")
        end
        corr = (4.29 * gc - 3.95) * 1e-5 * log(mon) + 9.4e-6 * log(mon)^2
    else
        if isapprox(mon, 0.0, atol=1e-7)
            # Use defaults as if R is large
            corr = (
                a
                + b * log(mg)
                + gc * (c + d * log(mg))
                + (inv(2.0 * (seq_len - 1))) * (e + f * log(mg) + g * log(mg) ^ 2)
            ) * 1e-5
        else
            R = sqrt(mg) / mon
            if R < 0.22
                corr = (4.29 * gc - 3.95) * 1e-5 * log(mon) + 9.4e-6 * log(mon) ^ 2
            else
                if R < 6.0
                    a = 3.92 * (0.843 - 0.352 * sqrt(mon) * log(mon))
                    d = 1.42 * (1.279 - 4.03e-3 * log(mon) - 8.03e-3 * log(mon) ^ 2)
                    g = 8.31 * (0.486 - 0.258 * log(mon) + 5.25e-3 * log(mon) ^ 3)
                end
                corr = (
                    a
                    + b * log(mg)
                    + gc * (c + d * log(mg))
                    + (inv(2.0 * (seq_len - 1))) * (e + f * log(mg) + g * log(mg) ^ 2)
                ) * 1e-5
            end
        end
    end
    
    # tm with concentration consideration; for self-complementary duplexes the
    # two strands are one species, so only seq1_conc enters (Biopython
    # `selfcomp` convention; fall back to seq2_conc if seq1_conc is zero)
    k = if selfcomp
        (get_seq1_conc(cond) > 0.0 ? get_seq1_conc(cond) : get_seq2_conc(cond)) * 1e-9 + 1e-15
    else
        abs((get_seq1_conc(cond) - (get_seq2_conc(cond) / 2.0)) * 1e-9) + 1e-15
    end
    R_const = 1.9872
    inv_est = (ds + R_const * log(k)) / (dh * 1000.0)

    # add in salt correction
    est = inv(inv_est + corr) - 273.15
    
    return round(max(est, -273.2), digits=1)
end
