# Compact base-pair lookup tables for hot DP paths.
# Tables store (ΔH, ΔS) indexed by four base codes (A=1,C=2,G=3,T/U=4,dot=0)
# in the order used by SeqFold pair keys: `XY/ZW` -> (X, Y, Z, W).

@inline function _base4(c::AbstractChar)::Int
    if c == 'A'
        return 1
    elseif c == 'C'
        return 2
    elseif c == 'G'
        return 3
    elseif c == 'U' || c == 'T'
        return 4
    else
        return 0
    end
end

struct BpLookup
    dh::Vector{Float64}
    ds::Vector{Float64}
end

function _make_bp_lookup(table::Dict{String,Tuple{Float64,Float64}})
    dh = fill(NaN, 625)
    ds = zeros(625)
    for (k, v) in table
        length(k) == 5 || continue
        k[3] == '/' || continue
        c1 = _base4(k[1]); c2 = _base4(k[2]); c3 = _base4(k[4]); c4 = _base4(k[5])
        # skip keys with unexpected characters (e.g. init / reverse-symbol aliases)
        ((c1 == 0 && k[1] != '.') || (c2 == 0 && k[2] != '.') ||
         (c3 == 0 && k[4] != '.') || (c4 == 0 && k[5] != '.')) && continue
        idx = (((c1 * 5 + c2) * 5 + c3) * 5 + c4) + 1
        dh[idx] = v[1]
        ds[idx] = v[2]
    end
    return BpLookup(dh, ds)
end

@inline function _bp_index(c1::Int, c2::Int, c3::Int, c4::Int)::Int
    return (((c1 * 5 + c2) * 5 + c3) * 5 + c4) + 1
end

const DNA_NN_LUT = _make_bp_lookup(DNA_ENERGIES.NN)
const DNA_TMM_LUT = _make_bp_lookup(DNA_ENERGIES.TERMINAL_MM)
const DNA_IMM_LUT = _make_bp_lookup(DNA_ENERGIES.INTERNAL_MM)
const DNA_DE_LUT = _make_bp_lookup(DNA_ENERGIES.DE)
const RNA_NN_LUT = _make_bp_lookup(RNA_ENERGIES.NN)
const RNA_TMM_LUT = _make_bp_lookup(RNA_ENERGIES.TERMINAL_MM)
const RNA_IMM_LUT = _make_bp_lookup(RNA_ENERGIES.INTERNAL_MM)
const RNA_DE_LUT = _make_bp_lookup(RNA_ENERGIES.DE)
