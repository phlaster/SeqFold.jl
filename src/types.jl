const Comp = Dict{Char, Char}
const MultiBranch = NTuple{4, Float64}
const BpEnergy = Dict{String, Tuple{Float64, Float64}}
const LoopEnergy = NTuple{30, Tuple{Float64, Float64}}

mutable struct Energies
    BULGE_LOOPS::LoopEnergy
    COMPLEMENT::Comp
    DE::BpEnergy
    HAIRPIN_LOOPS::LoopEnergy
    MULTIBRANCH::MultiBranch
    INTERNAL_LOOPS::LoopEnergy
    INTERNAL_MM::BpEnergy
    NN::BpEnergy
    TERMINAL_MM::BpEnergy
    TRI_TETRA_LOOPS::BpEnergy
    SPECIAL_HAIRPIN_LOOPS::BpEnergy

    function Energies(
        bulge_loops::LoopEnergy,
        complement::Comp,
        de::BpEnergy,
        hairpin_loops::LoopEnergy,
        multibranch::MultiBranch,
        internal_loops::LoopEnergy,
        internal_mm::BpEnergy,
        nn::BpEnergy,
        terminal_mm::BpEnergy,
        tri_tetra_loops::BpEnergy=BpEnergy(),
        special_hairpin_loops::BpEnergy=BpEnergy()
    )
        return new(
            bulge_loops,
            complement,
            de,
            hairpin_loops,
            multibranch,
            internal_loops,
            internal_mm,
            nn,
            terminal_mm,
            tri_tetra_loops,
            special_hairpin_loops
        )
    end
end

"""
    FoldElementKind

Compact kind tag for a [`FoldElement`](@ref): `STACK`, `STACK_DE`, `HAIRPIN`,
`BULGE`, `INTERIOR_LOOP`, `BIFURCATION` or `ISOLATED`.
"""
@enum FoldElementKind::UInt8 begin
    STACK
    STACK_DE
    HAIRPIN
    BULGE
    INTERIOR_LOOP
    BIFURCATION
    ISOLATED
end

"""
    FoldElement(energy, kind, pairs, _detail)

Represents one structural element of a predicted nucleic acid secondary
structure (hairpin, stack, bulge, interior loop or multibranch loop).

A `FoldElement` is immutable and stores no display strings: `kind`, `pairs`,
`_detail` and, for stacked/hairpin elements, a packed code of the closing bases
are enough for `show` to render a human-readable description on demand.

# Fields

- `energy::Float64`: free-energy contribution (kcal/mol) of this element.
  `-Inf` marks an uninitialized/default element; `Inf` a null candidate.
- `kind::FoldElementKind`: compact element kind (`STACK`, `STACK_DE`,
  `HAIRPIN`, `BULGE`, `INTERIOR_LOOP`, `BIFURCATION`, `ISOLATED`).
- `pairs::Vector{Tuple{Int,Int}}`: base-pair indices `(i, j)` involved in this
  element (one pair for simple motifs, several stems for a multibranch loop).
- `_detail::NTuple{2,Int}`: compact numeric details (implementation metadata: packed closing bases for
  stacks/hairpins, loop sizes for loops, unpaired+helices for bifurcations).

# Examples

```jldoctest
julia> s1 = SeqFold.FoldElement() # Default, uninitialized
   0    0   -Inf

julia> s2 = SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)])
   2    7   -3.2  HAIRPIN

julia> s3 = SeqFold.FoldElement(5.1, SeqFold.BIFURCATION, [(1, 10), (15, 20), (25, 30)], (2, 3))
   1   10    5.1  BIFURCATION:2n/3h

julia> isvalid(s1) # Check if element is valid (finite energy)
false

julia> isvalid(s2)
true

julia> s2 == SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)])
true
```

# Notes
Constructors do not validate pair indices or `_detail`; inspect fields directly
and use `isvalid(st)` to check validity. The struct binding is immutable, but
`pairs` is a `Vector` and can be mutated; treat it as read-only because it is
used by `show` and `dot_bracket`.

# See also

[`fold`](@ref), [`dg`](@ref), [`dot_bracket`](@ref)
"""
struct FoldElement
    energy::Float64
    kind::FoldElementKind
    pairs::Vector{Tuple{Int, Int}}
    _detail::NTuple{2, Int}
end

FoldElement(energy::Float64 = -Inf) = FoldElement(energy, ISOLATED, Tuple{Int, Int}[], (0, 0))
FoldElement(energy::Float64, kind::FoldElementKind, pairs::Vector{Tuple{Int, Int}}) =
    FoldElement(energy, kind, pairs, (0, 0))

Base.:(==)(a::FoldElement, b::FoldElement) =
    a.energy == b.energy && a.kind == b.kind &&
    a.pairs == b.pairs && a._detail == b._detail

"""
    isvalid(st::FoldElement) -> Bool

Return `true` when `st` has a finite energy. Default `-Inf` elements, null
`Inf` elements and `NaN` placeholders are invalid.
"""
Base.isvalid(st::FoldElement) = isfinite(st.energy)

@inline with_pairs(st::FoldElement, pairs::Vector{Tuple{Int, Int}}) =
    FoldElement(st.energy, st.kind, pairs, st._detail)

"""
    FoldResult

Result of [`fold`](@ref): the normalized `sequence` and its optimal
`elements`. The result supports `length`, indexing, iteration and `eachindex`.
The struct binding is immutable, but `elements` is a mutable `Vector`; treat it
as read-only because mutating it changes subsequent `dg(result)` and
`dot_bracket(result)` calls. Construct a new `FoldResult` when a modified
result is needed.
"""
struct FoldResult
    sequence::String
    elements::Vector{FoldElement}
end

Base.:(==)(a::FoldResult, b::FoldResult) =
    a.sequence == b.sequence && a.elements == b.elements
Base.eltype(::Type{FoldResult}) = FoldElement
Base.IteratorSize(::Type{FoldResult}) = Base.HasLength()
Base.IteratorEltype(::Type{FoldResult}) = Base.HasEltype()
Base.length(r::FoldResult) = length(r.elements)
Base.eachindex(r::FoldResult) = eachindex(r.elements)
Base.getindex(r::FoldResult, i::Integer) = r.elements[i]
Base.iterate(r::FoldResult, state...) = iterate(r.elements, state...)
Base.firstindex(r::FoldResult) = firstindex(r.elements)
Base.lastindex(r::FoldResult) = lastindex(r.elements)

function Base.show(io::IO, r::FoldResult)
    print(io, "FoldResult(", repr(r.sequence), ", ", length(r.elements), " elements)")
end

const _PACKED_BASES = ('?', 'A', 'C', 'G', 'T', 'U')

@inline function _packed_base(c::AbstractChar)::Int
    return c == 'A' ? 1 : c == 'C' ? 2 : c == 'G' ? 3 : c == 'T' ? 4 : c == 'U' ? 5 : 0
end

@inline function _base_at(ss, k)::Int
    n = lastindex(ss)
    return 1 <= k <= n ? _packed_base(ss[k]) : 0
end

@inline function _pair_detail_code(s, i, i1, j, j1)::Int
    ss = _seqstring(s)
    return _base_at(ss, i) | (_base_at(ss, i1) << 3) |
           (_base_at(ss, j) << 6) | (_base_at(ss, j1) << 9)
end

@inline function _segment_detail_code(s, i, i1, j, j1)::NTuple{2,Int}
    ss = _seqstring(s)
    len = i1 - i + 1
    code = 0
    @inbounds for k in 0:(len - 1)
        code |= _base_at(ss, i + k) << (3 * k)
        code |= _base_at(ss, j - k) << (3 * (len + k))
    end
    return (code, len)
end

@inline _unpacked_base(code::Int, shift::Int) = _PACKED_BASES[((code >> shift) & 0x7) + 1]

function _fold_element_description(st::FoldElement)::String
    kind = st.kind
    if kind === STACK || kind === STACK_DE || kind === HAIRPIN
        prefix = kind === STACK ? "STACK" : kind === STACK_DE ? "STACK_DE" : "HAIRPIN"
        code = st._detail[1]
        len = st._detail[2]
        if kind === STACK && len > 0
            left = String([_unpacked_base(code, 3 * k) for k in 0:(len - 1)])
            right = String([_unpacked_base(code, 3 * (len + k)) for k in 0:(len - 1)])
            return string(prefix, ':', left, '/', right)
        end
        code == 0 && return prefix
        return string(prefix, ':', _unpacked_base(code, 0), _unpacked_base(code, 3),
                      '/', _unpacked_base(code, 6), _unpacked_base(code, 9))
    elseif kind === BULGE
        return string("BULGE:", st._detail[1])
    elseif kind === INTERIOR_LOOP
        return string("INTERIOR_LOOP:", st._detail[1], '/', st._detail[2])
    elseif kind === BIFURCATION
        return string("BIFURCATION:", st._detail[1], 'n', '/', st._detail[2], 'h')
    else
        return kind === ISOLATED ? "" : string(kind)
    end
end

function _fmt_energy(e::Float64)
    isfinite(e) || return string(e)
    if abs(e) < 1e15
        tenths = round(Int64, e * 10)
        sign = (tenths < 0 || (tenths == 0 && signbit(e))) ? "-" : ""
        a = abs(tenths)
        return string(sign, div(a, 10), ".", mod(a, 10))
    end
    return string(round(e, digits = 1))
end

function Base.show(io::IO, st::FoldElement)
    pairs_list = st.pairs
    i, j = isempty(pairs_list) ? (0, 0) : first(pairs_list)
    print(io,
          lpad(i, 4), ' ',
          lpad(j, 4), ' ',
          lpad(_fmt_energy(st.energy), 6), "  ",
          rpad(_fold_element_description(st), 15))
end


struct DPState
    energy::Float64
    detail::NTuple{2, Int32}
    a::Int32
    b::Int32
    kind::FoldElementKind
end

@inline _dp_detail(d::NTuple{2, <:Integer}) = (Int32(d[1]), Int32(d[2]))
DPState(energy::Float64 = -Inf) =
    DPState(energy, (Int32(0), Int32(0)), Int32(0), Int32(0), ISOLATED)
DPState(energy::Float64, kind::FoldElementKind, detail::NTuple{2, <:Integer}) =
    DPState(energy, _dp_detail(detail), Int32(0), Int32(0), kind)
DPState(energy::Float64, kind::FoldElementKind, detail::NTuple{2, <:Integer},
        i::Integer, j::Integer) =
    DPState(energy, _dp_detail(detail), Int32(i), Int32(j), kind)
@inline _dp_branch_state(energy::Float64, kind::FoldElementKind,
                         detail::NTuple{2, <:Integer}, off::Integer, len::Integer) =
    DPState(energy, _dp_detail(detail), Int32(off), Int32(len), kind)

@inline get_energy(st::DPState) = getfield(st, :energy)
@inline get_kind(st::DPState) = getfield(st, :kind)
@inline get_detail(st::DPState) = getfield(st, :detail)
@inline _dp_a(st::DPState) = getfield(st, :a)
@inline _dp_b(st::DPState) = getfield(st, :b)

Base.:(==)(a::DPState, b::DPState) =
    get_energy(a) == get_energy(b) && get_kind(a) == get_kind(b) &&
    get_detail(a) == get_detail(b) && _dp_a(a) == _dp_a(b) && _dp_b(a) == _dp_b(b)
Base.isvalid(st::DPState) = isfinite(get_energy(st))

@inline _dp_single(st::DPState) = get_kind(st) !== BIFURCATION && _dp_a(st) != 0
@inline _dp_empty(st::DPState) = get_kind(st) !== BIFURCATION && _dp_a(st) == 0
@inline _dp_has_branches(st::DPState) = get_kind(st) === BIFURCATION && _dp_b(st) > 1

mutable struct DPStore
    branches::Vector{Tuple{Int, Int}}
end
DPStore() = DPStore(Tuple{Int, Int}[])

struct DPCache
    n::Int
    cells::Vector{DPState}
    store::DPStore
end

struct DPRow
    cache::DPCache
    i::Int
    base::Int
end

@inline _rowbase(n::Int, i::Int) = div((i - 1) * (2 * n - i + 2), 2)
@inline function _tri_index(n::Int, i::Int, j::Int)::Int
    return _rowbase(n, i) + (j - i + 1)
end
@inline Base.getindex(c::DPCache, i::Int) = DPRow(c, i, _rowbase(c.n, i))
Base.@propagate_inbounds function Base.getindex(r::DPRow, j::Int)
    return r.cache.cells[r.base + j - r.i + 1]
end
Base.@propagate_inbounds function Base.setindex!(r::DPRow, v::DPState, j::Int)
    r.cache.cells[r.base + j - r.i + 1] = v
    return v
end
Base.@propagate_inbounds function Base.getindex(c::DPCache, i::Int, j::Int)
    return c.cells[_tri_index(c.n, i, j)]
end
Base.@propagate_inbounds function Base.setindex!(c::DPCache, v::DPState, i::Int, j::Int)
    c.cells[_tri_index(c.n, i, j)] = v
    return v
end
Base.size(c::DPCache) = (c.n, c.n)

const STRUCT_DEFAULT = DPState(-Inf)
const STRUCT_NULL = DPState(Inf)
const Structs = Vector{Vector{DPState}}

function _new_caches(n::Int)
    store = DPStore()
    len = div(n * (n + 1), 2)
    return DPCache(n, fill(STRUCT_DEFAULT, len), store),
           DPCache(n, fill(STRUCT_DEFAULT, len), store)
end


"""
    AbstractIonConditions

Abstract supertype for ionic buffer/salt condition specifications used by
[`MeltingConditions`](@ref) and [`FoldingConditions`](@ref). Concrete subtypes
own their fields; shared helper functions operate on this interface.
"""
abstract type AbstractIonConditions end

"""
    FoldingConditions(; Na=0.0, K=0.0, Tris=0.0, Mg=0.0, dNTPs=0.0)
    FoldingConditions(Na, K, Tris, Mg, dNTPs)

Ionic conditions for `fold`/`dg`: concentrations are in mM. Unlike
[`MeltingConditions`](@ref) it has no duplex strand-concentration fields,
because folding applies to a single strand. At least one cation (`Na`, `K`,
`Tris`, or `Mg`) must be positive.
"""
struct FoldingConditions <: AbstractIonConditions
    Na::Float64
    K::Float64
    Tris::Float64
    Mg::Float64
    dNTPs::Float64

    function FoldingConditions(
        Na::Real,
        K::Real,
        Tris::Real,
        Mg::Real,
        dNTPs::Real,
    )
        vals = (Na, K, Tris, Mg, dNTPs)
        if !all(isfinite, vals) || !all(>=(0.0), vals)
            throw(DomainError(vals, "Concentrations must be finite and non-negative"))
        end
        if isapprox(Mg, 0.0, atol=1e-4) && isapprox(Na + K + Tris, 0.0, atol=1e-4)
            throw(ArgumentError("No cations for folding conditions (Mg=$(Mg), Na=$(Na), K=$(K), Tris=$(Tris))"))
        end
        new(Float64(Na), Float64(K), Float64(Tris), Float64(Mg), Float64(dNTPs))
    end
end

FoldingConditions(; Na=0.0, K=0.0, Tris=0.0, Mg=0.0, dNTPs=0.0) =
    FoldingConditions(Na, K, Tris, Mg, dNTPs)
FoldingConditions(nt::NamedTuple) =
    FoldingConditions(nt.Na, nt.K, nt.Tris, nt.Mg, nt.dNTPs)

function FoldingConditions(base::FoldingConditions; kwargs...)
    fields = fieldnames(FoldingConditions)
    vals = [getfield(base, f) for f in fields]
    for (k, v) in pairs(kwargs)
        idx = findfirst(f -> string(f) == string(k), fields)
        isnothing(idx) && throw(ArgumentError("Unknown condition parameter: $k"))
        vals[idx] = v
    end
    return FoldingConditions(vals...)
end

@inline _monovalent_mM(c::AbstractIonConditions) = c.Na + c.K + c.Tris / 2.0

@inline function _free_mg_M(c::AbstractIonConditions)
    mg = c.Mg * 1e-3
    c.dNTPs > 0.0 || return mg
    dntps = c.dNTPs * 1e-3
    ka = 3e4
    return (-(ka * dntps - ka * mg + 1.0) +
            sqrt((ka * dntps - ka * mg + 1.0)^2 + 4.0 * ka * mg)) / (2.0 * ka)
end

"""
    MeltingConditions(seq1_conc, seq2_conc, Na, K, Tris, Mg, dNTPs)

Represents buffer conditions for melting temperature calculation.

# Fields and Units
- `seq1_conc`, `seq2_conc`: Sequence concentrations in **nM** (nanomolar)
- `Na`, `K`, `Tris`, `Mg`, `dNTPs`: Buffer component concentrations in **mM** (millimolar)

`dNTPs` is the **total** dNTP concentration (dATP + dTTP + dGTP + dCTP
combined), not the concentration of each dNTP individually. Each dNTP binds
one Mg²⁺ (1:1), so the Owczarzy et al. (2008) free-Mg²⁺ correction treats
the four dNTPs as a single ligand pool with total concentration and one
association constant (`ka = 3·10⁴ M⁻¹`). Standard PCR uses 0.2 mM of *each*
dNTP, i.e. `dNTPs = 0.8` mM total — the value in the `:pcr` preset.

# Throws
- `DomainError`: any concentration is negative.
- `ArgumentError`: both strand concentrations are zero, no cations are present,
  or an unknown override keyword is given.
- `MethodError`: unknown preset name.

## Examples
```jldoctest
julia> MeltingConditions(:pcr)
MeltingConditions (PCR preset)
  • NEB PCR buffer conditions for Taq DNA Polymerase
  • seq1 concentration: 250.0 nM (typical primer concentration)
  • seq2 concentration: 0.0 nM (asymmetric PCR)
  • Mg²⁺: 1.5 mM (optimal for Taq DNA Polymerase per NEB guidelines)
  • K⁺: 50.0 mM
  • Tris: 2.0 mM
  • dNTPs: 0.8 mM (total)

julia> MeltingConditions(:std)
MeltingConditions (standard preset)
  • Standard hybridization buffer
  • seq1 concentration: 25.0 nM
  • seq2 concentration: 25.0 nM
  • Na⁺: 50.0 mM

julia> MeltingConditions(seq1_conc=10,seq2_conc=0,Na=0,K=0,Tris=10,Mg=0,dNTPs=0)
MeltingConditions (custom)
  • seq1 concentration: 10.0 nM
  • seq2 concentration: 0.0 nM
  • Tris: 10.0 mM

julia> MeltingConditions(10,0,0,0,0,5,0)
MeltingConditions (custom)
  • seq1 concentration: 10.0 nM
  • seq2 concentration: 0.0 nM
  • Mg²⁺: 5.0 mM (higher than NEB's recommended 1.5-2.0 mM range)

julia> MeltingConditions(seq1_conc=0,seq2_conc=0,Na=5,K=0,Tris=0,Mg=0,dNTPs=0)
ERROR: ArgumentError: DNA concentration is too low!
[...]

julia> MeltingConditions(seq1_conc=10,seq2_conc=10,Na=0,K=0,Tris=0,Mg=0,dNTPs=0)
ERROR: ArgumentError: No cations for salt correction (Mg=0, Na=0, K=0, Tris=0)
[...]
```

# See also

[`tm`](@ref)
"""
struct MeltingConditions <: AbstractIonConditions
    seq1_conc::Float64
    seq2_conc::Float64
    Na::Float64
    K::Float64
    Tris::Float64
    Mg::Float64
    dNTPs::Float64

    function MeltingConditions(
        seq1_conc::Real,
        seq2_conc::Real,
        Na::Real,
        K::Real,
        Tris::Real,
        Mg::Real,
        dNTPs::Real
    )
        if !all(>=(0.0), (seq1_conc, seq2_conc, Na, K, Tris, Mg, dNTPs))
            throw(DomainError("Negative concentration detected!"))
        end
        if isapprox(seq1_conc+seq2_conc, 0.0, atol=1e-3)
            throw(ArgumentError("DNA concentration is too low!"))
        end
        if isapprox(Mg, 0.0, atol=1e-4) && isapprox((Na + K + Tris), 0.0, atol=1e-4)
            throw(ArgumentError("No cations for salt correction (Mg=$(Mg), Na=$(Na), K=$(K), Tris=$(Tris))"))
        end

        new(
            Float64(seq1_conc),
            Float64(seq2_conc),
            Float64(Na),
            Float64(K),
            Float64(Tris),
            Float64(Mg),
            Float64(dNTPs)
        )
    end
end

MeltingConditions(s::Symbol) = MeltingConditions(Val(s))
MeltingConditions(s::AbstractString) = MeltingConditions(Symbol(s))
MeltingConditions(s::Union{Symbol, AbstractString}; kwargs...) =
    MeltingConditions(MeltingConditions(s); kwargs...)
MeltingConditions(::Val{:pcr}) = PCR_CONDITIONS
MeltingConditions(::Val{:std}) = STD_CONDITIONS
MeltingConditions(t::Tuple{Vararg{Real,7}}) = MeltingConditions(t...)
MeltingConditions(; kwargs...) = MeltingConditions(NamedTuple(kwargs))
function MeltingConditions(nt::NamedTuple)
    MeltingConditions(nt.seq1_conc, nt.seq2_conc, nt.Na, nt.K, nt.Tris, nt.Mg, nt.dNTPs)
end

function MeltingConditions(base::MeltingConditions; kwargs...)
    fields = fieldnames(MeltingConditions)
    vals = [getfield(base, f) for f in fields]

    for (k, v) in pairs(kwargs)
        idx = findfirst(f -> string(f) == string(k), fields)
        if !isnothing(idx)
            vals[idx] = v
        else
            throw(ArgumentError("Unknown condition parameter: $k"))
        end
    end

    return MeltingConditions(vals...)
end

FoldingConditions(mc::MeltingConditions) =
    FoldingConditions(mc.Na, mc.K, mc.Tris, mc.Mg, mc.dNTPs)

const PCR_CONDITIONS = MeltingConditions(
    seq1_conc = 250.0,
    seq2_conc = 0.0,
    Na = 0.0,
    K = 50.0,
    Tris = 2.0,
    Mg = 1.5,
    dNTPs = 0.8
)

const STD_CONDITIONS = MeltingConditions(
    seq1_conc = 25.0,
    seq2_conc = 25.0,
    Na = 50.0,
    K = 0.0,
    Tris = 0.0,
    Mg = 0.0,
    dNTPs = 0.0
)

function Base.show(io::IO, mc::MeltingConditions)
    if mc == PCR_CONDITIONS
        print(io, "MeltingConditions(:pcr)")
    elseif mc == STD_CONDITIONS
        print(io, "MeltingConditions(:std)")
    else
        params = []
        if mc.seq1_conc > 0
            push!(params, "seq1=$(round(mc.seq1_conc, digits=1))nM")
        end
        if mc.Mg > 0
            push!(params, "Mg=$(round(mc.Mg, digits=1))mM")
        end
        if mc.Na > 0
            push!(params, "Na=$(round(mc.Na, digits=1))mM")
        end

        if isempty(params)
            print(io, "MeltingConditions(custom)")
        else
            print(io, "MeltingConditions(", join(params, ","), ")")
        end
    end
end

function Base.show(io::IO, ::MIME"text/plain", mc::MeltingConditions)
    if mc == PCR_CONDITIONS
        print(io, "MeltingConditions (PCR preset)\n")
        print(io, "  • NEB PCR buffer conditions for Taq DNA Polymerase\n")
        print(io, "  • seq1 concentration: 250.0 nM (typical primer concentration)\n")
        print(io, "  • seq2 concentration: 0.0 nM (asymmetric PCR)\n")
        print(io, "  • Mg²⁺: 1.5 mM (optimal for Taq DNA Polymerase per NEB guidelines)\n")
        print(io, "  • K⁺: 50.0 mM\n")
        print(io, "  • Tris: 2.0 mM\n")
        print(io, "  • dNTPs: 0.8 mM (total)")
    elseif mc == STD_CONDITIONS
        print(io, "MeltingConditions (standard preset)\n")
        print(io, "  • Standard hybridization buffer\n")
        print(io, "  • seq1 concentration: 25.0 nM\n")
        print(io, "  • seq2 concentration: 25.0 nM\n")
        print(io, "  • Na⁺: 50.0 mM")
    else
        print(io, "MeltingConditions (custom)\n")
        print(io, "  • seq1 concentration: ", round(mc.seq1_conc, digits=1), " nM\n")
        print(io, "  • seq2 concentration: ", round(mc.seq2_conc, digits=1), " nM")

        if mc.Na > 0
            print(io, "\n  • Na⁺: ", round(mc.Na, digits=1), " mM")
            if isapprox(mc.Na, 50.0, atol=0.1)
                print(io, " (standard hybridization buffer)")
            end
        end
        if mc.K > 0
            print(io, "\n  • K⁺: ", round(mc.K, digits=1), " mM")
            if isapprox(mc.K, 50.0, atol=0.1)
                print(io, " (NEB Taq buffer component)")
            end
        end
        if mc.Tris > 0
            print(io, "\n  • Tris: ", round(mc.Tris, digits=1), " mM")
            if isapprox(mc.Tris, 2.0, atol=0.1)
                print(io, " (NEB Taq buffer component)")
            end
        end
        if mc.Mg > 0
            print(io, "\n  • Mg²⁺: ", round(mc.Mg, digits=1), " mM")
            if 1.5 <= mc.Mg <= 2.0
                print(io, " (optimal for Taq DNA Polymerase per NEB guidelines)")
            elseif mc.Mg > 2.0
                print(io, " (higher than NEB's recommended 1.5-2.0 mM range)")
            end
        end
        if mc.dNTPs > 0
            print(io, "\n  • dNTPs: ", round(mc.dNTPs, digits=1), " mM (total)")
            if isapprox(mc.dNTPs, 0.8, atol=0.05)
                print(io, " (standard PCR: 0.2 mM of each dNTP)")
            end
        end
    end
end

function Base.show(io::IO, fc::FoldingConditions)
    params = String[]
    fc.Na > 0 && push!(params, "Na=$(round(fc.Na, digits=1))mM")
    fc.K > 0 && push!(params, "K=$(round(fc.K, digits=1))mM")
    fc.Tris > 0 && push!(params, "Tris=$(round(fc.Tris, digits=1))mM")
    fc.Mg > 0 && push!(params, "Mg=$(round(fc.Mg, digits=1))mM")
    fc.dNTPs > 0 && push!(params, "dNTPs=$(round(fc.dNTPs, digits=1))mM")
    print(io, "FoldingConditions(", join(params, ", "), ")")
end

function Base.show(io::IO, ::MIME"text/plain", fc::FoldingConditions)
    print(io, "FoldingConditions (custom)\n")
    print(io, "  • Na⁺: ", round(fc.Na, digits=2), " mM\n")
    print(io, "  • K⁺: ", round(fc.K, digits=2), " mM\n")
    print(io, "  • Tris: ", round(fc.Tris, digits=2), " mM\n")
    print(io, "  • Mg²⁺: ", round(fc.Mg, digits=2), " mM\n")
    print(io, "  • dNTPs: ", round(fc.dNTPs, digits=2), " mM (total)")
end
