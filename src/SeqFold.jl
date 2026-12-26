module SeqFold

"""
    SeqFold

Dependency-free nucleic-acid folding and melting-temperature calculations using
nearest-neighbour thermodynamics (Turner 2004 for RNA, SantaLucia & Hicks 2004
for DNA).

Exported API: [`tm`](@ref), [`MeltingConditions`](@ref), [`fold`](@ref),
[`dg`](@ref), [`dot_bracket`](@ref), [`tm_batch`](@ref),
[`dg_batch`](@ref), [`fold_batch`](@ref).

Public API: [`FoldResult`](@ref), [`FoldElement`](@ref), [`batch!`](@ref),
[`complement`](@ref), [`revcomp`](@ref), [`gc_content`](@ref),
[`tm_cache`](@ref), [`gc_cache`](@ref), [`dg_cache`](@ref),
[`AbstractBatchWorkspace`](@ref), [`TmWorkspace`](@ref),
[`FoldWorkspace`](@ref).

Documentation: https://phlaster.github.io/SeqFold.jl/

$(isnothing(get(ENV, "CI", nothing)) ? ("\nLocal path: $(pathof(SeqFold))") : "")
"""
SeqFold

export tm, MeltingConditions
export dg, fold, dot_bracket
export tm_batch, dg_batch, fold_batch

public FoldElement, FoldResult, FoldElementKind
public STACK, STACK_DE, HAIRPIN, BULGE, INTERIOR_LOOP, BIFURCATION, ISOLATED
public get_energy, get_kind, get_pairs, get_detail, get_sequence, get_elements
public get_seq1_conc, get_seq2_conc, get_na, get_k, get_tris, get_mg, get_dntps
public get_conditions, get_overhangs, get_temp, get_molecule, get_salt
public set_temp!, set_molecule!, set_salt!
public batch!
public complement, revcomp, gc_content
public tm_cache, gc_cache, dg_cache
public AbstractBatchWorkspace, TmWorkspace, FoldWorkspace


include("utils.jl")
include("types.jl")
include("rna_internal_tables.jl")
include("rna.jl")
include("dna.jl")
include("lookups.jl")
include("tm.jl")
include("fold_context.jl")
include("fold_energy.jl")
include("fold_dp.jl")
include("fold.jl")
include("batch.jl")

end
