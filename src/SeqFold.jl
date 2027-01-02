module SeqFold

"""
    SeqFold

Dependency-free nucleic-acid folding and melting-temperature calculations using
nearest-neighbour thermodynamics (Turner 2004 for RNA, SantaLucia & Hicks 2004
for DNA).

Exported API: [`tm`](@ref), [`MeltingConditions`](@ref), [`FoldingConditions`](@ref),
[`fold`](@ref), [`dg`](@ref), [`dot_bracket`](@ref), [`tm_batch`](@ref),
[`dg_batch`](@ref), [`fold_batch`](@ref).

Public API: [`AbstractIonConditions`](@ref), [`FoldResult`](@ref),
[`FoldElement`](@ref), [`FoldElementKind`](@ref), [`batch!`](@ref),
[`complement`](@ref), [`revcomp`](@ref), [`gc_content`](@ref),
[`AbstractBatchWorkspace`](@ref), [`TmWorkspace`](@ref),
[`FoldWorkspace`](@ref).

Documentation: https://phlaster.github.io/SeqFold.jl/

$(isnothing(get(ENV, "CI", nothing)) ? ("\nLocal path: $(pathof(SeqFold))") : "")
"""
SeqFold

export tm, MeltingConditions, FoldingConditions
export dg, fold, dot_bracket
export tm_batch, dg_batch, fold_batch

public AbstractIonConditions, FoldElement, FoldResult, FoldElementKind
public STACK, STACK_DE, HAIRPIN, BULGE, INTERIOR_LOOP, BIFURCATION, ISOLATED
public batch!
public complement, revcomp, gc_content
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
# The seqfold-jl CLI and Pkg.Apps entry point require Julia 1.12+ (`-m`).
if VERSION >= v"1.12"
    include("CLI.jl")
end

end
