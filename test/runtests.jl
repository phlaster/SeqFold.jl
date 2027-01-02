using SeqFold
using Test
using LinearAlgebra
using Aqua
using Logging
using JET

include("gold/layer1_constants/checks/check_nndb_turner2004.jl")
include("gold/layer1_constants/checks/check_santalucia2004_dna.jl")
include("gold/layer1_constants/checks/check_santalucia_peyret2001.jl")
include("gold/layer2_tm/checks/check_owczarzy2008_tm.jl")
include("gold/layer2_tm/checks/check_owczarzy2004_tm.jl")
include("gold/layer2_tm/checks/check_bommarito2000_tm.jl")
include("gold/layer3_structure/checks/check_archiveii_structure.jl")
include("gold/layer4_ionic/checks/check_kuznetsov2008_data.jl")
include("gold/layer5_mismatch_tm/checks/check_oliveira2020_tm_data.jl")
include("gold/layer5_mismatch_tm/checks/check_oliveira2020_tm.jl")
include("gold/layer6_dna_hairpin/checks/check_ke2025_array_melt_data.jl")
include("gold/layer6_dna_hairpin/checks/check_ke2025_array_melt.jl")
include("gold/layer6_dna_hairpin/checks/check_vallone1999_data.jl")
include("gold/layer6_dna_hairpin/checks/check_vallone1999.jl")
include("gold/manifest_check.jl")

include("helpers.jl")
include("gold_checks.jl")
include("aqua.jl")
include("jet.jl")
include("types.jl")
include("tm.jl")
include("fold.jl")
include("batch.jl")
include("utils.jl")
include("api_contracts.jl")
include("ionic_conditions.jl")
if VERSION >= v"1.12"
    include("cli.jl")
else
    @testset "CLI requires Julia 1.12+" begin
        @test !isdefined(SeqFold, :CLI)
    end
end
