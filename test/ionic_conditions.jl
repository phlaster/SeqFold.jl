# Ionic folding-condition API and default-invariance tests.
# Tan & Chen (2008), Biophys. J. 95:738-752, DOI 10.1529/biophysj.108.131524.

@testset "Ionic folding conditions" begin
    hairpin_rna = "CGAUCUUCCGAUCG" # Kuznetsov et al. (2008) RNA loop-4 hairpin
    hairpin_dna = "GCGCGCGCGCG"

    # Explicit 1 M Na+ equals the reference-state result: ion corrections are
    # differences relative to the 1 M Na+ reference (Tan & Chen 2008).
    @test dg(hairpin_rna; molecule=:rna) ==
          dg(hairpin_rna; molecule=:rna, conditions=FoldingConditions(Na=1000))
    @test fold(hairpin_dna; molecule=:dna) ==
          fold(hairpin_dna; molecule=:dna, conditions=FoldingConditions(Na=1000))
    @test dg(hairpin_dna; molecule=:dna) ==
          dg(hairpin_dna; molecule=:dna, conditions=FoldingConditions(Na=1000))
    @test dg(hairpin_rna; molecule=:rna, conditions=MeltingConditions(:std)) ==
          dg(hairpin_rna; molecule=:rna, conditions=FoldingConditions(Na=50))

    # Mg2+ conditions use the Tan & Chen (2008) hairpin correction; a small
    # loop with 2.5 mM MgCl2 in Tris buffer must remain finite and differ from
    # the 1 M Na+ reference.
    mg_cond = FoldingConditions(Tris=10, Mg=2.5)
    @test dg(hairpin_rna; molecule=:rna, conditions=mg_cond) isa Float64
    @test isfinite(dg(hairpin_rna; molecule=:rna, conditions=mg_cond))
    @test dg(hairpin_rna; molecule=:rna, conditions=mg_cond) !=
          dg(hairpin_rna; molecule=:rna)

    # dNTP chelation lowers free Mg2+ relative to total Mg2+.
    @test SeqFold._free_mg_M(FoldingConditions(Mg=2.5, dNTPs=0.8)) <
          SeqFold._free_mg_M(FoldingConditions(Mg=2.5))


    # Salt and conditions are mutually exclusive; bad inputs fail clearly.
    @test_throws ArgumentError dg(hairpin_rna; molecule=:rna, salt=100,
                                  conditions=FoldingConditions(Na=100))
    @test_throws ArgumentError dg(hairpin_rna; molecule=:rna, conditions=:pcr)
    @test_throws ArgumentError dg(hairpin_rna; molecule=:rna, salt=100)
    @test_throws ArgumentError fold(hairpin_dna; conditions=:bad)

    # Batch and reusable workspace paths agree with the scalar API.
    vals = dg_batch([hairpin_rna, hairpin_rna]; molecule=:rna, conditions=mg_cond)
    @test vals == fill(dg(hairpin_rna; molecule=:rna, conditions=mg_cond), 2)
    folded = fold_batch([hairpin_rna]; molecule=:rna, conditions=mg_cond)
    @test length(folded) == 1
    @test dg(folded[1]) == dg(hairpin_rna; molecule=:rna, conditions=mg_cond)
    ws = SeqFold.FoldWorkspace(temp=37.0, molecule=:rna, conditions=mg_cond)
    out = zeros(2)
    SeqFold.batch!(out, ws, [hairpin_rna, hairpin_rna])
    @test out == vals
    @test occursin("conditions=", sprint(show, ws))
    @test occursin("conditions:", sprint(show, MIME"text/plain"(), ws))
end