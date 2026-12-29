# Core type constructors, fields and display tests.

@testset "types.jl" begin
    @testset "FoldResult collection contract" begin
        result = fold("GCUCAGCUGGGAGAGC")
        @test result isa SeqFold.FoldResult
        @test eltype(result) === SeqFold.FoldElement
        @test eltype(typeof(result)) === SeqFold.FoldElement
        @test collect(result) isa Vector{SeqFold.FoldElement}
        @test collect(result) == result.elements
        @test eachindex(result) == eachindex(result.elements)
        @test firstindex(result) == 1 && lastindex(result) == length(result.elements)
        @test Base.IteratorSize(typeof(result)) === Base.HasLength()
        @test Base.IteratorEltype(typeof(result)) === Base.HasEltype()
        @test_throws ErrorException (result.sequence = "AAAA")
        @test_throws ErrorException (result.elements = SeqFold.FoldElement[])
        # Nested collections remain mutable by design; contract is read-only.
        @test result.elements isa Vector{SeqFold.FoldElement}
    end

    @testset "FoldElement" begin
        @test !isvalid(SeqFold.FoldElement())        # default: energy = -Inf
        @test !isvalid(SeqFold.STRUCT_DEFAULT)
        @test !isvalid(SeqFold.STRUCT_NULL)          # energy = Inf
        @test isvalid(SeqFold.FoldElement(0.0))
        @test isvalid(SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)]))
        # == compares energy, kind, pairings and detail
        el = SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)], (0, 0))
        @test_throws ErrorException (el.energy = 0.0)
        @test el.pairs isa Vector{Tuple{Int, Int}}
        @test el == SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)])
        @test el != SeqFold.FoldElement(-3.1, SeqFold.HAIRPIN, [(2, 7)])
        @test el != SeqFold.FoldElement(-3.2, SeqFold.STACK, [(2, 7)])
        @test el != SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 8)])
        @test el != SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)], (1, 0))
        # no stored description string; show renders from kind/pairs/detail
        @test !(:description in fieldnames(SeqFold.FoldElement))
        @test startswith(sprint(show, SeqFold.FoldElement()), "   0    0")
        @test startswith(sprint(show, SeqFold.FoldElement(-1.0, SeqFold.STACK, [(3, 9), (2, 8)])), "   3    9")
        @test occursin("STACK", sprint(show, SeqFold.FoldElement(-1.0, SeqFold.STACK, [(3, 9)])))
        @test occursin("STACK_DE:", sprint(show, SeqFold.FoldElement(-1.0, SeqFold.STACK_DE, [(3, 9)], (SeqFold._pair_detail_code("ACGTACGT", 3, 4, 9, 8), 0))))
        @test occursin("HAIRPIN:", sprint(show, SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)], (SeqFold._pair_detail_code("ACGTACGT", 2, 3, 7, 6), 0))))
        @test occursin("BULGE:2", sprint(show, SeqFold.FoldElement(-1.0, SeqFold.BULGE, [(3, 9)], (2, 0))))
        @test occursin("INTERIOR_LOOP:2/3", sprint(show, SeqFold.FoldElement(-1.0, SeqFold.INTERIOR_LOOP, [(3, 9)], (2, 3))))
        @test occursin("BIFURCATION:2n/3h", sprint(show, SeqFold.FoldElement(5.1, SeqFold.BIFURCATION, [(1, 10), (15, 20)], (2, 3))))
        seg = SeqFold._segment_detail_code("ACGTACGT", 1, 3, 8, 6)
        @test seg[2] == 3
        @test occursin("STACK:ACG/TGC", sprint(show, SeqFold.FoldElement(-1.0, SeqFold.STACK, [(1, 3)], seg)))
        # with_pairs keeps energy/kind/detail, replaces pairings
        st = SeqFold.with_pairs(SeqFold.FoldElement(-2.0, SeqFold.STACK, [(1, 2)], (7, 0)), [(3, 4)])
        @test (st.energy, st.kind, st.pairs, st._detail) == (-2.0, SeqFold.STACK, [(3, 4)], (7, 0))
    end

    @testset "MeltingConditions constructors" begin
        # Tuple and NamedTuple forms
        @test MeltingConditions((10, 0, 0, 0, 0, 5, 0)) == MeltingConditions(10, 0, 0, 0, 0, 5, 0)
        @test MeltingConditions(seq1_conc=10, seq2_conc=0, Na=0, K=0, Tris=10, Mg=0, dNTPs=0) == MeltingConditions(10, 0, 0, 0, 10, 0, 0)
        @test MeltingConditions((; seq1_conc=10, seq2_conc=0, Na=0, K=0, Tris=10, Mg=0, dNTPs=0)) == MeltingConditions(10, 0, 0, 0, 10, 0, 0)
        # Integer inputs are stored as Float64
        @test typeof(MeltingConditions(10, 0, 0, 0, 0, 5, 0).seq1_conc) == Float64
        # Override of a preset, in place
        mc = MeltingConditions(:std; Na=100)
        @test (mc.seq1_conc, mc.seq2_conc, mc.Na, mc.K, mc.Tris, mc.Mg, mc.dNTPs) == (25.0, 25.0, 100.0, 0.0, 0.0, 0.0, 0.0)
        mc = MeltingConditions(:pcr; Mg=3.0, dNTPs=0.4)
        @test (mc.Mg, mc.dNTPs, mc.K) == (3.0, 0.4, 50.0)
        @test_throws ArgumentError MeltingConditions(:std; bogus=1)
        # Validation: low total concentration and no cations
        @test_throws ArgumentError MeltingConditions(0.0, 0.0, 50.0, 0.0, 0.0, 0.0, 0.0)
        @test_throws ArgumentError MeltingConditions(10.0, 10.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    end

    @testset "Ion condition types" begin
        fc = FoldingConditions(Na=50, Mg=1.5, dNTPs=0.8)
        mc = MeltingConditions(:pcr)
        @test mc isa SeqFold.AbstractIonConditions
        @test fc isa SeqFold.AbstractIonConditions
        @test FoldingConditions(Na=50) == FoldingConditions(50, 0, 0, 0, 0)
        @test FoldingConditions((; Na=50, K=0, Tris=0, Mg=0, dNTPs=0)) == FoldingConditions(50, 0, 0, 0, 0)
        @test FoldingConditions(fc; Mg=2.0) == FoldingConditions(50, 0, 0, 2.0, 0.8)
        @test FoldingConditions(mc) == FoldingConditions(0, 50, 2, 1.5, 0.8)
        @test SeqFold._monovalent_mM(fc) == 50.0
        @test SeqFold._monovalent_mM(mc) == 51.0
        @test SeqFold._free_mg_M(FoldingConditions(Mg=1.5)) ≈ 1.5e-3
        @test SeqFold._free_mg_M(FoldingConditions(Mg=1.5, dNTPs=0.8)) > 0.0
        @test SeqFold._free_mg_M(FoldingConditions(Mg=1.5, dNTPs=0.8)) < 1.5e-3
        @test_throws ArgumentError FoldingConditions(Na=0, K=0, Tris=0, Mg=0, dNTPs=0)
        @test_throws DomainError FoldingConditions(Na=-1, Mg=1)
        @test_throws DomainError FoldingConditions(Na=Inf)
        @test_throws ArgumentError FoldingConditions(fc; bogus=1)
        @test sprint(show, FoldingConditions(Na=50, Mg=1.5)) == "FoldingConditions(Na=50.0mM, Mg=1.5mM)"
        @test startswith(sprint(show, "text/plain", FoldingConditions(K=50)), "FoldingConditions (custom)")
    end

    @testset "MeltingConditions show" begin
        # Compact show
        @test sprint(show, SeqFold.PCR_CONDITIONS) == "MeltingConditions(:pcr)"
        @test sprint(show, SeqFold.STD_CONDITIONS) == "MeltingConditions(:std)"
        s = sprint(show, MeltingConditions(10, 0, 0, 0, 0, 5, 0))
        @test occursin("seq1=10.0nM", s) && occursin("Mg=5.0mM", s)
        @test occursin("Na=50.0mM", sprint(show, MeltingConditions(10, 0, 50, 0, 0, 0, 0)))
        # No printable parameters (seq1/Mg/Na all zero) -> plain custom
        @test sprint(show, MeltingConditions(0, 25, 0, 50, 0, 0, 0)) == "MeltingConditions(custom)"
        # Rich show: preset headers
        @test startswith(sprint(show, "text/plain", SeqFold.PCR_CONDITIONS), "MeltingConditions (PCR preset)")
        @test startswith(sprint(show, "text/plain", SeqFold.STD_CONDITIONS), "MeltingConditions (standard preset)")
        # Rich show: custom annotations for NEB/standard values
        @test occursin("Na⁺: 50.0 mM (standard hybridization buffer)", sprint(show, "text/plain", MeltingConditions(10, 0, 50, 0, 0, 0, 0)))
        @test occursin("K⁺: 50.0 mM (NEB Taq buffer component)", sprint(show, "text/plain", MeltingConditions(10, 0, 0, 50, 0, 0, 0)))
        @test occursin("Tris: 2.0 mM (NEB Taq buffer component)", sprint(show, "text/plain", MeltingConditions(10, 0, 0, 0, 2, 0, 0)))
        @test occursin("Mg²⁺: 1.8 mM (optimal for Taq DNA Polymerase per NEB guidelines)", sprint(show, "text/plain", MeltingConditions(10, 0, 0, 0, 0, 1.8, 0)))
        @test occursin("Mg²⁺: 5.0 mM (higher than NEB's recommended 1.5-2.0 mM range)", sprint(show, "text/plain", MeltingConditions(10, 0, 0, 0, 0, 5, 0)))
        @test occursin("dNTPs: 0.8 mM (total) (standard PCR: 0.2 mM of each dNTP)", sprint(show, "text/plain", MeltingConditions(10, 0, 0, 0, 0, 5, 0.8)))
        # Non-annotated values print without the parenthetical
        s = sprint(show, "text/plain", MeltingConditions(10, 0, 30, 0, 0, 0, 0))
        @test occursin("Na⁺: 30.0 mM", s) && !occursin("standard hybridization", s)
        s = sprint(show, "text/plain", MeltingConditions(10, 0, 0, 0, 0, 5, 0.4))
        @test occursin("dNTPs: 0.4 mM (total)", s) && !occursin("standard PCR", s)
    end
end
