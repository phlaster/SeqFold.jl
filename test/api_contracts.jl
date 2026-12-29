# Public API boundary and error-contract tests.

@testset "API contracts" begin
    @testset "fold/dg/tm boundary values" begin
        # Temperature endpoints are inclusive; just outside is rejected.
        @test fold("ACGTACGT"; molecule=:dna, temp=-50) isa SeqFold.FoldResult
        @test fold("ACGTACGT"; molecule=:dna, temp=150) isa SeqFold.FoldResult
        @test_throws ArgumentError fold("ACGTACGT"; molecule=:dna, temp=-51)
        @test_throws ArgumentError fold("ACGTACGT"; molecule=:dna, temp=151)
        @test_throws ArgumentError dg("ACGTACGT"; molecule=:dna, temp=-51)

        # Molecule value vs wrong keyword type are distinct contracts.
        @test_throws ArgumentError fold("ACGTACGT"; molecule=:protein)
        @test_throws TypeError fold("ACGTACGT"; molecule=1)
        @test_throws ArgumentError SeqFold.FoldWorkspace(molecule=1)

        # Salt endpoints are inclusive; out-of-range/non-finite/non-Real fail.
        @test dg("GCGCGCGCGCG"; molecule=:dna, salt=50) isa Float64
        @test dg("GCGCGCGCGCG"; molecule=:dna, salt=1100) isa Float64
        for bad in (49.9, 1100.1, 0, -1, Inf, NaN, "115")
            @test_throws ArgumentError dg("GCGCGCGCGCG"; molecule=:dna, salt=bad)
        end
        @test_throws ArgumentError dg("GCGCGCGCGCG"; molecule=:rna, salt=115)

        # Short-sequence folding placeholders and cache boundaries.
        for bad_short in ("", "A")
            @test_throws ArgumentError fold(bad_short; molecule=:dna)
            @test_throws ArgumentError dg(bad_short; molecule=:dna)
        end
        for short in ("AT", "ATC", "ATCG")
            short_fold = fold(short; molecule=:dna)
            @test short_fold isa SeqFold.FoldResult
            @test length(short_fold.elements) == 1
            @test short_fold.elements[1].energy == -Inf
            @test dg(short_fold) == -Inf
            @test dg(short; molecule=:dna) == -Inf
        end
        @test dg_batch(["AT", "ATC", "ATCG"]; molecule=:dna) == fill(-Inf, 3)
        short_batch = fold_batch(["ATCG"]; molecule=:dna)
        @test length(short_batch) == 1
        @test length(short_batch[1].elements) == 1
        @test short_batch[1].elements[1].energy == -Inf
        @test SeqFold.gc_content("") != SeqFold.gc_content("") # NaN
    end

    @testset "tm error and overhang boundaries" begin
        @test_throws ArgumentError tm("A")
        @test_throws ArgumentError tm("ACGTX")
        @test_throws DimensionMismatch tm("ACT", "ACGGT")
        @test_throws DimensionMismatch tm("ACT", "ACGGT"; overhangs=true)
        @test_throws ArgumentError tm("AAG.C", "TTCGG"; overhangs=true) # internal gap
        @test_throws ArgumentError tm("AAGC", "T.CG"; overhangs=true)
        @test_throws ArgumentError tm("A.AGC", ".TTCG"; overhangs=true)
        @test_throws ArgumentError tm("AAGC", "...G"; overhangs=true)
        @test_throws ErrorException tm("AC€")
        @test_throws ArgumentError tm("AC€", "ACGT")
        @test_throws ArgumentError tm("ACGT", "AC€")
        @test_throws ArgumentError SeqFold.MeltingConditions(
            seq1_conc=10, seq2_conc=10, Na=0, K=0, Tris=0, Mg=0, dNTPs=0)
        @test_throws DomainError MeltingConditions(-1, 0, 0, 0, 0, 0, 0)
        @test_throws ArgumentError SeqFold.MeltingConditions(SeqFold.MeltingConditions(:std); bogus=1)
        @test_throws ArgumentError tm("GGGGGG"; bogus=1)
        @test_throws MethodError MeltingConditions(:bogus)
    end

    @testset "batch and utility contracts" begin
        @test_throws ArgumentError SeqFold._resolve_nthreads(0)
        @test_throws ArgumentError tm_batch(["GGGGGG"]; nthreads=0)
        @test_throws DimensionMismatch tm_batch(["GGGGGG"], ["CCCCCC", "AAAAAA"])
        @test_throws ArgumentError tm_batch((1, 2))
        @test_throws ArgumentError tm_batch(["AAAGC"]; overhangs=true)
        @test_throws DimensionMismatch SeqFold.batch!(zeros(1), SeqFold.TmWorkspace(conditions=:pcr), ["GGGGGG", "ACGTACGT"])
        @test_throws ArgumentError dg_batch(["GCGCGCGCGCG"]; molecule=:rna, salt=115)
        @test_throws ArgumentError fold_batch(["GCGCGCGCGCG"]; molecule=:rna, salt=115)
        @test isempty(tm_batch(String[]))
        @test isempty(dg_batch(String[]))
        @test isempty(fold_batch(String[]))
        @test SeqFold.complement("XYZ") == "NNN"
        @test SeqFold.revcomp("XYZ") == "NNN"
        @test_throws ArgumentError SeqFold.complement("Σ")
        @test_throws ArgumentError SeqFold.revcomp("Σ")
        @test isnan(SeqFold.gc_content(""))
        @test SeqFold.gc_content("AAAA") == 0.0
        @test_throws ArgumentError SeqFold.gc_content("Σ")
        # Case-insensitive inputs; string utilities return uppercase.
        @test SeqFold.complement("acgt") == "TGCA"
        @test SeqFold.complement("AcGtN") == "TGCAN"
        @test SeqFold.complement('a') == 'T'
        @test_throws ArgumentError SeqFold.complement('Σ')
        @test SeqFold.revcomp("acgt") == "ACGT"
        @test SeqFold.revcomp("AcGt") == "ACGT"
        @test SeqFold.revcomp('a') == 'T'
        @test SeqFold.gc_content("acgt") == 0.5
        @test SeqFold.gc_content("GCgc") == 1.0
        # Unknown kwargs must fail instead of being silently forwarded.
        @test_throws ArgumentError SeqFold.TmWorkspace(conditions=:std; bogus=1)
        @test_throws ArgumentError tm_batch(["GGGGGG"]; bogus=1)
        @test_throws MethodError dg_batch(["GCGCGCGCGCG"]; bogus=1)
        @test_throws MethodError fold_batch(["ACGTACGTACGT"]; bogus=1)
    end

    @testset "public type fields and API surface" begin
        fe = SeqFold.FoldElement(-1.5, SeqFold.HAIRPIN, [(2, 7)], (11, 0))
        @test fe.energy == -1.5
        @test fe.kind === SeqFold.HAIRPIN
        @test fe.pairs == [(2, 7)]
        @test fe._detail == (11, 0)
        @test isvalid(fe)
        @test !isvalid(SeqFold.FoldElement(NaN))
        @test !isvalid(SeqFold.FoldElement())

        mc = MeltingConditions(seq1_conc=10, seq2_conc=5, Na=20, K=30, Tris=40, Mg=50, dNTPs=60)
        @test mc.seq1_conc == 10.0
        @test mc.seq2_conc == 5.0
        @test mc.Na == 20.0
        @test mc.K == 30.0
        @test mc.Tris == 40.0
        @test mc.Mg == 50.0
        @test mc.dNTPs == 60.0

        wst = SeqFold.TmWorkspace(conditions=:std, overhangs=true)
        @test wst.conditions == MeltingConditions(:std)
        @test wst.overhangs

        ws = SeqFold.FoldWorkspace(temp=37.0, molecule=:dna, salt=115)
        @test ws.temp == 37.0
        @test ws.molecule === :dna
        @test ws.salt == 115.0
        for sym in (:FoldElementKind, :STACK, :STACK_DE, :HAIRPIN, :BULGE,
                    :INTERIOR_LOOP, :BIFURCATION, :ISOLATED,
                    :FoldResult, :FoldElement, :AbstractBatchWorkspace,
                    :TmWorkspace, :FoldWorkspace, :batch!,
                    :complement, :revcomp, :gc_content)
            @test isdefined(SeqFold, sym)
        end
    end

    @testset "public return types and internals" begin
        s = "GCGCGCGCGCG"
        st = fold(s; molecule=:dna)
        @test st isa SeqFold.FoldResult
        elements = st.elements
        @test st.sequence == s
        @test all(x -> x isa SeqFold.FoldElement, elements)
        @test !any(x -> x isa SeqFold.DPState, elements)
        @test dg(s; molecule=:dna) isa Float64
        @test tm(s) isa Float64
        @test SeqFold.TmWorkspace(conditions=:pcr) isa SeqFold.AbstractBatchWorkspace
        @test SeqFold.FoldWorkspace(temp=37.0, molecule=:dna) isa SeqFold.AbstractBatchWorkspace
        @test dg(st) == dg(s; molecule=:dna)
    end
end
