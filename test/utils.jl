# Utility function tests.

@testset "utils.jl" begin
    @testset "complement" begin
        @test isempty(SeqFold.complement(""))

        @test_throws ArgumentError SeqFold.complement("Σωμϵ υνικωδε ħℯρ€")

        seq1 = "AaGgtTCCc"
        seq1c = "TTCCAAGGG"
        @test SeqFold.complement(seq1) == seq1c

        for _ in 1:20
            n = rand(1:55)
            seq = _randna(n)
            @test length(SeqFold.complement(seq)) == n
            @test seq == SeqFold.complement(SeqFold.complement(seq))
        end

        @test SeqFold.complement.(collect("AGCTNagctn")) == collect("TCGANTCGAN")

        bad_nucl_compl = SeqFold.complement("some bad nucleotides")
        @test issubset(bad_nucl_compl, "AGTCN")
    end

    @testset "revcomp" begin
        @test isempty(SeqFold.revcomp(""))
        @test_throws ArgumentError SeqFold.revcomp("Σωμϵ υνικωδε ħℯρ€")

        seq1 = "AaGgtTCCc"
        seq1rc = "GGGAACCTT"
        @test SeqFold.revcomp(seq1) == seq1rc

        for _ in 1:20
            n = rand(1:55)
            seq = _randna(n)
            @test length(SeqFold.revcomp(seq)) == n
            @test seq == SeqFold.revcomp(SeqFold.revcomp(seq))
        end

        @test SeqFold.revcomp.(collect("AGCTNagctn")) == collect("TCGANTCGAN")

        bad_nucl_compl = SeqFold.revcomp("some bad nucleotides")
        @test issubset(bad_nucl_compl, "AGTCN")
    end

    @testset "gc_content" begin 
        @test isnan(SeqFold.gc_content(""))

        for _ in 1:20
            n = rand(1:55)
            seq = _randna(n)
            gc = SeqFold.gc_content(seq)
            @test isapprox(gc, _gc(seq), atol=1e-5)
        end
    end
end
