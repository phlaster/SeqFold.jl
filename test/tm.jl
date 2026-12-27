# Melting-temperature calculation tests.

@testset "tm.jl" begin
    @testset "MeltingConditions" begin
        @testset "Throws" begin
            @test_throws DomainError MeltingConditions(-1, 0, 0, 0, 0, 0, 0)
            @test_throws ArgumentError MeltingConditions(0, 0, 0, 0, 0, 0, 0)
        end
        @testset "Defaults" begin
            @test SeqFold.PCR_CONDITIONS == MeltingConditions(250.0, 0.0, 0.0, 50.0, 2.0, 1.5, 0.8) == MeltingConditions(:pcr)
            @test SeqFold.STD_CONDITIONS == MeltingConditions(25.0, 25.0, 50.0, 0.0, 0.0, 0.0, 0.0) == MeltingConditions(:std)
            # String form, for juliacall/JuliaCall callers
            @test MeltingConditions("pcr") == SeqFold.PCR_CONDITIONS
            @test MeltingConditions("std") == SeqFold.STD_CONDITIONS
            @test_throws MethodError MeltingConditions("foo")
        end
    end

    @testset "tm" begin
        @testset "Throws" begin
            @test_throws MethodError tm()
            @test_throws ArgumentError tm("BAD NUCLEOTIDES")
            @test_throws ArgumentError tm("A")
            @test_throws DimensionMismatch tm("ACT", "ACGGT")
        end

        @testset "Reference TMs" begin
            common_conds = MeltingConditions(1000.0, 1000.0, 0.0, 0.0, 2.0, 0.0, 0.0)
            abs_tolerance = 2.0
            Mgs = [0.5, 1.5, 3.0]
            tm_test_cases = Dict(
                # Values from the reference paper (Owczarzy et al., 2008)
                "TTGTAGTCAT" => [27.2, 30.9, 32.3],
                "ATCGTCTGGA" => [35.1, 38.9, 40.6],
                "GATGCGCTCG" => [44.0, 47.7, 48.8],
                "TTCTACCTATGTGAT" => [43.3, 46.1, 47.8],
                "TGATTCTACCTATGTGATTT" => [51.8, 54.6, 55.8],
                "GTTCTATACTCTTGAAGTTGATTAC" => [57.2, 59.7, 60.8],
                "CTTAAGATATGAGAACTTCAACTAATGTGT" => [61.0, 63.1, 64.1],

                # Values, calculated for several random sequences, using BioPython:
                # Bio.SeqUtils.MeltingTemp.Tm_NN( sequence, saltcorr=7, Na=0, K=0, Tris=2, Mg=Mg, dNTPs=0, dnac1=1000, dnac2=1000)
                "GAATGATTGC" => [29.6, 33.6, 35.7],
                "GATCAGGTCA" => [33.0, 37.0, 39.0],
                "AGCTGGTCGC" => [45.6, 49.6, 51.5],
                "GTCAAATAGG" => [26.7, 30.7, 32.7],
                "GGAGATCTTT" => [28.2, 32.2, 34.2],
                "CTGCCAACTG" => [38.2, 42.1, 44.1],
                "CAAATGAGACAGCCG" => [53.2, 56.1, 57.5],
                "CCGAACTCACAGTAT" => [50.1, 53.0, 54.5],
                "GCGGTTCTGGAGCTA" => [57.1, 59.9, 61.3],
                "TGGTGGGTACAGGGA" => [58.0, 60.8, 62.3],
                "GGACGGCGCTCACAT" => [61.6, 64.4, 65.8],
                "CGGCTTAGGAAGGCG" => [58.9, 61.7, 63.1],
                "TGTGTCTTCGATAAGATCAC" => [55.9, 58.4, 59.6],
                "TTTGAGGATCCACCAGTCGG" => [63.6, 65.9, 67.1],
                "GTTGGCCACCCACGGCGCGG" => [76.3, 78.2, 79.2],
                "TTGTTCACAGTGCGTTACAA" => [59.4, 61.9, 63.2],
                "ATGCCTCTTCTCGCCGTTGA" => [65.9, 68.2, 69.4],
                "GTGAATTGTTTGGAGTGGAT" => [57.3, 59.8, 61.1],
                "ATAGGCTCAGATAAGTCCGGGCTAT" => [66.0, 68.0, 69.0],
                "TTCAGAAGCATTATACGCCAAGCCA" => [65.9, 68.0, 69.1],
                "GGCCCTCAGATGGAGTCAGCATTGC" => [71.1, 72.9, 73.8],
                "TGGACTAACGTCACGTGGTTTCTGG" => [67.9, 69.8, 70.8],
                "ATCGATTGTACGGAATATCTGGACG" => [63.3, 65.4, 66.4],
                "GCCCTTCGTGGTAACCCCCCAATCT" => [72.1, 74.0, 74.9],
                "CTGATAGCTAAGACGTCTACCTAAGTCCGA" => [67.0, 68.8, 69.7],
                "GACGTCTACTCAAATGATCGAATGCTCGTT" => [67.3, 69.1, 70.0],
                "GTCTGCTAACTCGGTGTACGCTTCGTTAAA" => [68.8, 70.6, 71.5],
                "GGTGCTTCTTCTTGCTCTCCGAACACAATC" => [70.0, 71.7, 72.5],
                "AATGGAGTAAAGCTCTATAGCTTCTAAGCT" => [64.2, 66.0, 67.0],
                "GCTTCCACCTAGGTGAGCCCCTGTAAGTAA" => [71.6, 73.3, 74.1],
                "GGGAGATGGAGGGTCGGAAAGTCCGAATTACTCGGAGGAA" => [76.9, 78.2, 78.9],
                "TCTCCACAATGCTTAGCTCGATAGCGCAAGAGATTCGCATGATTACGACG" => [76.9, 78.1, 78.7],
                "TGTCTTTGCTAATGGCCCATTCAATAACCAGGCGCACCCAATATTCGATTCCTAGCAACA" => [78.7, 79.8, 80.4],
            )

            for (seq, expected_tms) in tm_test_cases
                for (Mg, expected_tm) in zip(Mgs, expected_tms)
                    calc_tm = tm(seq; conditions=common_conds, Mg=Mg)
                    calc_tm_comp = tm(seq; conditions=common_conds, Mg=Mg)
                    @test calc_tm == tm(lowercase(seq); conditions=common_conds, Mg=Mg) == tm(uppercasefirst(seq); conditions=common_conds, Mg=Mg)
                    @test calc_tm == calc_tm_comp
                    @test isapprox(calc_tm, expected_tm; atol=abs_tolerance)
                end
            end
        end

        @testset "Self-complementary sequences" begin
            # Reference values: Bio.SeqUtils.MeltingTemp.Tm_NN(seq, saltcorr=7,
            # selfcomp=True, dNTPs=0.8), rounded to 0.1 °C. SeqFold applies the
            # SantaLucia & Hicks 2004 `sym` entropy correction and k = seq1_conc
            # automatically when seq1 == reverse(seq2); atol covers the
            # SeqFold↔Biopython base offset (≤0.2 °C on non-palindromic controls).
            pcr_cases = Dict(
                "ATGCAT" => -10.3,
                "ATGCATGCATATGCATGCAT" => 58.6,
                "GCGCGC" => 23.5,
                "ACGTACGT" => 20.6,
            )
            std_cases = Dict(
                "ATGCAT" => -19.7,
                "ATGCATGCATATGCATGCAT" => 49.6,
                "GCGCGC" => 18.0,
                "ACGTACGT" => 12.1,
            )
            for (seq, expected) in pcr_cases
                @test isapprox(tm(seq; conditions=:pcr), expected; atol=0.5)
                @test isapprox(tm(seq; conditions=(250.0, 0.0, 0.0, 50.0, 2.0, 1.5, 0.8)), expected; atol=0.5)
                @test tm(seq) == tm(seq, SeqFold.complement(seq))
            end
            for (seq, expected) in std_cases
                @test isapprox(tm(seq; conditions=:std), expected; atol=0.5)
            end
            # seq2_conc does not enter the concentration term for self-complementary duplexes
            @test tm("ATGCAT"; conditions=(250.0, 500.0, 0.0, 50.0, 2.0, 1.5, 0.8)) ==
                  tm("ATGCAT"; conditions=(250.0, 0.0, 0.0, 50.0, 2.0, 1.5, 0.8))
            # seq1_conc == 0 falls back to seq2_conc instead of log(0)
            @test tm("ATGCAT"; conditions=(0.0, 250.0, 0.0, 50.0, 2.0, 1.5, 0.8)) ==
                  tm("ATGCAT"; conditions=(250.0, 0.0, 0.0, 50.0, 2.0, 1.5, 0.8))
            # Nearly self-complementary: one mismatch breaks the symmetry,
            # so the mismatch table applies (Biopython selfcomp=False, dNTPs=0.8: -2.0 °C)
            @test isapprox(tm("ATGCAG"; conditions=:pcr), -2.0; atol=0.5)
            @test tm("ATGCAG") != tm("ATGCAT")
            # Non-palindromic control is untouched by the symmetry correction
            @test tm("GGGGGG") == 12.3
            # String form of conditions, for juliacall/JuliaCall callers
            @test tm("GGGGGG"; conditions="std") == 2.6
            @test tm("GGGGGG"; conditions="pcr") == 12.3
            @test tm("GGGGGG"; conditions="std", Na=100) == 5.1
        end
    end

    @testset "tm dangling ends/overhangs" begin
        # Bommarito et al. (2000) worked examples: core AAGC/TTCG, :std.
        @test tm("AAGC", "TTCG"; conditions=:std) == -55.6
        @test tm("AAAGC", ".TTCG"; conditions=:std, overhangs=true) == -52.6
        @test tm("AAGCA", "TTCG."; conditions=:std, overhangs=true) == -38.2
        @test tm(".AAGC", "ATTCG"; conditions=:std, overhangs=true) == -50.9
        @test tm("AAGC.", "TTCGA"; conditions=:std, overhangs=true) == -43.4
        # Overhang >1: only the adjacent dangling nucleotide contributes.
        @test tm("AAAAGC", "..TTCG"; conditions=:std, overhangs=true) == -52.6
        # Both ends are additive and counted once each.
        @test tm("AAAGCA", ".TTCG."; conditions=:std, overhangs=true) == -35.3

        # Operates on the aligned columns directly, not accumulated string work.
        @test tm("AAAGC", ".TTCG"; conditions=:std, overhangs=true) ==
              SeqFold._tm_overhang_with_conditions("AAAGC", ".TTCG",
                  SeqFold._prepare_tm_conditions(MeltingConditions(:std)))

        # Default path and equal-length behavior are unchanged.
        @test tm("AAGC", "TTCG") == tm("AAGC", "TTCG"; overhangs=false)
        @test tm("AAGC", "TTCG"; overhangs=true) == tm("AAGC", "TTCG")
        @test_throws DimensionMismatch tm("AAAGC", "TTCG"; overhangs=true)

        # Symmetry uses the paired core, not the overhang tails.
        @test tm("AACGT", ".TGCA"; conditions=:std, overhangs=true) == -49.2

        # Validation of gap placement and characters.
        @test_throws ArgumentError tm("AAG.C", "TTCGG"; overhangs=true) # internal gap
        @test_throws ArgumentError tm("AAGC", "T.CG"; overhangs=true) # internal gap
        @test_throws ArgumentError tm("AA.A", ".TTT"; overhangs=true) # gap-gap/mixed
        @test_throws ArgumentError tm("A.AGC", ".TTCG"; overhangs=true) # mixed terminal strands
        @test_throws ArgumentError tm("AAGC", "...G"; overhangs=true) # core length < 2
        @test_throws ArgumentError tm("AAAGC", ".TTNG"; overhangs=true) # bad char
        @test_throws ArgumentError tm("A", "."; overhangs=true) # too short
    end

    @testset "Optimized tm edge cases" begin
        @test isfinite(tm("AC"))
        @test isfinite(tm("AC", "TG"))
        @test isfinite(tm("ACGTACGT"; conditions=MeltingConditions(1000, 1000, 0, 0, 0, 1.5, 0)))
        @test isfinite(tm("ACGTACGT"; conditions=MeltingConditions(1000, 1000, 0, 0, 0, 0.5, 0)))
        @test isfinite(tm("ACGTACGT"; conditions=MeltingConditions(1000, 1000, 0, 0, 2, 1.5, 0.8)))
        @test isfinite(tm("ACGTACGT"; conditions=MeltingConditions(1000, 1000, 0, 0, 2, 1.5, 2.0)))
        @test_throws ErrorException tm("AC€")
        @test_throws ArgumentError tm("ACGT", "AC€")
        @test_throws ArgumentError tm("AC€", "ACGT")
        @test SeqFold._is_self_complementary("ACGT", "TGCA")
        @test !SeqFold._is_self_complementary("ACGT", "ACGT")
        conds_na = MeltingConditions(1000, 1000, 50, 0, 0, 0, 0)
        conds_mg = MeltingConditions(1000, 1000, 0, 0, 0, 1.5, 0)
        conds_mix = MeltingConditions(1000, 1000, 0, 0, 10, 0.5, 0)
        @test SeqFold._tm_conditions_cache(SeqFold.TmWorkspace(conditions=conds_na)).mode == UInt8(1)
        @test SeqFold._tm_conditions_cache(SeqFold.TmWorkspace(conditions=conds_mg)).mode == UInt8(2)
        @test SeqFold._tm_conditions_cache(SeqFold.TmWorkspace(conditions=conds_mix)).mode == UInt8(3)
        for conds in (conds_na, conds_mg, conds_mix, MeltingConditions(1000, 1000, 0, 0, 2, 1.5, 2.0))
            @test tm_batch(["ACGTACGT"]; conditions=conds) == [tm("ACGTACGT"; conditions=conds)]
        end
        @test tm_batch(["acgtACGT"]) == [tm("acgtACGT")]
    end
end
