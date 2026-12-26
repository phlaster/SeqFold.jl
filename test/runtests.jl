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

function _randna(n)
    String(rand("AGTC", n))
end

function _randconds()
    MeltingConditions(
        100*rand(), 100*rand(), 100*rand(), 5*rand(), 5*rand(),5*rand(), 5*rand()
    )
end

function _gc(seq::String)
    seq = uppercase(seq)
    if !all(in("AGTC"), seq)
        throw(ArgumentError("Invalid DNA sequence"))
    end
    count(in("GC"), seq) / length(seq)
end

function verify_tm_cache(seq)
    seq2 = SeqFold.complement(seq)
    n = length(seq)
    
    for conds in [_randconds() for _ in 1:10]
        cache = SeqFold.tm_cache(seq, seq2, conditions=conds)
        @test count(isnan, cache) == (n^2 - n) ÷ 2 + n
        for _ in 1:10
            i = rand(1:n-2)
            j = min(i+rand(1:n÷2), n)
            direct_tm = tm(seq[i:j], seq2[i:j], conditions=conds)
            cache_tm = cache[i, j]
            @test isapprox(direct_tm, cache_tm, atol=0.1)
        end
    end
end

function verify_dg_cache(seq)
    n = length(seq)
    for temp in rand(-20:1e-5:120, 10)
        cache = SeqFold.dg_cache(seq, temp=temp)
        @test count(isnan, cache) == (n^2 - n) ÷ 2 + n
        last_dg = dg(seq, temp=temp)
        last_cache = cache[1, end]
        @test isapprox(last_dg, last_cache, atol=0.1)
    end
end

@testset "Gold parameter constants" begin
    rna_gold = GoldNNDBTurner2004.check(; verbose = false)
    @test rna_gold.checked == 12413
    @test isempty(rna_gold.failures)
    @test rna_gold.max_dg_err <= 0.08

    dna_gold = GoldSantaLucia2004DNA.check(; verbose = false)
    @test dna_gold.checked == 271
    @test isempty(dna_gold.failures)
    @test dna_gold.max_dg_err <= 0.08

    tmm_gold = GoldSantaLuciaPeyret2001.check(; verbose = false)
    @test tmm_gold.checked == 48
    @test isempty(tmm_gold.known)
    @test tmm_gold.corrected == ["GG/CG"]
    @test isempty(tmm_gold.failures)
    @test tmm_gold.max_dg_err <= 0.08

    tm_gold = GoldOwczarzy2008Tm.check(; verbose = false)
    @test tm_gold.abs_overall.n == 1270
    @test length(tm_gold.abs_by_table["Table4"]) == 516
    @test tm_gold.salt.n == 518
    @test isempty(tm_gold.failures)
    @test tm_gold.abs_overall.mae <= 2.0
    @test tm_gold.salt.mae <= 1.0

    tm2004_gold = GoldOwczarzy2004Tm.check(; verbose = false)
    @test tm2004_gold.abs_stats.n == 460
    @test tm2004_gold.salt.n == 368
    @test isempty(tm2004_gold.failures)
    @test tm2004_gold.abs_stats.mae <= 2.0
    @test tm2004_gold.salt.mae <= 1.0

    bomm_gold = GoldBommarito2000Tm.check(; verbose = false)
    @test bomm_gold.n == 38
    @test bomm_gold.overhang.n == 33
    @test bomm_gold.by_kind["dangle5"].n == 17
    @test bomm_gold.by_kind["dangle3"].n == 16
    @test bomm_gold.by_kind["core"].n == 5
    @test isempty(bomm_gold.failures)
    @test bomm_gold.overall.mae <= 2.0
    @test bomm_gold.overall.rms <= 2.5

    struct_gold = GoldArchiveIIStructures.check(; verbose = false)
    @test struct_gold.n == 80
    @test isempty(struct_gold.failures)
    @test struct_gold.mean_f1 >= 0.30
end

@testset "Aqua.jl" begin
    Aqua.test_all(SeqFold)
end

@testset "JET.jl" begin
    JET.test_package(SeqFold; target_modules = (SeqFold,))
end

@testset "types.jl" begin
    @testset "FoldElement" begin
        @test !isvalid(SeqFold.FoldElement())        # default: energy = -Inf
        @test !isvalid(SeqFold.STRUCT_DEFAULT)
        @test !isvalid(SeqFold.STRUCT_NULL)          # energy = Inf
        @test isvalid(SeqFold.FoldElement(0.0))
        @test isvalid(SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)]))
        # == compares energy, kind, pairings and detail
        el = SeqFold.FoldElement(-3.2, SeqFold.HAIRPIN, [(2, 7)], (0, 0))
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
        @test (SeqFold.get_energy(st), SeqFold.get_kind(st), SeqFold.get_pairs(st), SeqFold.get_detail(st)) == (-2.0, SeqFold.STACK, [(3, 4)], (7, 0))
    end

    @testset "MeltingConditions constructors" begin
        # Tuple and NamedTuple forms
        @test MeltingConditions((10, 0, 0, 0, 0, 5, 0)) == MeltingConditions(10, 0, 0, 0, 0, 5, 0)
        @test MeltingConditions(seq1_conc=10, seq2_conc=0, Na=0, K=0, Tris=10, Mg=0, dNTPs=0) == MeltingConditions(10, 0, 0, 0, 10, 0, 0)
        @test MeltingConditions((; seq1_conc=10, seq2_conc=0, Na=0, K=0, Tris=10, Mg=0, dNTPs=0)) == MeltingConditions(10, 0, 0, 0, 10, 0, 0)
        # Integer inputs are stored as Float64
        @test typeof(SeqFold.get_seq1_conc(MeltingConditions(10, 0, 0, 0, 0, 5, 0))) == Float64
        # Override of a preset, in place
        mc = MeltingConditions(:std; Na=100)
        @test (SeqFold.get_seq1_conc(mc), SeqFold.get_seq2_conc(mc), SeqFold.get_na(mc), SeqFold.get_k(mc), SeqFold.get_tris(mc), SeqFold.get_mg(mc), SeqFold.get_dntps(mc)) == (25.0, 25.0, 100.0, 0.0, 0.0, 0.0, 0.0)
        mc = MeltingConditions(:pcr; Mg=3.0, dNTPs=0.4)
        @test (SeqFold.get_mg(mc), SeqFold.get_dntps(mc), SeqFold.get_k(mc)) == (3.0, 0.4, 50.0)
        @test_throws ArgumentError MeltingConditions(:std; bogus=1)
        # Validation: low total concentration and no cations
        @test_throws ArgumentError MeltingConditions(0.0, 0.0, 50.0, 0.0, 0.0, 0.0, 0.0)
        @test_throws ArgumentError MeltingConditions(10.0, 10.0, 0.0, 0.0, 0.0, 0.0, 0.0)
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
            # tm_cache must agree with tm on palindromic (sub)sequences
            @test SeqFold.tm_cache("ATGCAT")[1, 6] == tm("ATGCAT")
            @test SeqFold.tm_cache("CATGCAT")[2, 7] == tm("ATGCAT")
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
        @test_throws DimensionMismatch SeqFold.tm_cache("AAAGC", "TTCG"; overhangs=true)

        # Symmetry uses the paired core, not the overhang tails.
        @test tm("AACGT", ".TGCA"; conditions=:std, overhangs=true) == -49.2
        @test SeqFold.tm_cache("AACGT", ".TGCA"; conditions=:std, overhangs=true)[1, end] == -49.2

        # tm_cache agrees with direct tm on valid overhang slices; invalid
        # core-length slices stay NaN and are not used as full-duplex entries.
        for (a, b, expected) in (("AAAGC", ".TTCG", -52.6),
                                 ("AAGCA", "TTCG.", -38.2),
                                 ("AAAGCA", ".TTCG.", -35.3))
            M = SeqFold.tm_cache(a, b; conditions=:std, overhangs=true)
            @test M[1, end] == expected
            @test M[1, end] == tm(a, b; conditions=:std, overhangs=true)
        end
        M5 = SeqFold.tm_cache("AAAGC", ".TTCG"; conditions=:std, overhangs=true)
        @test M5[2, 5] == tm("AAGC", "TTCG"; conditions=:std, overhangs=true)
        @test isnan(M5[1, 2])

        # Validation of gap placement and characters.
        @test_throws ArgumentError tm("AAG.C", "TTCGG"; overhangs=true) # internal gap
        @test_throws ArgumentError tm("AAGC", "T.CG"; overhangs=true) # internal gap
        @test_throws ArgumentError tm("AA.A", ".TTT"; overhangs=true) # gap-gap/mixed
        @test_throws ArgumentError tm("A.AGC", ".TTCG"; overhangs=true) # mixed terminal strands
        @test_throws ArgumentError tm("AAGC", "...G"; overhangs=true) # core length < 2
        @test_throws ArgumentError tm("AAAGC", ".TTNG"; overhangs=true) # bad char
        @test_throws ArgumentError tm("A", "."; overhangs=true) # too short
    end

    @testset "gc_cache" begin
        @testset "Basic functionality" begin
            for _ in 1:100
                n = rand(5:55)
                seq = _randna(n)
                M = SeqFold.gc_cache(seq)
                @test size(M) == (n, n)
                @test count(isnan, M) == (n^2 - n) ÷ 2

                isgc = Float64[c in "GC" for c in seq]
                @test isgc == diag(M)

                for _ in 1:n
                    i = rand(1:n-1)
                    j = min(n, i + rand(1:n÷2))

                    @test M[i,j] == _gc(seq[i:j])
                end
            end
        end
    end

    @testset "tm_cache" begin
        @testset "Throws" begin
            @test_throws MethodError SeqFold.tm_cache()
            @test_throws ArgumentError SeqFold.tm_cache("BAD NUCLEOTIDES")
            @test_throws ArgumentError SeqFold.tm_cache("A")
            @test_throws DimensionMismatch SeqFold.tm_cache("ACT", "ACGGT")
        end

        @testset "Verification" begin
            for seq in [_randna(rand(5:50)) for _ in 1:10]
                verify_tm_cache(seq)
            end
        end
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

@testset "fold.jl" begin
    @testset "dg" begin
        @test_throws ArgumentError dg("bad sequence")
        @test_throws ArgumentError dg("ATGCATGACGATUU")
        @test dg("ATGGATTTAGATAGAT") isa Float64
        structures = fold("AATTACGTTAC"; molecule=:dna)
        @test structures isa SeqFold.FoldResult
        @test SeqFold.get_sequence(structures) == "AATTACGTTAC"
        @test dg(structures) == dg("AATTACGTTAC"; molecule=:dna)

        @test_throws ArgumentError fold("A")
        @test_throws ArgumentError fold("TTTUUU")
        @test_throws ArgumentError fold("ATGCATGACGATUU")
        @test_throws ArgumentError dg("")
        @test_throws ArgumentError dg("ATCG", temp=-100.0)
        @test_throws ArgumentError dg("ATCG", temp=1000.0)
    end

    @testset "compact DP and dg_cache fast path" begin
        cases = [
            ("ACGTACGTACGTACGT", :dna),
            ("GCGCGCGCGCG", :dna),
            ("GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT", :dna),
            ("GCUCAGCUGGGAGAGC", :rna),
            ("AATTACGTTAC", :dna),
            ("GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC", :dna),
            ("GGGGGCAUAGCUCAGCUGGGAGAGCGCCUGCUUUGCACGCAGGAGGUCUGCGGUUCGAUCCCGCGCGCUCCCACCA", :rna),
        ]
        for (seq, mol) in cases
            v, w = SeqFold._cache(seq, 37.0; molecule=mol)
            @test all(x -> x isa SeqFold.DPState, v.cells)
            @test all(x -> x isa SeqFold.DPState, w.cells)
            @test all(x -> !(x isa SeqFold.FoldElement), v.cells)
            @test all(x -> !(x isa SeqFold.FoldElement), w.cells)
            n = length(seq)
            for i in 1:n, j in (i + 4):n
                esum, ri, rj = SeqFold._traceback_energy_sum(i, j, v, w)
                st = SeqFold._traceback(i, j, v, w)
                @test all(x -> x isa SeqFold.FoldElement, st)
                @test esum == sum(x -> SeqFold.get_energy(x), st)
                @test !isempty(st) && SeqFold.get_pairs(st[1])[1] == (ri, rj)
            end
            st_full = SeqFold._traceback(1, n, v, w)
            folded = fold(seq; molecule=mol)
            @test folded isa SeqFold.FoldResult
            @test SeqFold.get_sequence(folded) == uppercase(seq)
            @test st_full == SeqFold.get_elements(folded)
            if occursin("GTCGTTACATCT", seq) || occursin("CAUAGCUCAGC", seq)
                @test any(x -> SeqFold.get_kind(x) === SeqFold.BIFURCATION, st_full)
            end
            cache = SeqFold.dg_cache(seq; molecule=mol)
            for i in 1:n, j in (i + 1):n
                want = j - i < 4 ? Inf : sum(x -> SeqFold.get_energy(x), SeqFold._traceback(i, j, v, w))
                @test cache[i, j] == want
            end
        end

        # Isolated-pair sentinel state (1600.0 kcal/mol) remains compact DPState
        # and is materialized only when traceback reaches it.
        v_iso, w_iso = SeqFold._cache("AATTACGTTAC", 37.0; molecule=:dna)
        @test any(x -> SeqFold.get_energy(x) == 1600.0 && SeqFold.get_kind(x) === SeqFold.ISOLATED, w_iso.cells) ||
              any(x -> SeqFold.get_energy(x) == 1600.0 && SeqFold.get_kind(x) === SeqFold.ISOLATED, v_iso.cells)

        # Equal-energy ties keep the first candidate (strict `<` in _min_struct).
        a = SeqFold.DPState(-1.0, SeqFold.STACK, (0, 0), 2, 3)
        b = SeqFold.DPState(-1.0, SeqFold.HAIRPIN, (0, 0))
        c = SeqFold.DPState(-2.0, SeqFold.STACK, (0, 0), 4, 5)
        @test SeqFold._min_struct(a, b) === a
        @test SeqFold._min_struct(b, a) === b
        @test SeqFold._min_struct(a, c) === c

        # Simple states must compare without touching the branch arena; only
        # BIFURCATION states compare their branch-pair slices there.
        empty_store = SeqFold.DPStore()
        sa = SeqFold.DPState(-1.0, SeqFold.STACK, (0, 0), 2, 3)
        sb = SeqFold.DPState(-1.0, SeqFold.STACK, (0, 0), 2, 3)
        @test SeqFold._dp_equal(empty_store, sa, sb)
        push!(empty_store.branches, (1, 8), (2, 7))
        ba = SeqFold._dp_branch_state(-2.0, SeqFold.BIFURCATION, (0, 2), 1, 2)
        bb = SeqFold._dp_branch_state(-2.0, SeqFold.BIFURCATION, (0, 2), 1, 2)
        push!(empty_store.branches, (3, 6), (4, 5))
        bc = SeqFold._dp_branch_state(-2.0, SeqFold.BIFURCATION, (0, 2), 3, 2)
        @test SeqFold._dp_equal(empty_store, ba, bb)
        @test !SeqFold._dp_equal(empty_store, ba, bc)

        # Packed DP cells are isbits and workspace scratch caches are reused/reset.
        @test isbitstype(SeqFold.DPState)
        @test sizeof(SeqFold.DPState) <= 32
        @test SeqFold._thermo_context(310.15, SeqFold.RNA_ENERGIES) ===
              SeqFold._thermo_context(310.15, SeqFold.RNA_ENERGIES)
        scratch = SeqFold.FoldScratch(8)
        vc1, wc1 = SeqFold._scratch_caches!(scratch, 8)
        vc1[1][4] = SeqFold.DPState(-1.0)
        push!(vc1.store.branches, (1, 8))
        vc2, wc2 = SeqFold._scratch_caches!(scratch, 8)
        @test vc1 === vc2 && wc1 === wc2
        @test all(x -> x == SeqFold.STRUCT_DEFAULT, vc2.cells)
        @test all(x -> x == SeqFold.STRUCT_DEFAULT, wc2.cells)
        @test isempty(vc2.store.branches)
    end

    @testset "encoded hairpin/terminal-mismatch lookups" begin
        # Every table entry must round-trip through the dense encoded LUTs.
        for (shape, lut) in (
            (SeqFold.DNA_ENERGIES.SPECIAL_HAIRPIN_LOOPS, SeqFold.DNA_SPECIAL_HAIRPIN_LUT),
            (SeqFold.DNA_ENERGIES.TRI_TETRA_LOOPS, SeqFold.DNA_TRI_TETRA_LUT),
            (SeqFold.RNA_ENERGIES.SPECIAL_HAIRPIN_LOOPS, SeqFold.RNA_SPECIAL_HAIRPIN_LUT),
            (SeqFold.RNA_ENERGIES.TRI_TETRA_LOOPS, SeqFold.RNA_TRI_TETRA_LUT),
        )
            for (k, (dh, ds)) in shape
                code = UInt8[SeqFold._base4(c) for c in k]
                found, h, s = SeqFold._lookup_hairpin(lut, code, 1, length(k))
                @test found && h == dh && s == ds
            end
        end
        temp = 310.15
        for (emap, lut) in (
            (SeqFold.DNA_ENERGIES, SeqFold.DNA_TMM_LUT),
            (SeqFold.RNA_ENERGIES, SeqFold.RNA_TMM_LUT),
        )
            sd = SeqFold._seqdata("ACGTACGTACGTACGT", SeqFold._thermo_context(temp + 0.5, emap))
            for (k, (dh, ds)) in emap.TERMINAL_MM
                length(k) == 5 && k[3] == '/' || continue
                idx = SeqFold._bp_index(SeqFold._base4(k[1]), SeqFold._base4(k[2]),
                                        SeqFold._base4(k[4]), SeqFold._base4(k[5]))
                e = SeqFold._terminal_mm_energy(sd, idx, temp + 0.5, emap)
                @test e == SeqFold._d_g(dh, ds, temp + 0.5)
            end
        end
    end

    @testset "salt correction" begin
        temp = 37.0 + 273.15
        ctx_ref = SeqFold._thermo_context(temp, SeqFold.DNA_ENERGIES)
        ctx_salt = SeqFold._thermo_context(temp, SeqFold.DNA_ENERGIES; salt=115.0)
        @test ctx_ref.salt_dg_step == 0.0
        @test ctx_ref !== ctx_salt
        @test SeqFold._thermo_context(temp, SeqFold.DNA_ENERGIES; salt=115.0) === ctx_salt
        expected_step = -temp * 0.368 * log(0.115) / 1000.0
        @test isapprox(ctx_salt.salt_dg_step, expected_step, atol=1e-12)
        # SantaLucia & Hicks 2004 worked example: 6-bp duplex, 5 stacks at
        # 0.115 M Na+ shifts ΔG37 by about 1.233 kcal/mol.
        @test isapprox(5 * ctx_salt.salt_dg_step, -0.114 * 5 * log(0.115), atol=3e-3)

        # Temperature scaling: the entropy correction itself is T-independent,
        # so the free-energy step must scale linearly with temperature.
        temp20 = 20.0 + 273.15
        ctx_salt20 = SeqFold._thermo_context(temp20, SeqFold.DNA_ENERGIES; salt=115.0)
        expected_step20 = -temp20 * 0.368 * log(0.115) / 1000.0
        @test isapprox(ctx_salt20.salt_dg_step, expected_step20, atol=1e-12)
        @test isapprox(ctx_salt20.salt_dg_step / ctx_salt.salt_dg_step,
                       temp20 / temp, atol=1e-12)

        s = "GCGCGCGCGCG"
        @test fold(s; molecule=:dna) == fold(s; molecule=:dna, salt=1000)
        @test dg(s; molecule="dna", salt=115) == dg(s; molecule=:dna, salt=115)
        @test fold(s; molecule="dna", salt=115) == fold(s; molecule=:dna, salt=115)
        d20_ref = dg(s; molecule=:dna, temp=20)
        d20_salt = dg(s; molecule=:dna, temp=20, salt=115)
        @test d20_salt > d20_ref
        @test d20_salt != d20_ref
        d0 = dg(s; molecule=:dna)
        d1100 = dg(s; molecule=:dna, salt=1100)
        d1000 = dg(s; molecule=:dna, salt=1000)
        d115 = dg(s; molecule=:dna, salt=115)
        d50 = dg(s; molecule=:dna, salt=50)
        @test d0 == d1000
        @test d50 >= d115 >= d1000 >= d1100
        @test fold(s; molecule=:dna, salt=50) isa SeqFold.FoldResult

        c0 = SeqFold.dg_cache(s; molecule=:dna)
        c115 = SeqFold.dg_cache(s; molecule=:dna, salt=115)
        v, w = SeqFold._cache(s, 37.0; molecule=:dna, salt=115)
        n = length(s)
        for i in 1:n, j in (i + 4):n
            esum, _, _ = SeqFold._traceback_energy_sum(i, j, v, w)
            @test c115[i, j] == esum
        end
        @test isapprox(c115[1, end], d115, atol=0.1)
        @test c115[1, end] != c0[1, end]

        @test_throws ArgumentError fold("GCUCAGCUGGGAGAGC"; molecule=:rna, salt=115)
        @test_throws ArgumentError dg("GCGCGCGCGCG"; salt=115) # :auto resolves to RNA
        @test_throws ArgumentError SeqFold.dg_cache("GCGCGCGCGCG"; salt=115)
        @test fold("GCUCAGCUGGGAGAGC"; molecule=:rna) ==
              fold("GCUCAGCUGGGAGAGC"; molecule=:rna, salt=nothing)
        for bad in (40, 1101, 0, -100, Inf, NaN, "115")
            @test_throws ArgumentError fold(s; molecule=:dna, salt=bad)
            @test_throws ArgumentError dg(s; molecule=:dna, salt=bad)
            @test_throws ArgumentError SeqFold.dg_cache(s; molecule=:dna, salt=bad)
        end
    end

    @testset "dg_cache" begin
        @testset "Throws" begin
            @test_throws MethodError SeqFold.dg_cache()
            @test_throws ArgumentError SeqFold.dg_cache("BAD NUCLEOTIDES")
            @test_throws ArgumentError SeqFold.dg_cache("A")
        end

        @testset "Verification" begin
            for seq in [_randna(rand(10:50)) for _ in 1:10]
                verify_dg_cache(seq)
            end
        end
    end


    @testset "fold throws" begin
        @test_throws ArgumentError fold("bad sequence")
        @test_throws ArgumentError fold("A")
        @test_throws ArgumentError fold("TTTUUU")
        @test_throws ArgumentError fold("ATGCATGACGATUU")
        @test_throws ArgumentError fold("")
        @test_throws ArgumentError fold("ATCG", temp=-100.0)
        @test_throws ArgumentError fold("ATCG", temp=1000.0)
    end

    @testset "_cache throws" begin
        @test_throws ArgumentError SeqFold._cache("bad sequence", 37)
        @test_throws ArgumentError SeqFold._cache("A", 37)
        @test_throws ArgumentError SeqFold._cache("TTTUUU", 37)
        @test_throws ArgumentError SeqFold._cache("ATGCATGACGATUU", 37)
        @test_throws ArgumentError SeqFold._cache("", 37)
        @test_throws ArgumentError SeqFold._cache("ATCG", -100.0)
        @test_throws ArgumentError SeqFold._cache("ATCG", 1000.0)
    end

    @testset "fold_dna" begin
        # unafold's estimates for free energy estimates of DNA oligos
        unafold_dgs = Dict(
            "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC" => -10.94,  # three branched structure
            "GGGAGGTCGCTCCAGCTGGGAGGAGCGTTGGGGGTATATACCCCCAACACCGGTACTGATCCGGTGACCTCCC" => -23.4,  # four branched structure
            "CGCAGGGAUACCCGCG" => -3.8,
            "TAGCTCAGCTGGGAGAGCGCCTGCTTTGCACGCAGGAGGT" => -6.85,
            "GGGGGCATAGCTCAGCTGGGAGAGCGCCTGCTTTGCACGCAGGAGGTCTGCGGTTCGATCCCGCGCGCTCCCACCA" => -15.50,
            "TGAGACGGAAGGGGATGATTGTCCCCTTCCGTCTCA" => -18.10,
            "ACCCCCTCCTTCCTTGGATCAAGGGGCTCAA" => -3.65,
        )

        for (seq, ufold) in unafold_dgs
            d = dg(seq)

            # accepting a 60% difference
            delta = abs(0.6 * min(d, ufold))
            @test isapprox(d, ufold, atol=delta)
        end
    end

    @testset "molecule keyword" begin
        # :auto detection: T -> DNA, U -> RNA, A/C/G only -> RNA (historical rule)
        @test dg("ACGTACGTACGT") == dg("ACGTACGTACGT"; molecule=:dna)
        @test dg("ACGUACGUACGU") == dg("ACGUACGUACGU"; molecule=:rna)
        @test dg("GCGCGCGCGCG") == dg("GCGCGCGCGCG"; molecule=:rna) == -3.0
        # T-less DNA primers must be foldable with DNA tables explicitly
        @test dg("GCGCGCGCGCG"; molecule=:dna) == -1.6
        @test dg("GGGGCCCCGGGG"; molecule=:dna) == 0.9
        @test dg("GCGCGCGCGCGCGCGC"; molecule=:dna) == -7.5
        @test isapprox(SeqFold.dg_cache("GCGCGCGCGCG"; molecule=:dna)[1, end], -1.6; atol=1e-9)
        @test dg("GCGCGCGCGCG"; molecule=:auto) == dg("GCGCGCGCGCG")
        # Explicit molecule validates the alphabet strictly
        @test_throws ArgumentError dg("ACGTACGTACGT"; molecule=:rna)
        @test_throws ArgumentError dg("ACGUACGUACGU"; molecule=:dna)
        @test_throws ArgumentError dg("GCGCGCGCGCG"; molecule=:protein)
        @test_throws ArgumentError fold("GCGCGCGCGCG"; molecule=:dna2)
        @test_throws ArgumentError SeqFold.dg_cache("GCGCGCGCGCG"; molecule=:rna2)
        # String form, for juliacall/JuliaCall callers
        @test dg("GCGCGCGCGCG"; molecule="dna") == -1.6
        @test dg("GCGCGCGCGCG"; molecule="rna") == -3.0
        @test dg("GCGCGCGCGCG"; molecule="auto") == -3.0
        @test_throws ArgumentError dg("GCGCGCGCGCG"; molecule="protein")
        @test_throws TypeError dg("GCGCGCGCGCG"; molecule=1)
        # Short sequences: no hairpin possible, placeholder energy -Inf
        @test dg("ACGT") == -Inf
        @test dg("AT") == -Inf
        c = SeqFold.dg_cache("ACGT")
        @test all(isinf, [c[1, 2], c[1, 3], c[1, 4], c[2, 3], c[2, 4], c[3, 4]])
    end

    @testset "fold_rna" begin
        # unafold's estimates for free energy estimates of RNA oligos
        # most tests available at https://github.com/jaswindersingh2/SPOT-RNA/blob/master/sample_inputs/batch_seq.fasta  
        unafold_dgs = Dict(
            "ACCCCCUCCUUCCUUGGAUCAAGGGGCUCAA" => -9.5,
            "AGGGAAAAUCCC" => -3.3,
            "GCUUACGAGCAAGUUAAGCAAC" => -4.6,
            "UGGGAGGUCGUCUAACGGUAGGACGGCGGACUCUGGAUCCGCUGGUGGAGGUUCGAGUCCUCCCCUCCCAGCCA" => -32.8,
            "GGGCGAUGAGGCCCGCCCAAACUGCCCUGAAAAGGGCUGAUGGCCUCUACUG" => -20.7,
            "GGGGGCAUAGCUCAGCUGGGAGAGCGCCUGCUUUGCACGCAGGAGGUCUGCGGUUCGAUCCCGCGCGCUCCCACCA" => -31.4,
            "CAGCGCGGCGGGCGGGAGUCCGGCGCGCCCUCCAUCCCCGGCGGCGUCGGCAAGGAGUAG" => -18.26,
        )

        for (seq, ufold) in unafold_dgs
            d = dg(seq)

            # accepting a 30% difference
            delta = abs(0.3 * min(d, ufold))
            @test isapprox(d, ufold, atol=delta)
        end

        # These two sequences contain 1x1/2x2 internal loops. The old
        # simplified seqfold.py approximation happened to match UNAFold
        # estimates; NNDB Turner-2004 internal-loop tables (validated in
        # test/gold) intentionally change their MFE energies.
        turner2004_regression = Dict(
            "AAGGGGUUGGUCGCCUCGACUAAGCGGCUUGGAAUUCC" => -4.0,
            "UUGGAGUACACAACCUGUACACUCUUUC" => -2.3,
        )
        for (seq, expected) in turner2004_regression
            @test isapprox(dg(seq), expected; atol=0.2)
        end
    end

    @testset "dot_bracket" begin
        seq = "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC"
        structs = fold(seq)

        @test dot_bracket(structs) == "((((((((.((((......))))..((((.......)))).))))))))"

        seq = "ACGCTCACCGTGCCCAGTGAGCGA"
        structs = fold(seq)
        @test length(seq) == length(dot_bracket(structs))
    end

    @testset "_multibranch" begin
        seq = "GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC"  # three branch

        structs = fold(seq)
        @test any(s -> SeqFold.get_kind(s) === SeqFold.BIFURCATION && (8, 42) in SeqFold.get_pairs(s), structs)

        # Turner-2004 multibranch parameters changed MFE for the former
        # compact RNA case; this sequence folds as a multibranch RNA.
        seq = "GGGGGCAUAGCUCAGCUGGGAGAGCGCCUGCUUUGCACGCAGGAGGUCUGCGGUUCGAUCCCGCGCGCUCCCACCA"

        structs = fold(seq)
        @test any(s -> SeqFold.get_kind(s) === SeqFold.BIFURCATION && (2, 74) in SeqFold.get_pairs(s), structs)
    end

    @testset "_pair" begin
        seq = "ATGGAATAGTG"
        @test SeqFold._pair(seq, 1, 2, 10, 11) == "AT/TG"
    end

    @testset "_stack" begin
        seq = "GCUCAGCUGGGAGAGC"
        temp = 37+273.15

        @test isapprox(SeqFold._stack(seq, 2, 3, 15, 14, temp, SeqFold.RNA_ENERGIES), -2.1, atol=0.1)
    end

    @testset "_bulge" begin
        # mock bulge of CAT on one side and AG on other
        # from pg 429 of SantaLucia, 2004
        seq = "ACCCCCATCCTTCCTTGAGTCAAGGGGCTCAA"

        pair_dg = SeqFold._bulge(seq, 6, 8, 19, 18, 37+273.15, SeqFold.DNA_ENERGIES)
        @test isapprox(pair_dg, 3.22, atol=0.4)
    end

    @testset "_hairpin" begin
        # hairpin = "CCTTGG"
        seq = "ACCCCCTCCTTCCTTGGATCAAGGGGCTCAA"
        i = 12
        j = 17
        temp = 37+273.15
        hairpin_dg = SeqFold._hairpin(seq, i, j, temp, SeqFold.DNA_ENERGIES)
        # CCTTGG is a SantaLucia 2004 supplemental Table S1 tetraloop
        # (ΔG = -0.8 kcal/mol bonus); total = 3.5 - 0.8 = 2.7.
        @test isapprox(hairpin_dg, 2.7, atol=0.1)

        # from page 428 of SantaLucia, 2004
        # hairpin = "CGCAAG"
        seq = "ACCCGCAAGCCCTCCTTCCTTGGATCAAGGGGCTCAA"
        i = 4
        j = 9
        hairpin_dg = SeqFold._hairpin(seq, i, j, temp, SeqFold.DNA_ENERGIES)
        @test isapprox(hairpin_dg, 0.67, atol=0.1)

        seq = "CUUUGCACG"
        i = 1
        j = 9
        hairpin_dg = SeqFold._hairpin(seq, i, j, temp, SeqFold.RNA_ENERGIES)
        @test isapprox(hairpin_dg, 4.5, atol=0.2)
    end

    @testset "_internal_loop" begin
        seq = "ACCCCCTCCTTCCTTGGATCAAGGGGCTCAA"
        i = 7
        j = 22
        temp = 37+273.15
        dg_val = SeqFold._internal_loop(seq, i, i + 4, j, j - 4, temp, SeqFold.DNA_ENERGIES)
        @test isapprox(dg_val, 3.5, atol=0.1)
    end

    @testset "_w!" begin
        test_cases = [
            ("GCUCAGCUGGGAGAGC", -3.8),
            ("CCUGCUUUGCACGCAGG", -6.4),
            ("GCGGUUCGAUCCCGC", -4.2)
        ]

        for (seq, expected_e) in test_cases
            i = 1
            j = length(seq)
            temp = 37 + 273.15
            n = length(seq)
            v_cache, w_cache = SeqFold._new_caches(n)
            str = SeqFold._w!(seq, i, j, temp, v_cache, w_cache, SeqFold.RNA_ENERGIES)
            @test isapprox(SeqFold.get_energy(str), expected_e, atol=0.2)
        end
    end

    @testset "_w! wrapper matches fold" begin
        for (seq, emap) in [
            ("GCUCAGCUGGGAGAGC", SeqFold.RNA_ENERGIES),
            ("GGGAGGTCGTTACATCTGGGTAACACCGGTACTGATCCGGTGACCTCCC", SeqFold.DNA_ENERGIES),
        ]
            n = length(seq)
            temp = 37 + 273.15
            v_cache, w_cache = SeqFold._new_caches(n)
            str = SeqFold._w!(seq, 1, n, temp, v_cache, w_cache, emap)
            structs = fold(seq)
            @test isapprox(SeqFold.get_energy(str), sum(SeqFold.get_energy(s) for s in structs); atol=0.2)
        end
    end

    @testset "fallback and validation paths" begin
        temp = 310.15
        _mkseq(n, placements) = begin
            chars = fill('A', n)
            for (idx, ch) in placements
                chars[idx] = ch
            end
            String(chars)
        end
        _keyseq(n, key, pos) = _mkseq(n, [
            (pos[1], key[1]), (pos[2], key[2]),
            (pos[3], key[4]), (pos[4], key[5]),
        ])

        for emap in (SeqFold.RNA_ENERGIES, SeqFold.DNA_ENERGIES)
            nnkey = first(k for k in keys(emap.NN) if length(k) == 5)
            immkey = first(k for k in keys(emap.INTERNAL_MM) if length(k) == 5)
            tmmkey = first(k for k in keys(emap.TERMINAL_MM) if length(k) == 5 && !haskey(emap.NN, k))

            seq = _keyseq(16, nnkey, (3, 4, 14, 13))
            sd = SeqFold._seqdata(seq, SeqFold._thermo_context(temp, emap))
            fresh = SeqFold._seqdata(seq, SeqFold._thermo_context(temp + 0.5, emap))
            @test SeqFold._stack(sd, 3, 4, 14, 13, temp + 0.5, emap) ==
                  SeqFold._stack(fresh, 3, 4, 14, 13, temp + 0.5, emap)
            @test SeqFold._stack_internal4(sd, 3, 4, 14, 13, temp + 0.5, emap) ==
                  SeqFold._stack_internal4(fresh, 3, 4, 14, 13, temp + 0.5, emap)

            seqimm = _keyseq(16, immkey, (3, 4, 14, 13))
            sdimm = SeqFold._seqdata(seqimm, SeqFold._thermo_context(temp, emap))
            freshimm = SeqFold._seqdata(seqimm, SeqFold._thermo_context(temp + 0.5, emap))
            @test SeqFold._stack(sdimm, 3, 4, 14, 13, temp + 0.5, emap) ==
                  SeqFold._stack(freshimm, 3, 4, 14, 13, temp + 0.5, emap)
            @test SeqFold._stack_internal4(sdimm, 3, 4, 14, 13, temp + 0.5, emap) ==
                  SeqFold._stack_internal4(freshimm, 3, 4, 14, 13, temp + 0.5, emap)

            # boundary modes: i==1 && j==n, i>1 && j==n, i==1 && j<n
            for (n, pos, call) in [
                (6, (1, 2, 6, 5), (1, 2, 6, 5)),
                (8, (2, 3, 8, 7), (2, 3, 8, 7)),
                (8, (1, 2, 6, 5), (1, 2, 6, 5)),
            ]
                skey = _keyseq(n, tmmkey, pos)
                sd = SeqFold._seqdata(skey, SeqFold._thermo_context(temp, emap))
                fr = SeqFold._seqdata(skey, SeqFold._thermo_context(temp + 0.5, emap))
                @test SeqFold._stack(sd, call..., temp + 0.5, emap) ==
                      SeqFold._stack(fr, call..., temp + 0.5, emap)
                # also cover the canonical NN path at the same boundary
                snn = _keyseq(n, nnkey, pos)
                sdnn = SeqFold._seqdata(snn, SeqFold._thermo_context(temp, emap))
                frnn = SeqFold._seqdata(snn, SeqFold._thermo_context(temp + 0.5, emap))
                @test SeqFold._stack(sdnn, call..., temp + 0.5, emap) ==
                      SeqFold._stack(frnn, call..., temp + 0.5, emap)
            end

            dekey = first(k for k in keys(emap.DE) if startswith(k, "."))
            sded = _mkseq(8, [(2, dekey[2]), (5, dekey[5]), (6, dekey[4])])
            sdde = SeqFold._seqdata(sded, SeqFold._thermo_context(temp, emap))
            frde = SeqFold._seqdata(sded, SeqFold._thermo_context(temp + 0.5, emap))
            @test SeqFold._stack(sdde, -1, 2, 6, 5, temp + 0.5, emap) ==
                  SeqFold._stack(frde, -1, 2, 6, 5, temp + 0.5, emap)
        end

        # Shared read-only thermo context and reusable scratch
        ctx = SeqFold._thermo_context(temp, SeqFold.RNA_ENERGIES)
        scratch_shared = SeqFold.FoldScratch(4)
        sd_a = SeqFold._seqdata("ACGU", ctx, scratch_shared)
        sd_b = SeqFold._seqdata("AGCU", ctx, scratch_shared)
        @test sd_a.ctx === ctx === sd_b.ctx
        @test sd_a.scratch === scratch_shared === sd_b.scratch
        @test SeqFold._stack(sd_a, -1, 1, 4, 3, temp, SeqFold.RNA_ENERGIES) ==
              SeqFold._stack(sd_b, -1, 1, 4, 3, temp, SeqFold.RNA_ENERGIES)

        # Workspace growth and large-query extrapolation fallback
        sd = SeqFold._seqdata("ACGTACGT")
        scratch = sd.scratch
        old_len = length(scratch.bufs)
        scratch.depth = old_len
        buf = SeqFold._acquire_branch_buf!(scratch)
        @test isempty(buf)
        @test length(scratch.bufs) == old_len + 1
        SeqFold._release_branch_buf!(scratch)
        @test SeqFold._j_s(5000, 30, 0.0, temp) ≈
              2.44 * 1.9872e-3 * temp * log(5000 / 30)
        @test SeqFold._j_s(40, 20, 0.0, temp) ≈
              2.44 * 1.9872e-3 * temp * log(2)

        # Boundary short W interval and partial cache energy restoration
        short = "GCUC"
        n = length(short)
        vc, wc = SeqFold._new_caches(n)
        @test SeqFold._w!(short, 1, 4, temp, vc, wc, SeqFold.RNA_ENERGIES) === SeqFold.STRUCT_NULL

        seq16 = "GCUCAGCUGGGAGAGC"
        sd16 = SeqFold._seqdata(seq16, SeqFold._thermo_context(temp, SeqFold.RNA_ENERGIES))
        n16 = length(seq16)
        vc16, wc16 = SeqFold._new_caches(n16)
        vc16[2][3] = SeqFold.DPState(-1.0)
        wc16[2][3] = SeqFold.DPState(-1.0)
        SeqFold._fill_range!(sd16, 1, 4, temp, vc16, wc16, SeqFold.RNA_ENERGIES)
        @test wc16[1][4] === SeqFold.STRUCT_NULL
        @test SeqFold.get_energy(vc16[2][3]) == -1.0
        @test SeqFold.get_energy(wc16[2][3]) == -1.0

        # Validation/error paths in energy functions
        @test_throws ErrorException SeqFold._hairpin("ACGUGG", 1, 6, temp, SeqFold.RNA_ENERGIES)
        @test_throws ErrorException SeqFold._bulge("ACGTACGT", 1, 2, 8, 7, temp, SeqFold.RNA_ENERGIES)
        @test_throws ArgumentError SeqFold._rna_pair_idx('A', 'A')
        seqloop = "ACCCCCTCCTTCCTTGGATCAAGGGGCTCAA"
        sdloop = SeqFold._seqdata(seqloop, SeqFold._thermo_context(temp, SeqFold.RNA_ENERGIES))
        @test isapprox(
            SeqFold._internal_loop_rna(sdloop, 7, 11, 22, 18, temp, SeqFold.RNA_ENERGIES, 3, 3),
            SeqFold._internal_loop_rna(seqloop, 7, 11, 22, 18, temp, SeqFold.RNA_ENERGIES, 3, 3);
            atol=0.0,
        )
        @test_throws ErrorException SeqFold._internal_loop(seqloop, 7, 8, 22, 21, temp, SeqFold.RNA_ENERGIES)
        @test SeqFold._base4('X') == 0

        # Tm fallback/error paths
        @test isfinite(SeqFold.tm("GCAA", "CCAA"))
        @test isfinite(SeqFold.tm("AGCAA", "ACCAA"))
        @test size(SeqFold.tm_cache("AGCAA", "ACCAA")) == (5, 5)
        @test size(SeqFold.tm_cache("AAAA", "CCCC")) == (4, 4)
        @test_throws ArgumentError SeqFold.MeltingConditions(
            seq1_conc=10, seq2_conc=10, Na=0, K=0, Tris=0, Mg=0, dNTPs=0,
        )
        @test_throws ArgumentError SeqFold.MeltingConditions(SeqFold.MeltingConditions(:std); bogus=1)
        mgonly = SeqFold.MeltingConditions(seq1_conc=250, seq2_conc=0, Na=0, K=0, Tris=0, Mg=5, dNTPs=0)
        @test isfinite(SeqFold._calc_tm(0.0, 0.0, 0.5, 4, mgonly))
    end
end

@testset "batch.jl" begin
    @testset "workspaces" begin
        ws_tm = SeqFold.TmWorkspace(conditions = :pcr)
        @test ws_tm isa SeqFold.AbstractBatchWorkspace
        @test SeqFold.get_conditions(ws_tm) == MeltingConditions(:pcr)
        @test SeqFold.get_conditions(SeqFold.TmWorkspace(:std)) == MeltingConditions(:std)
        @test SeqFold.get_conditions(SeqFold.TmWorkspace(; conditions = "std", Na = 100)) == MeltingConditions(:std; Na = 100)
        @test SeqFold.get_overhangs(SeqFold.TmWorkspace(conditions = :std, overhangs = true))
        @test !SeqFold.get_overhangs(SeqFold.TmWorkspace(conditions = :std))
        @test SeqFold.get_overhangs(SeqFold.TmWorkspace(:std; overhangs = true))
        @test_throws MethodError SeqFold.TmWorkspace(conditions = :bogus)
        @test_throws ArgumentError SeqFold.TmWorkspace(:std; bogus = 1)

        ws_f = SeqFold.FoldWorkspace(temp = 37.0, molecule = :dna)
        @test ws_f isa SeqFold.AbstractBatchWorkspace
        @test (SeqFold.get_temp(ws_f), SeqFold.get_molecule(ws_f), SeqFold.get_salt(ws_f)) == (37.0, :dna, nothing)
        @test SeqFold.get_molecule(SeqFold.FoldWorkspace(20.0, "rna")) === :rna
        @test SeqFold.get_salt(SeqFold.FoldWorkspace(37.0, :dna, 115)) == 115.0
        @test SeqFold.get_salt(SeqFold.FoldWorkspace(temp = 37.0, molecule = :auto, salt = 115)) == 115.0
        @test_throws ArgumentError SeqFold.FoldWorkspace(molecule = :rna, salt = 115)
        @test_throws ArgumentError SeqFold.FoldWorkspace(molecule = :dna, salt = 40)
        @test_throws ArgumentError SeqFold.FoldWorkspace(temp = 200.0)
        @test_throws ArgumentError SeqFold.FoldWorkspace(molecule = :protein)
        @test_throws ArgumentError SeqFold.FoldWorkspace(molecule = 1)
        @test_throws ArgumentError SeqFold.FoldWorkspace(molecule = "protein")
        ws_multi = SeqFold.FoldWorkspace(temp = 37.0, molecule = :auto)
        SeqFold._prepare_workspace_threads!(ws_multi, 2)
        @test length(SeqFold._fold_scratches(ws_multi)) == 2
        @test SeqFold._fold_ctx_dna(ws_multi) !== nothing && SeqFold._fold_ctx_rna(ws_multi) !== nothing
        @test SeqFold._workspace_scratch!(ws_multi, 2) === SeqFold._fold_scratches(ws_multi)[2]
    end

    @testset "workspace show" begin
        ws_tm = SeqFold.TmWorkspace(conditions = :pcr)
        @test sprint(show, ws_tm) == "TmWorkspace(:pcr)"
        @test sprint(show, SeqFold.TmWorkspace(conditions = :std)) == "TmWorkspace(:std)"
        @test sprint(show, SeqFold.TmWorkspace(conditions = :pcr; Mg = 3.0)) == "TmWorkspace(custom)"
        @test sprint(show, SeqFold.TmWorkspace(conditions = :std, overhangs = true)) ==
              "TmWorkspace(:std, overhangs=true)"
        @test occursin("overhangs: true",
                       sprint(show, MIME"text/plain"(), SeqFold.TmWorkspace(conditions = :std, overhangs = true)))
        rich_tm = sprint(show, MIME"text/plain"(), ws_tm)
        @test occursin("TmWorkspace", rich_tm)
        @test occursin("conditions:", rich_tm)
        @test occursin("MeltingConditions (PCR preset)", rich_tm)
        @test !occursin("\e[", rich_tm)

        ws_f = SeqFold.FoldWorkspace(temp = 37.0, molecule = :auto)
        @test sprint(show, ws_f) == "FoldWorkspace(temp=37.0, molecule=:auto)"
        ws_salt = SeqFold.FoldWorkspace(temp = 37.0, molecule = :dna, salt = 115)
        @test sprint(show, ws_salt) == "FoldWorkspace(temp=37.0, molecule=:dna, salt=115.0)"
        @test occursin("salt: 115.0 mM", sprint(show, MIME"text/plain"(), ws_salt))
        rich_f = sprint(show, MIME"text/plain"(), ws_f)
        @test occursin("salt: nothing (1 M NaCl reference)", rich_f)
        @test occursin("temperature: 37.0 °C", rich_f)
        @test occursin("molecule: :auto", rich_f)
        @test occursin("cached contexts: none", rich_f)
        @test occursin("scratch buffers: 1", rich_f)
        @test !occursin("\e[", rich_f)
        SeqFold._prepare_workspace_threads!(ws_f, 2)
        @test occursin("cached contexts: dna, rna", sprint(show, MIME"text/plain"(), ws_f))
        @test occursin("scratch buffers: 2", sprint(show, MIME"text/plain"(), ws_f))

        buf = IOBuffer()
        show(IOContext(buf, :color => true), MIME"text/plain"(), ws_f)
        @test occursin("\e[", String(take!(buf)))
        buf2 = IOBuffer()
        show(IOContext(buf2, :color => true), ws_tm)
        @test occursin("\e[", String(take!(buf2)))
    end

    @testset "ntasks" begin
        n = Threads.nthreads()
        @test SeqFold._resolve_ntasks(1) == 1
        @test SeqFold._resolve_ntasks(1.0) == 1
        @test SeqFold._resolve_ntasks(n) == n
        @test SeqFold._resolve_ntasks(:half) == max(1, n ÷ 2)
        @test SeqFold._resolve_ntasks("half") == max(1, n ÷ 2)
        @test SeqFold._resolve_ntasks(:all) == n
        @test SeqFold._resolve_ntasks("all") == n
        @test_throws ArgumentError SeqFold._resolve_ntasks(0)
        @test_throws ArgumentError SeqFold._resolve_ntasks(-1)
        @test_throws ArgumentError SeqFold._resolve_ntasks(n + 1)
        @test_throws ArgumentError SeqFold._resolve_ntasks(:bogus)
        @test_throws ArgumentError SeqFold._resolve_ntasks("bogus")
        @test_throws ArgumentError SeqFold._resolve_ntasks(1.5)
        # internal parallel helper (also covers the multi-task branch on 1-thread Julia)
        seen = zeros(Int, 6)
        @test SeqFold._batch_foreach_task((t, i) -> (seen[i] = i), 6, 2) === nothing
        @test seen == collect(1:6)
        @test SeqFold._batch_foreach_task((t, i) -> error("never"), 0, 2) === nothing
        @test_throws ArgumentError SeqFold._batch_foreach_task((t, i) -> throw(ArgumentError("boom")), 4, 2)
    end

    @testset "tm_batch" begin
        seqs = ["GGGGGG", "ACGTACGT", "GCGCGCGC"]
        @test tm_batch(seqs) == [tm(s) for s in seqs]
        @test tm_batch(seqs; conditions = :std) == [tm(s; conditions = :std) for s in seqs]
        @test tm_batch(seqs; conditions = "std", Na = 100) ==
              [tm(s; conditions = "std", Na = 100) for s in seqs]
        @test tm_batch(seqs; ntasks = :all) == [tm(s) for s in seqs]
        @test tm_batch(seqs; ntasks = "half") == [tm(s) for s in seqs]
        @test tm_batch(String[]) == Float64[]
        @test tm_batch("GGGGGG") == [tm("GGGGGG")]
        @test dg_batch("GCGCGCGCGCG"; molecule = :dna) == [dg("GCGCGCGCGCG"; molecule = :dna)]
        @test fold_batch("ACGTACGTACGT") == [fold("ACGTACGTACGT")]
        @test tm_batch(("GGGGGG", "ACGTACGT")) == [tm("GGGGGG"), tm("ACGTACGT")]
        @test tm_batch(("GGGGGG",), ("CCCCCC",)) == [tm("GGGGGG", "CCCCCC")]
        @test_throws ArgumentError tm_batch((1, 2))
        @test_throws ArgumentError tm_batch(("GGGGGG",), (1,))
        @test dg_batch(("GCGCGCGCGCG",); molecule = :dna) == dg_batch(["GCGCGCGCGCG"]; molecule = :dna)
        @test_throws ArgumentError dg_batch((1,))
        @test fold_batch(("ACGTACGTACGT",)) == fold_batch(["ACGTACGTACGT"])
        @test_throws ArgumentError fold_batch((1,))

        seq1s = ["ACGTACGT", "GGGGGG"]
        seq2s = ["TGCATGCA", "CCCCCC"]
        @test tm_batch(seq1s, seq2s) == [tm(a, b) for (a, b) in zip(seq1s, seq2s)]
        @test tm_batch(seq1s, seq2s; conditions = :std) ==
              [tm(a, b; conditions = :std) for (a, b) in zip(seq1s, seq2s)]
        @test tm_batch(["AAAGC", "AAGCA"], [".TTCG", "TTCG."]; conditions = :std, overhangs = true) ==
              [tm("AAAGC", ".TTCG"; conditions = :std, overhangs = true),
               tm("AAGCA", "TTCG."; conditions = :std, overhangs = true)]
        @test tm_batch(("AAAGC",), (".TTCG",); conditions = :std, overhangs = true) == [-52.6]
        @test_throws ArgumentError tm_batch(["AAAGC"]; overhangs = true)
        @test_throws DimensionMismatch tm_batch(["AAAGC"], ["TTCG"]; overhangs = true)
        @test tm_batch(String[], String[]) == Float64[]
        @test_throws DimensionMismatch tm_batch(["ACGT"], ["ACGT", "ACGT"])
        @test_throws DimensionMismatch tm_batch(["ACGT"], ["ACG"])
        @test_throws ArgumentError tm_batch(["ACGTX"])

        ws = SeqFold.TmWorkspace(conditions = :pcr)
        out = Vector{Float64}(undef, length(seqs))
        @test SeqFold.batch!(out, ws, seqs) === out
        @test out == [tm(s) for s in seqs]
        @test_throws DimensionMismatch SeqFold.batch!(zeros(2), ws, seqs)
        sip = Vector{Float64}(undef, length(seq1s))
        @test SeqFold.batch!(sip, ws, seq1s, seq2s) === sip
        @test sip == [tm(a, b) for (a, b) in zip(seq1s, seq2s)]
        @test SeqFold.batch!(zeros(2), ws, ("GGGGGG", "ACGTACGT")) == [tm("GGGGGG"), tm("ACGTACGT")]
        @test SeqFold.batch!(zeros(1), ws, "GGGGGG") == [tm("GGGGGG")]
        @test SeqFold.batch!(zeros(1), ws, ("GGGGGG",), ("CCCCCC",)) == [tm("GGGGGG", "CCCCCC")]
        @test_throws DimensionMismatch SeqFold.batch!(zeros(1), ws, seq1s, ["ACGT"])
        ws_ov = SeqFold.TmWorkspace(conditions = :std, overhangs = true)
        ov_out = Vector{Float64}(undef, 1)
        @test SeqFold.batch!(ov_out, ws_ov, ["AAAGC"], [".TTCG"]) === ov_out
        @test ov_out == [tm("AAAGC", ".TTCG"; conditions = :std, overhangs = true)]
        @test_throws ArgumentError SeqFold.batch!(zeros(1), ws_ov, ["AAAGC"])
    end

    @testset "dg_batch / fold_batch" begin
        seqs = ["GCGCGCGCGCG", "ACGTACGT", "ACGUACGU"]
        @test dg_batch(seqs; molecule = :auto) == [dg(s; molecule = :auto) for s in seqs]
        @test dg_batch(seqs[1:2]; molecule = :dna) == [dg(s; molecule = :dna) for s in seqs[1:2]]
        @test dg_batch(seqs[2:3]; molecule = "auto") == [dg(s; molecule = "auto") for s in seqs[2:3]]
        @test dg_batch(["ACGT"]) == [dg("ACGT")]
        @test dg_batch(String[]) == Float64[]
        @test_throws ArgumentError dg_batch(["ACGT"]; molecule = :dna2)
        @test_throws ArgumentError dg_batch(["ACGT"]; molecule = :rna)
        @test_throws ArgumentError dg_batch(["ACGT"]; temp = 200.0)
        @test dg_batch(["GCGCGCGCGCG"]; molecule = :dna, salt = 115) ==
              [dg("GCGCGCGCGCG"; molecule = :dna, salt = 115)]
        @test fold_batch(["GCGCGCGCGCG"]; molecule = :dna, salt = 115) ==
              [fold("GCGCGCGCGCG"; molecule = :dna, salt = 115)]
        @test_throws ArgumentError dg_batch(["GCGCGCGCGCG"]; molecule = :rna, salt = 115)
        @test_throws ArgumentError dg_batch(["GCUCAGG"]; molecule = :auto, salt = 115)
        @test_throws ArgumentError dg_batch(["GCGCGCGCGCG"]; molecule = :dna, salt = 40)

        folded = fold_batch(seqs; molecule = :auto)
        @test folded == [fold(s; molecule = :auto) for s in seqs]
        @test folded isa Vector{SeqFold.FoldResult}
        @test fold_batch(["ACGT"]) == [fold("ACGT")]
        @test isempty(fold_batch(String[]))
        @test_throws ArgumentError fold_batch(["ACGU"]; molecule = :dna)

        ws_d = SeqFold.FoldWorkspace(temp = 37.0, molecule = :auto)
        out_d = Vector{Float64}(undef, length(seqs))
        @test SeqFold.batch!(out_d, ws_d, seqs) === out_d
        @test out_d == [dg(s; molecule = :auto) for s in seqs]
        @test SeqFold.batch!(zeros(2), ws_d, (seqs[1], seqs[2])) == out_d[1:2]
        @test SeqFold.batch!(zeros(1), ws_d, seqs[1]) == [out_d[1]]
        @test SeqFold._fold_ctx_dna(ws_d) !== nothing && SeqFold._fold_ctx_rna(ws_d) !== nothing
        @test_throws DimensionMismatch SeqFold.batch!(zeros(2), ws_d, seqs)

        ws_f = SeqFold.FoldWorkspace(temp = 37.0, molecule = :dna)
        out_f = Vector{SeqFold.FoldResult}(undef, length(seqs[1:2]))
        @test SeqFold.batch!(out_f, ws_f, seqs[1:2]) === out_f
        @test out_f == [fold(s; molecule = :dna) for s in seqs[1:2]]
        @test SeqFold._fold_ctx_dna(ws_f) !== nothing && SeqFold._fold_ctx_rna(ws_f) === nothing
        @test_throws DimensionMismatch SeqFold.batch!(out_f, ws_f, seqs)
        @test_throws DimensionMismatch SeqFold.batch!(zeros(1), ws_f, seqs[1:2])
        @test_throws ArgumentError SeqFold.batch!(zeros(1), ws_f, ["ACGU"]; ntasks = 0)

        # Run the public paths with all available workers (multi-thread branch when nthreads > 1)
        @test tm_batch(seqs[1:2]; ntasks = Threads.nthreads()) == [tm(s) for s in seqs[1:2]]
        @test dg_batch(seqs; molecule = :auto, ntasks = Threads.nthreads()) ==
              [dg(s; molecule = :auto) for s in seqs]
        @test fold_batch(seqs; molecule = :auto, ntasks = Threads.nthreads()) ==
              [fold(s; molecule = :auto) for s in seqs]
        if Threads.nthreads() >= 2
            @test tm_batch(seqs[1:2]; ntasks = 2) == [tm(s) for s in seqs[1:2]]
            @test dg_batch(seqs; molecule = :auto, ntasks = 2) == [dg(s; molecule = :auto) for s in seqs]
            @test fold_batch(seqs; molecule = :auto, ntasks = "half") == [fold(s; molecule = :auto) for s in seqs]
            @test_throws ArgumentError fold_batch(["ACGT", "ACGU"]; molecule = :dna, ntasks = 2)
            @test dg_batch(["GCGCGCGCGCG", "ACGTACGT"]; molecule = :dna, salt = 115, ntasks = 2) ==
                  [dg(s; molecule = :dna, salt = 115) for s in ["GCGCGCGCGCG", "ACGTACGT"]]
            @test fold_batch(["GCGCGCGCGCG", "ACGTACGT"]; molecule = :dna, salt = 115, ntasks = 2) ==
                  [fold(s; molecule = :dna, salt = 115) for s in ["GCGCGCGCGCG", "ACGTACGT"]]
            @test tm_batch(["AAAGC", "AAGCA"], [".TTCG", "TTCG."]; conditions = :std, overhangs = true, ntasks = 2) ==
                  [tm("AAAGC", ".TTCG"; conditions = :std, overhangs = true),
                   tm("AAGCA", "TTCG."; conditions = :std, overhangs = true)]
        end
    end
end

@testset "utils.jl" begin
    @testset "complement" begin
        @test isempty(SeqFold.complement(""))

        @test_throws ErrorException SeqFold.complement("Σωμϵ υνικωδε ħℯρ€")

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
        @test_throws ErrorException SeqFold.revcomp("Σωμϵ υνικωδε ħℯρ€")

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

@testset "API contracts" begin
    @testset "fold/dg/tm boundary values" begin
        # Temperature endpoints are inclusive; just outside is rejected.
        @test fold("ACGTACGT"; molecule=:dna, temp=-50) isa SeqFold.FoldResult
        @test fold("ACGTACGT"; molecule=:dna, temp=150) isa SeqFold.FoldResult
        @test_throws ArgumentError fold("ACGTACGT"; molecule=:dna, temp=-51)
        @test_throws ArgumentError fold("ACGTACGT"; molecule=:dna, temp=151)
        @test_throws ArgumentError dg("ACGTACGT"; molecule=:dna, temp=-51)
        @test_throws ArgumentError SeqFold.dg_cache("ACGTACGT"; molecule=:dna, temp=151)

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
        short_fold = fold("ATCG"; molecule=:dna)
        @test length(short_fold) == 1 && SeqFold.get_energy(short_fold[1]) == -Inf
        @test dg("ATCG"; molecule=:dna) == -Inf
        c = SeqFold.dg_cache("ACGTACGT"; molecule=:dna)
        @test size(c) == (8, 8) && eltype(c) == Float64
        @test all(isnan, [c[i, j] for i in 1:8 for j in 1:i])
        @test c[1, 4] == Inf
        @test SeqFold.gc_content("") != SeqFold.gc_content("") # NaN
        @test size(SeqFold.gc_cache("")) == (0, 0)
    end

    @testset "tm error and overhang boundaries" begin
        @test_throws ArgumentError tm("A")
        @test_throws ArgumentError tm("ACGTX")
        @test_throws ArgumentError SeqFold.tm_cache("A")
        @test_throws DimensionMismatch tm("ACT", "ACGGT")
        @test_throws DimensionMismatch tm("ACT", "ACGGT"; overhangs=true)
        @test_throws ArgumentError tm("AAG.C", "TTCGG"; overhangs=true) # internal gap
        @test_throws ArgumentError tm("AAGC", "T.CG"; overhangs=true)
        @test_throws ArgumentError tm("A.AGC", ".TTCG"; overhangs=true)
        @test_throws ArgumentError tm("AAGC", "...G"; overhangs=true)
        @test_throws ArgumentError SeqFold.tm_cache("AAG.C", "TTCGG"; overhangs=true)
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
        @test_throws ArgumentError SeqFold._resolve_ntasks(0)
        @test_throws ArgumentError tm_batch(["GGGGGG"]; ntasks=0)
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
        @test_throws ErrorException SeqFold.complement("Σ")
        @test_throws ErrorException SeqFold.revcomp("Σ")
        @test isnan(SeqFold.gc_content(""))
        @test SeqFold.gc_content("AAAA") == 0.0
    end

    @testset "public type getters and setters" begin
        fe = SeqFold.FoldElement(-1.5, SeqFold.HAIRPIN, [(2, 7)], (11, 0))
        @test SeqFold.get_energy(fe) == -1.5
        @test SeqFold.get_kind(fe) === SeqFold.HAIRPIN
        @test SeqFold.get_pairs(fe) == [(2, 7)]
        @test SeqFold.get_detail(fe) == (11, 0)
        @test isvalid(fe)
        @test !isvalid(SeqFold.FoldElement(NaN))
        @test !isvalid(SeqFold.FoldElement())

        mc = MeltingConditions(seq1_conc=10, seq2_conc=5, Na=20, K=30, Tris=40, Mg=50, dNTPs=60)
        @test SeqFold.get_seq1_conc(mc) == 10.0
        @test SeqFold.get_seq2_conc(mc) == 5.0
        @test SeqFold.get_na(mc) == 20.0
        @test SeqFold.get_k(mc) == 30.0
        @test SeqFold.get_tris(mc) == 40.0
        @test SeqFold.get_mg(mc) == 50.0
        @test SeqFold.get_dntps(mc) == 60.0

        wst = SeqFold.TmWorkspace(conditions=:std, overhangs=true)
        @test SeqFold.get_conditions(wst) == MeltingConditions(:std)
        @test SeqFold.get_overhangs(wst)

        ws = SeqFold.FoldWorkspace(temp=37.0, molecule=:dna, salt=115)
        @test SeqFold.get_temp(ws) == 37.0
        @test SeqFold.get_molecule(ws) === :dna
        @test SeqFold.get_salt(ws) == 115.0
        SeqFold.set_temp!(ws, 30.0)
        @test SeqFold.get_temp(ws) == 30.0
        @test_throws ArgumentError SeqFold.set_temp!(ws, 200.0)
        SeqFold.set_salt!(ws, nothing)
        @test SeqFold.get_salt(ws) === nothing
        @test_throws ArgumentError SeqFold.set_salt!(ws, 40)
        SeqFold.set_molecule!(ws, :rna)
        @test SeqFold.get_molecule(ws) === :rna
        @test_throws ArgumentError SeqFold.set_salt!(ws, 115)
        SeqFold.set_molecule!(ws, :dna)
        @test_throws ArgumentError SeqFold.set_molecule!(ws, :bogus)

        for sym in (:FoldElementKind, :STACK, :STACK_DE, :HAIRPIN, :BULGE,
                    :INTERIOR_LOOP, :BIFURCATION, :ISOLATED,
                    :get_energy, :get_kind, :get_pairs, :get_detail,
                    :get_seq1_conc, :get_seq2_conc, :get_na, :get_k, :get_tris,
                    :get_mg, :get_dntps, :get_conditions, :get_overhangs,
                    :get_temp, :get_molecule, :get_salt,
                    :set_temp!, :set_molecule!, :set_salt!)
            @test isdefined(SeqFold, sym)
        end
    end

    @testset "public return types and internals" begin
        s = "GCGCGCGCGCG"
        st = fold(s; molecule=:dna)
        @test st isa SeqFold.FoldResult
        elements = SeqFold.get_elements(st)
        @test SeqFold.get_sequence(st) == s
        @test all(x -> x isa SeqFold.FoldElement, elements)
        @test !any(x -> x isa SeqFold.DPState, elements)
        @test dg(s; molecule=:dna) isa Float64
        @test SeqFold.dg_cache(s; molecule=:dna) isa Matrix{Float64}
        @test tm(s) isa Float64
        @test SeqFold.tm_cache(s) isa Matrix{Float64}
        @test SeqFold.TmWorkspace(conditions=:pcr) isa SeqFold.AbstractBatchWorkspace
        @test SeqFold.FoldWorkspace(temp=37.0, molecule=:dna) isa SeqFold.AbstractBatchWorkspace
        @test dg(st) == dg(s; molecule=:dna)
    end
end
