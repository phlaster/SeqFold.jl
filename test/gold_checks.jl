# Gold parameter constants checked against primary literature datasets.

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
