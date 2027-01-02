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

    manifest_gold = GoldSourceManifest.check(; verbose = false)
    @test manifest_gold.n == 4
    @test isempty(manifest_gold.failures)

    oliveira_data = GoldOliveira2020MismatchTmData.check(; verbose = false)
    @test oliveira_data.full_n == 4096
    @test oliveira_data.core_n == 256
    @test isempty(oliveira_data.failures)

    oliveira_tm = GoldOliveira2020MismatchTm.check(; subset = :core, verbose = false)
    @test oliveira_tm.overall.n == 256
    @test oliveira_tm.by_class["canonical"].n == 64
    @test oliveira_tm.by_class["single"].n == 64
    @test oliveira_tm.by_class["double"].n == 64
    @test oliveira_tm.by_class["triple"].n == 64
    @test isempty(oliveira_tm.failures)
    @test all(isfinite, [oliveira_tm.overall.mae, oliveira_tm.overall.rms])

    ke_data = GoldKe2025DNAHairpinData.check(; verbose = false)
    @test ke_data.full_n == 27732
    @test ke_data.core_n == 344
    @test isempty(ke_data.failures)

    ke_fold = GoldKe2025DNAHairpin.check(; subset = :core, verbose = false)
    @test ke_fold.overall.n == 344
    @test ke_fold.by_series["External"].n == 19
    @test ke_fold.by_series["VARloop"].n == 5
    @test isempty(ke_fold.failures)
    @test all(isfinite, [ke_fold.overall.mae, ke_fold.overall.rms])

    vallone_data = GoldVallone1999DNAHairpinData.check(; verbose = false)
    @test vallone_data.n == 28
    @test vallone_data.gross_count == 6
    @test isempty(vallone_data.failures)

    vallone_fold = GoldVallone1999DNAHairpin.check(; verbose = false)
    @test vallone_fold.vs_vh.n == 28
    @test vallone_fold.vs_cal.n == 28
    @test vallone_fold.vs_vh_two_state.n == 17
    @test isempty(vallone_fold.failures)
    @test all(isfinite, [vallone_fold.vs_vh.mae, vallone_fold.vs_cal.mae])
end
