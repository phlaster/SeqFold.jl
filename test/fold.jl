# Secondary-structure folding tests.

@testset "fold.jl" begin
    @testset "dg" begin
        @test_throws ArgumentError dg("bad sequence")
        @test_throws ArgumentError dg("ATGCATGACGATUU")
        @test dg("ATGGATTTAGATAGAT") isa Float64
        structures = fold("AATTACGTTAC"; molecule=:dna)
        @test structures isa SeqFold.FoldResult
        @test structures.sequence == "AATTACGTTAC"
        @test dg(structures) == dg("AATTACGTTAC"; molecule=:dna)

        @test_throws ArgumentError fold("A")
        @test_throws ArgumentError fold("TTTUUU")
        @test_throws ArgumentError fold("ATGCATGACGATUU")
        @test_throws ArgumentError dg("")
        @test_throws ArgumentError dg("ATCG", temp=-100.0)
        @test_throws ArgumentError dg("ATCG", temp=1000.0)
    end

    @testset "compact DP and traceback fast path" begin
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
                @test esum == sum(x -> x.energy, st)
                @test !isempty(st) && st[1].pairs[1] == (ri, rj)
            end
            st_full = SeqFold._traceback(1, n, v, w)
            folded = fold(seq; molecule=mol)
            @test folded isa SeqFold.FoldResult
            @test folded.sequence == uppercase(seq)
            @test st_full == folded.elements
            if occursin("GTCGTTACATCT", seq) || occursin("CAUAGCUCAGC", seq)
                @test any(x -> x.kind === SeqFold.BIFURCATION, st_full)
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

        @test_throws ArgumentError fold("GCUCAGCUGGGAGAGC"; molecule=:rna, salt=115)
        @test_throws ArgumentError dg("GCGCGCGCGCG"; salt=115) # :auto resolves to RNA
        @test fold("GCUCAGCUGGGAGAGC"; molecule=:rna) ==
              fold("GCUCAGCUGGGAGAGC"; molecule=:rna, salt=nothing)
        for bad in (40, 1101, 0, -100, Inf, NaN, "115")
            @test_throws ArgumentError fold(s; molecule=:dna, salt=bad)
            @test_throws ArgumentError dg(s; molecule=:dna, salt=bad)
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
        @test dg("GCGCGCGCGCG"; molecule=:auto) == dg("GCGCGCGCGCG")
        @test_throws ArgumentError dg("ACGTU") # :auto rejects mixed T/U
        # Explicit molecule validates the alphabet strictly
        @test_throws ArgumentError dg("ACGTACGTACGT"; molecule=:rna)
        @test_throws ArgumentError dg("ACGUACGUACGU"; molecule=:dna)
        @test_throws ArgumentError dg("GCGCGCGCGCG"; molecule=:protein)
        @test_throws ArgumentError fold("GCGCGCGCGCG"; molecule=:dna2)
        # String form, for juliacall/JuliaCall callers
        @test dg("GCGCGCGCGCG"; molecule="dna") == -1.6
        @test dg("GCGCGCGCGCG"; molecule="rna") == -3.0
        @test dg("GCGCGCGCGCG"; molecule="auto") == -3.0
        @test_throws ArgumentError dg("GCGCGCGCGCG"; molecule="protein")
        @test_throws TypeError dg("GCGCGCGCGCG"; molecule=1)
        # Short sequences: no hairpin possible, placeholder energy -Inf
        @test dg("ACGT") == -Inf
        @test dg("AT") == -Inf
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
        @test any(s -> s.kind === SeqFold.BIFURCATION && (8, 42) in s.pairs, structs)

        # Turner-2004 multibranch parameters changed MFE for the former
        # compact RNA case; this sequence folds as a multibranch RNA.
        seq = "GGGGGCAUAGCUCAGCUGGGAGAGCGCCUGCUUUGCACGCAGGAGGUCUGCGGUUCGAUCCCGCGCGCUCCCACCA"

        structs = fold(seq)
        @test any(s -> s.kind === SeqFold.BIFURCATION && (2, 74) in s.pairs, structs)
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
            @test isapprox(str.energy, expected_e, atol=0.2)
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
            @test isapprox(str.energy, sum(s.energy for s in structs); atol=0.2)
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
        @test_throws ArgumentError SeqFold.MeltingConditions(
            seq1_conc=10, seq2_conc=10, Na=0, K=0, Tris=0, Mg=0, dNTPs=0,
        )
        @test_throws ArgumentError SeqFold.MeltingConditions(SeqFold.MeltingConditions(:std); bogus=1)
        mgonly = SeqFold.MeltingConditions(seq1_conc=250, seq2_conc=0, Na=0, K=0, Tris=0, Mg=5, dNTPs=0)
        @test isfinite(SeqFold._calc_tm(0.0, 0.0, 0.5, 4, mgonly))
    end
end
