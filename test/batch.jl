# Batch API, workspace and threading tests.

@testset "batch.jl" begin
    @testset "workspaces" begin
        ws_tm = SeqFold.TmWorkspace(conditions = :pcr)
        @test ws_tm isa SeqFold.AbstractBatchWorkspace
        @test ws_tm.conditions == MeltingConditions(:pcr)
        @test SeqFold.TmWorkspace(:std).conditions == MeltingConditions(:std)
        @test SeqFold.TmWorkspace(; conditions = "std", Na = 100).conditions == MeltingConditions(:std; Na = 100)
        @test SeqFold.TmWorkspace(conditions = :std, overhangs = true).overhangs
        @test !SeqFold.TmWorkspace(conditions = :std).overhangs
        @test SeqFold.TmWorkspace(:std; overhangs = true).overhangs
        @test_throws MethodError SeqFold.TmWorkspace(conditions = :bogus)
        @test_throws ArgumentError SeqFold.TmWorkspace(:std; bogus = 1)

        ws_f = SeqFold.FoldWorkspace(temp = 37.0, molecule = :dna)
        @test ws_f isa SeqFold.AbstractBatchWorkspace
        @test (ws_f.temp, ws_f.molecule, ws_f.salt) == (37.0, :dna, nothing)
        @test_throws ErrorException (ws_f.temp = 60.0)
        @test_throws ErrorException (ws_f.molecule = :rna)
        @test_throws ErrorException (ws_f.salt = 100.0)
        @test (ws_f.temp, ws_f.molecule, ws_f.salt) == (37.0, :dna, nothing)
        @test SeqFold.FoldWorkspace(20.0, "rna").molecule === :rna
        @test SeqFold.FoldWorkspace(37.0, :dna, 115).salt == 115.0
        @test SeqFold.FoldWorkspace(temp = 37.0, molecule = :auto, salt = 115).salt == 115.0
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

    @testset "nthreads" begin
        n = Threads.nthreads()
        @test SeqFold._resolve_nthreads(1) == 1
        @test SeqFold._resolve_nthreads(1.0) == 1
        @test SeqFold._resolve_nthreads(n) == n
        @test SeqFold._resolve_nthreads(:half) == max(1, n ÷ 2)
        @test SeqFold._resolve_nthreads("half") == max(1, n ÷ 2)
        @test SeqFold._resolve_nthreads(:all) == n
        @test SeqFold._resolve_nthreads("all") == n
        @test_throws ArgumentError SeqFold._resolve_nthreads(0)
        @test_throws ArgumentError SeqFold._resolve_nthreads(-1)
        @test_throws ArgumentError SeqFold._resolve_nthreads(n + 1)
        @test_throws ArgumentError SeqFold._resolve_nthreads(:bogus)
        @test_throws ArgumentError SeqFold._resolve_nthreads("bogus")
        @test_throws ArgumentError SeqFold._resolve_nthreads(1.5)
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
        @test tm_batch(seqs; nthreads = :all) == [tm(s) for s in seqs]
        @test tm_batch(seqs; nthreads = "half") == [tm(s) for s in seqs]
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
        @test_throws ArgumentError SeqFold.batch!(zeros(1), ws_f, ["ACGU"]; nthreads = 0)

        # Run the public paths with all available workers (multi-thread branch when nthreads > 1)
        @test tm_batch(seqs[1:2]; nthreads = Threads.nthreads()) == [tm(s) for s in seqs[1:2]]
        @test dg_batch(seqs; molecule = :auto, nthreads = Threads.nthreads()) ==
              [dg(s; molecule = :auto) for s in seqs]
        @test fold_batch(seqs; molecule = :auto, nthreads = Threads.nthreads()) ==
              [fold(s; molecule = :auto) for s in seqs]
        if Threads.nthreads() >= 2
            @test tm_batch(seqs[1:2]; nthreads = 2) == [tm(s) for s in seqs[1:2]]
            @test dg_batch(seqs; molecule = :auto, nthreads = 2) == [dg(s; molecule = :auto) for s in seqs]
            @test fold_batch(seqs; molecule = :auto, nthreads = "half") == [fold(s; molecule = :auto) for s in seqs]
            @test_throws ArgumentError fold_batch(["ACGT", "ACGU"]; molecule = :dna, nthreads = 2)
            @test dg_batch(["GCGCGCGCGCG", "ACGTACGT"]; molecule = :dna, salt = 115, nthreads = 2) ==
                  [dg(s; molecule = :dna, salt = 115) for s in ["GCGCGCGCGCG", "ACGTACGT"]]
            @test fold_batch(["GCGCGCGCGCG", "ACGTACGT"]; molecule = :dna, salt = 115, nthreads = 2) ==
                  [fold(s; molecule = :dna, salt = 115) for s in ["GCGCGCGCGCG", "ACGTACGT"]]
            @test tm_batch(["AAAGC", "AAGCA"], [".TTCG", "TTCG."]; conditions = :std, overhangs = true, nthreads = 2) ==
                  [tm("AAAGC", ".TTCG"; conditions = :std, overhangs = true),
                   tm("AAGCA", "TTCG."; conditions = :std, overhangs = true)]
        end
    end
    @testset "batch workspace contracts" begin
        # Reusing a workspace across several batch calls.
        ws_tm = SeqFold.TmWorkspace(conditions = :std)
        out1 = Vector{Float64}(undef, 2)
        out2 = Vector{Float64}(undef, 2)
        @test SeqFold.batch!(out1, ws_tm, ["GGGGGG", "ACGTACGT"]) === out1
        @test SeqFold.batch!(out2, ws_tm, ["ACGTACGT", "GGGGGG"]) === out2
        @test out1 == [tm(s; conditions = :std) for s in ["GGGGGG", "ACGTACGT"]]
        @test out2 == [tm(s; conditions = :std) for s in ["ACGTACGT", "GGGGGG"]]

        # Same results with one worker and all available workers.
        mixed = ["GCGCGCGCGCG", "ACGTACGT", "ACGUACGU"]
        @test tm_batch(["GGGGGG", "ACGTACGT"]; nthreads = 1) ==
              tm_batch(["GGGGGG", "ACGTACGT"]; nthreads = :all)
        @test dg_batch(mixed; molecule = :auto, nthreads = 1) ==
              dg_batch(mixed; molecule = :auto, nthreads = :all)
        @test fold_batch(mixed; molecule = :auto, nthreads = 1) ==
              fold_batch(mixed; molecule = :auto, nthreads = :all)

        # Independent workspaces keep separate contexts and results.
        seq = "GCGCGCGCGCG"
        ws37 = SeqFold.FoldWorkspace(temp = 37.0, molecule = :dna)
        ws60 = SeqFold.FoldWorkspace(temp = 60.0, molecule = :dna)
        o37 = zeros(1)
        o60 = zeros(1)
        SeqFold.batch!(o37, ws37, [seq])
        SeqFold.batch!(o60, ws60, [seq])
        @test o37 == [dg(seq; temp = 37.0, molecule = :dna)]
        @test o60 == [dg(seq; temp = 60.0, molecule = :dna)]
        @test o37 != o60
        @test SeqFold._fold_ctx_dna(ws37) !== SeqFold._fold_ctx_dna(ws60)

        # A failed batch does not poison the workspace for the next call.
        for nt in unique((1, Threads.nthreads()))
            ws = SeqFold.FoldWorkspace(temp = 37.0, molecule = :dna)
            @test_throws ArgumentError SeqFold.batch!(zeros(3), ws,
                ["ACGTACGT", "ACGUACGU", "GCGCGCGCGCG"]; nthreads = nt)
            out = zeros(2)
            @test SeqFold.batch!(out, ws, ["ACGTACGT", "GCGCGCGCGCG"]; nthreads = nt) === out
            @test out == [dg(s; molecule = :dna) for s in ["ACGTACGT", "GCGCGCGCGCG"]]
        end
        ws_tm_err = SeqFold.TmWorkspace(conditions = :pcr)
        @test_throws ArgumentError SeqFold.batch!(zeros(3), ws_tm_err,
            ["GGGGGG", "BAD NUC", "ACGTACGT"]; nthreads = 1)
        out_tm = zeros(2)
        @test SeqFold.batch!(out_tm, ws_tm_err, ["GGGGGG", "ACGTACGT"]; nthreads = 1) === out_tm
        @test out_tm == [tm(s; conditions = :pcr) for s in ["GGGGGG", "ACGTACGT"]]

        # Empty and short inputs.
        @test dg_batch(String[]) == Float64[]
        @test fold_batch(String[]) == SeqFold.FoldResult[]
        @test dg_batch(["ACGT"]) == [dg("ACGT")]
        @test fold_batch(["ACGT"]) == [fold("ACGT")]
    end

end
