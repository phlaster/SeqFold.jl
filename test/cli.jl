using Test
using SeqFold

@testset "CLI entry point" begin
    function capture(args; input::String = "")
        out = IOBuffer()
        err = IOBuffer()
        code = SeqFold.CLI.run_cli(args; input = IOBuffer(input), out = out, err = err)
        return code, String(take!(out)), String(take!(err))
    end

    @testset "help and version" begin
        code, out, err = capture(["--version"])
        @test code == 0
        @test startswith(strip(out), "seqfold-jl ")
        @test occursin(string(pkgversion(SeqFold)), out)
        @test err == ""

        code, out, err = capture(["--help"])
        @test code == 0
        @test occursin("Usage:", out)
        @test occursin("tm", out) && occursin("dg", out) && occursin("fold", out)
        @test err == ""

        for command in ("tm", "dg", "fold")
            code, out, err = capture([command, "--help"])
            @test code == 0
            @test occursin("Usage:", out)
            @test occursin("seqfold-jl $command", out)
            @test err == ""
        end

        code, out, err = capture(String[])
        @test code == 2
        @test out == ""
        @test occursin("seqfold-jl: error:", err)

        code, out, err = capture(["--help", "extra"])
        @test code == 2
        @test out == ""
        @test occursin("seqfold-jl: error:", err)

        code, out, err = capture(["unknown"])
        @test code == 2
        @test out == ""
        @test occursin("unknown command", err)
    end

    @testset "tm single, pair and options" begin
        expected = tm("GGGGGG")
        code, out, err = capture(["tm", "GGGGGG"])
        @test code == 0
        @test err == ""
        @test occursin(string(expected), out)
        @test occursin("°C", out)

        code, out, err = capture(["tm", "GGGGGG", "--format", "tsv"])
        @test code == 0
        @test err == ""
        @test occursin("id\tsequence\ttm_c", out)
        @test occursin("GGGGGG\tGGGGGG\t$(expected)", out)

        expected_std = tm("GGGGGG"; conditions = :std)
        code, out, err = capture(["tm", "GGGGGG", "--conditions", "std"])
        @test code == 0
        @test occursin(string(expected_std), out)
        @test err == ""

        expected_na = tm("GGGGGG"; conditions = MeltingConditions(:std; Na = 100.0))
        code, out, err = capture(["tm", "GGGGGG", "--conditions=std", "--na=100"])
        @test code == 0
        @test occursin(string(expected_na), out)
        @test err == ""

        expected_pair = tm("ACCCCC", "GGGGGG")
        code, out, err = capture(["tm", "ACCCCC", "GGGGGG"])
        @test code == 0
        @test occursin(string(expected_pair), out)
        @test err == ""

        code, out, err = capture(["tm", "ACCCCC", "GGGGGG", "--format", "tsv"])
        @test code == 0
        @test occursin("seq1\tseq2\ttm_c", out)
        @test occursin("ACCCCC\tGGGGGG\t$(expected_pair)", out)
        @test err == ""

        expected_overhang = tm("AAAGC", ".TTCG"; overhangs = true)
        code, out, err = capture(["tm", "AAAGC", ".TTCG", "--overhangs"])
        @test code == 0
        @test occursin(string(expected_overhang), out)
        @test err == ""

        code, out, err = capture(["tm", "GGGGGG", "--overhangs"])
        @test code == 2
        @test out == ""
        @test occursin("duplex pair", err)

        code, out, err = capture(["tm", "GGGGGG", "GG"])
        @test code == 1
        @test out == ""
        @test occursin("seqfold-jl: error:", err)

        code, out, err = capture(["tm", "GGGGGG", "--bad"])
        @test code == 2
        @test out == ""
        @test occursin("unknown option", err)

        code, out, err = capture(["tm", "GGGGGG", "--na"])
        @test code == 2
        @test out == ""
        @test occursin("missing value", err)

        code, out, err = capture(["tm", "GGGGGG", "--na", "--mg", "10"])
        @test code == 2
        @test out == ""
        @test occursin("missing value for option --na", err)

        code, out, err = capture(["tm", "-"])
        @test code == 2
        @test out == ""
        @test occursin("only valid as the value of --fasta", err)

        code, out, err = capture(["tm", "--", "GGGGGG"])
        @test code == 0
        @test occursin("Tm = 12.3 °C", out)
        @test err == ""

        code, out, err = capture(["tm", "GGGGGG", "--na", "bad"])
        @test code == 2
        @test out == ""
        @test occursin("invalid value", err)

        code, out, err = capture(["tm", "GGGGGG", "--na", "-1"])
        @test code == 2
        @test out == ""
        @test occursin("seqfold-jl: error:", err)

        code, out, err = capture(["tm", "GGGGGG", "--conditions", "bad"])
        @test code == 2
        @test out == ""
        @test occursin("invalid value for --conditions", err)

        code, out, err = capture(["tm", "GGGGGG", "--format", "text", "--format", "tsv"])
        @test code == 2
        @test out == ""
        @test occursin("duplicate option", err)

        code, out, err = capture(["tm", "ZZZ"])
        @test code == 1
        @test out == ""
        @test occursin("seqfold-jl: error:", err)
    end

    @testset "tm FASTA/stdin batch" begin
        fasta = ">a\nGGGGGG\n>b\nACGTACGTACGTACGTACGT\n"
        expected = tm_batch(["GGGGGG", "ACGTACGTACGTACGTACGT"])
        code, out, err = capture(["tm", "--fasta", "-", "--format", "tsv"]; input = fasta)
        @test code == 0
        @test err == ""
        lines = split(chomp(out), '\n')
        @test lines[1] == "id\tsequence\ttm_c"
        @test lines[2] == "a\tGGGGGG\t$(expected[1])"
        @test lines[3] == "b\tACGTACGTACGTACGTACGT\t$(expected[2])"

        code, out, err = capture(["tm", "--fasta", "-"]; input = fasta)
        @test code == 0
        @test err == ""
        @test occursin("a\tTm = $(expected[1]) °C", out)
        @test occursin("b\tTm = $(expected[2]) °C", out)

        path, io = mktemp()
        try
            write(io, fasta)
            close(io)
            code, out, err = capture(["tm", "--fasta", path, "--format", "tsv"])
            @test code == 0
            @test err == ""
            @test occursin("a\tGGGGGG\t$(expected[1])", out)
            @test occursin("b\tACGTACGTACGTACGTACGT\t$(expected[2])", out)
        finally
            rm(path; force = true)
        end

        code, out, err = capture(["tm", "--fasta", "-", "--threads", "1", "--format", "tsv"]; input = fasta)
        @test code == 0
        @test occursin("a\tGGGGGG\t$(expected[1])", out)

        code, out, err = capture(["tm", "--fasta", "-", "--threads", "half", "--format", "tsv"]; input = fasta)
        @test code == 0
        @test occursin("a\tGGGGGG\t$(expected[1])", out)
        @test err == ""

        for bad_input in ("", "GGGGGG\n", ">a\n\n")
            code, out, err = capture(["tm", "--fasta", "-"]; input = bad_input)
            @test code == 1
            @test out == ""
            @test occursin("seqfold-jl: error:", err)
        end

        code, out, err = capture(["tm", "--fasta", "/no/such/file.fa"])
        @test code == 1
        @test out == ""
        @test occursin("FASTA file not found", err)

        code, out, err = capture(["tm", "GGGGGG", "--fasta", "-"]; input = fasta)
        @test code == 2
        @test out == ""
        @test occursin("--fasta cannot be combined", err)

        code, out, err = capture(["tm", "--fasta", "--format", "tsv"]; input = fasta)
        @test code == 2
        @test out == ""
        @test occursin("missing value for option --fasta", err)

        code, out, err = capture(["tm", "--fasta", "-", "--threads", "0"]; input = fasta)
        @test code == 2
        @test out == ""
        @test occursin("invalid value for --threads", err)

        code, out, err = capture(["tm", "--fasta", "-", "--threads", string(Threads.nthreads() + 1)]; input = fasta)
        @test code == 2
        @test out == ""
        @test occursin("invalid value for --threads", err)
    end

    @testset "dg single, options and batch" begin
        seq = "GGGAAATCC"
        expected = dg(seq)
        code, out, err = capture(["dg", seq])
        @test code == 0
        @test err == ""
        @test occursin("dG = $(expected) kcal/mol", out)

        code, out, err = capture(["dg", seq, "--format", "tsv"])
        @test code == 0
        @test err == ""
        @test occursin("id\tsequence\tdg_kcal_mol", out)
        @test occursin("$(seq)\t$(seq)\t$(expected)", out)

        seq_gc = "GCGCGCGCGCG"
        expected_temp = dg(seq_gc; temp = 20.0)
        code, out, err = capture(["dg", seq_gc, "--temp", "20"])
        @test code == 0
        @test occursin(string(expected_temp), out)
        @test err == ""

        expected_mol = dg(seq_gc; molecule = :dna)
        code, out, err = capture(["dg", seq_gc, "--molecule", "dna"])
        @test code == 0
        @test occursin(string(expected_mol), out)
        @test err == ""

        expected_salt = dg(seq; salt = 100.0)
        code, out, err = capture(["dg", seq, "--salt", "100"])
        @test code == 0
        @test occursin(string(expected_salt), out)
        @test err == ""

        expected_na = dg(seq; conditions = FoldingConditions(100.0, 0.0, 0.0, 0.0, 0.0))
        code, out, err = capture(["dg", seq, "--na", "100"])
        @test code == 0
        @test occursin(string(expected_na), out)
        @test err == ""

        for args in (
            ["dg", seq, "--molecule", "bad"],
            ["dg", seq, "--temp", "200"],
            ["dg", seq, "--salt", "10"],
            ["dg", seq, "--salt", "100", "--na", "100"],
            ["dg", seq, "--molecule", "rna", "--salt", "100"],
            ["dg", seq, "--threads", "0"],
        )
            code, out, err = capture(args)
            @test code == 2
            @test out == ""
            @test occursin("seqfold-jl: error:", err)
        end

        fasta = ">a\nGGGAAACCC\n>b\nCCCTTTGGG\n"
        expected_batch = dg_batch(["GGGAAACCC", "CCCTTTGGG"])
        code, out, err = capture(["dg", "--fasta", "-", "--format", "tsv"]; input = fasta)
        @test code == 0
        @test err == ""
        lines = split(chomp(out), '\n')
        @test lines[1] == "id\tsequence\tdg_kcal_mol"
        @test lines[2] == "a\tGGGAAACCC\t$(expected_batch[1])"
        @test lines[3] == "b\tCCCTTTGGG\t$(expected_batch[2])"

        code, out, err = capture(["dg", seq, "--fasta", "-"]; input = fasta)
        @test code == 2
        @test out == ""
        @test occursin("--fasta cannot be combined", err)

        code, out, err = capture(["dg", "--fasta", "-", "--format", "dot-bracket"]; input = fasta)
        @test code == 2
        @test out == ""
        @test occursin("invalid value for --format", err)

        code, out, err = capture(["dg", seq, "CCCTTTGGG"])
        @test code == 2
        @test out == ""
        @test occursin("expects one sequence", err)
    end

    @testset "fold output formats and batch" begin
        seq = "GGGAAACCC"
        result = fold(seq)
        expected_dot = dot_bracket(result)
        expected_dg = dg(result)

        code, out, err = capture(["fold", seq])
        @test code == 0
        @test err == ""
        @test occursin("sequence: $seq", out)
        @test occursin("dG: $expected_dg kcal/mol", out)
        @test occursin("structure: $expected_dot", out)

        code, out, err = capture(["fold", seq, "--format", "dot-bracket"])
        @test code == 0
        @test chomp(out) == expected_dot
        @test err == ""

        code, out, err = capture(["fold", seq, "--format", "tsv"])
        @test code == 0
        @test err == ""
        @test occursin("id\tsequence\tdg_kcal_mol\tdot_bracket", out)
        @test occursin("$seq\t$seq\t$expected_dg\t$expected_dot", out)

        fasta = ">a\nGGGAAACCC\n>b\nCCCTTTGGG\n"
        results = fold_batch(["GGGAAACCC", "CCCTTTGGG"])
        code, out, err = capture(["fold", "--fasta", "-", "--format", "tsv"]; input = fasta)
        @test code == 0
        @test err == ""
        lines = split(chomp(out), '\n')
        @test lines[1] == "id\tsequence\tdg_kcal_mol\tdot_bracket"
        @test lines[2] == "a\tGGGAAACCC\t$(dg(results[1]))\t$(dot_bracket(results[1]))"
        @test lines[3] == "b\tCCCTTTGGG\t$(dg(results[2]))\t$(dot_bracket(results[2]))"

        code, out, err = capture(["fold", "--fasta", "-", "--format", "dot-bracket"]; input = fasta)
        @test code == 0
        @test split(chomp(out), '\n') == [dot_bracket(results[1]), dot_bracket(results[2])]
        @test err == ""

        code, out, err = capture(["fold", "--fasta", "-"]; input = fasta)
        @test code == 0
        @test occursin("id: a", out)
        @test occursin("structure: $(dot_bracket(results[1]))", out)
        @test occursin("id: b", out)
        @test err == ""

        code, out, err = capture(["fold", seq, "--format", "bad"])
        @test code == 2
        @test out == ""
        @test occursin("invalid value for --format", err)

        code, out, err = capture(["fold", seq, "CCCTTTGGG"])
        @test code == 2
        @test out == ""
        @test occursin("expects one sequence", err)
    end

    @testset "subprocess entry point" begin
        project = pkgdir(SeqFold)
        function cli_cmd(args::Vector{String})
            return if VERSION >= v"1.12"
                Cmd([Base.julia_cmd().exec..., "--startup-file=no", "--project=$(project)",
                     "-m", "SeqFold.CLI", args...])
            else
                Cmd([Base.julia_cmd().exec..., "--startup-file=no", "--project=$(project)",
                     "-e", "using SeqFold; exit(SeqFold.CLI.run_cli(ARGS))", "--",
                     args...])
            end
        end
        output = read(cli_cmd(["--version"]), String)
        @test startswith(strip(output), "seqfold-jl ")
        @test occursin(string(pkgversion(SeqFold)), output)

        output = read(cli_cmd(["tm", "GGGGGG", "--format", "tsv"]), String)
        @test occursin("id\tsequence\ttm_c", output)
        @test occursin("GGGGGG\tGGGGGG\t12.3", output)
    end
end
