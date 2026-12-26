#!/usr/bin/env julia
# Scrape the self-complementary overhang/core duplex Tm table from
# Bommarito et al. (2000) Table 1 (Nucleic Acids Res 28:1929-1934).
#
# Table 1 is a raster/stencil image in the PDF; this script renders page 2 at
# 600 dpi with pdftoppm and parses tesseract psm-6 output. Sequences are
# validated as self-complementary cores and converted to the aligned
# seq1(5'->3') / seq2(3'->5') representation with terminal '.' gaps:
#   - dangling-end rows have an 8-bp self-complementary core + one 5'/3'
#     dangling base on each strand;
#   - core rows are plain 8-bp self-complementary duplexes.
#
# Requirements: pdftoppm (poppler-utils), tesseract >= 5.
# Usage:
#   julia --startup-file=no --project=. \
#       test/gold/layer2_tm/extract/extract_bommarito2000_tm.jl \
#       docs/papers/bommarito2000.pdf \
#       > test/gold/layer2_tm/data/bommarito2000_tm.tsv

function run_ocr(img::AbstractString, psm::Int)::String
    return read(`tesseract $img stdout --psm $psm -l eng`, String)
end

function rc(s::AbstractString)
    comp = Dict('A' => 'T', 'T' => 'A', 'C' => 'G', 'G' => 'C')
    return String(reverse([comp[c] for c in s]))
end

function parse_tm(text::AbstractString)
    rows = NamedTuple[]
    for rawline in split(text, '\n')
        line = strip(rawline)
        isempty(line) && continue
        parts = split(line)
        length(parts) >= 2 || continue
        mseq = match(r"^([ACGT]{8,12})", parts[1])
        mseq === nothing && continue
        seq = String(mseq.captures[1])
        rest = join(parts[2:end], ' ')
        toks = [m.match for m in eachmatch(r"\d+(?:\.\d+)?", rest)]
        length(toks) == 7 || continue
        tm_tok = toks[end]
        tm = occursin('.', tm_tok) ? parse(Float64, tm_tok) :
             parse(Float64, tm_tok) / 10.0
        push!(rows, (seq=seq, tm=tm))
    end
    return rows
end

function main()
    length(ARGS) == 1 || error("usage: extract_bommarito2000_tm.jl BOMMARITO_2000_PDF")
    pdf = ARGS[1]
    isfile(pdf) || error("PDF not found: $pdf")
    mktempdir() do dir
        lp = joinpath(dir, "t1_left")
        rp = joinpath(dir, "t1_right")
        run(`pdftoppm -f 2 -l 2 -png -r 600 -x 100 -y 500 -W 2400 -H 5600 $pdf $lp`)
        run(`pdftoppm -f 2 -l 2 -png -r 600 -x 2540 -y 500 -W 2350 -H 3600 $pdf $rp`)
        left_file = joinpath(dir, "t1_left-2.png")
        right_file = joinpath(dir, "t1_right-2.png")
        rows = vcat(parse_tm(run_ocr(left_file, 6)), parse_tm(run_ocr(right_file, 6)))

        println("seq1\tseq2\ttm_exp\tkind\tsource")
        written = 0
        for row in rows
            seq = row.seq
            if length(seq) == 8
                seq == rc(seq) || error("invalid core sequence: $seq")
                s1 = seq
                s2 = String(reverse(seq))
                kind = "core"
            elseif length(seq) == 9
                if seq[2:end] == rc(seq[2:end])
                    s1 = string(seq, '.')
                    s2 = string('.', reverse(seq))
                    kind = "dangle5"
                elseif seq[1:end-1] == rc(seq[1:end-1])
                    s1 = string('.', seq)
                    s2 = string(reverse(seq), '.')
                    kind = "dangle3"
                else
                    error("sequence is not a self-complementary 8-bp core + dangle: $seq")
                end
            else
                error("unexpected sequence length: $seq")
            end
            println(join([s1, s2, string(round(row.tm; digits=1)), kind,
                          "Bommarito 2000 Table 1"], '\t'))
            written += 1
        end
        written == 38 || error("expected 38 Table 1 rows, parsed $written")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
