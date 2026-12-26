using SeqFold, Random

function main(out::AbstractString)
    rng = MersenneTwister(20261226)
    singles = String["GGGGGG", "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT",
                      "ATGCAT", "ACGTACGTACGTACGT", "AAGC", "ATCAT"]
    for L in (2, 5, 10, 20, 35, 50)
        for _ in 1:10
            push!(singles, String(rand(rng, collect("ACGT"), L)))
        end
    end
    open(out, "w") do io
        for s in singles
            for cond in (:pcr, :std, MeltingConditions(1000.0, 1000.0, 20.0, 10.0, 0.0, 0.0, 0.0),
                         MeltingConditions(1000.0, 1000.0, 0.0, 0.0, 2.0, 1.5, 0.8))
                print(io, "S|", s, "|", cond, "|tm=", repr(tm(s; conditions=cond)))
            end
            c = SeqFold.complement(s)
            println(io)
            for cond in (:pcr, :std)
                print(io, "P|", s, "/", c, "|", cond, "|tm=",
                      repr(tm(s, c; conditions=cond)))
                print(io, "|cache=")
                M = SeqFold.tm_cache(s, c; conditions=cond)
                for i in 1:size(M, 1), j in 1:size(M, 2)
                    print(io, repr(M[i, j]), ",")
                end
                println(io)
            end
        end
        for (a, b) in (("ACT", "ACGGT"), ("AAGC", "TTCG"), ("ACGT", "TGCA"))
            for cond in (:pcr, :std)
                try
                    tm(a, b; conditions=cond)
                    println(io, "ERRNONE|", a, "|", b, "|", cond)
                catch err
                    println(io, "ERR|", a, "|", b, "|", cond, "|", typeof(err))
                end
            end
        end
    end
end
main(ARGS[1])
