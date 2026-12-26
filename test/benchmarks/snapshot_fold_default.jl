using SeqFold, Random, Printf
function main(out)
    rng = MersenneTwister(20261226)
    seqs = String[]
    for s in ["AATTACGTTAC", "GCGCGCGCGCG", "GGGAGGTCAGCAAACCTGAACCTGTTGAGATGTTGACGTCAGGAAACCCT",
              "GCUCAGCUGGGAGAGC", "ACGTACGTACGTACGTACGT", "AAAAACCCCCGGGGGTTTTT",
              "GGAAGGCUUCGGCCUUAGG", "ATATATATATATATATATAT"]
        push!(seqs, s)
    end
    for mol in (:dna, :rna)
        bases = mol === :dna ? collect("ACGT") : collect("ACGU")
        for L in (5, 10, 20, 35, 50, 80)
            for _ in 1:8
                push!(seqs, String(rand(rng, bases, L)))
            end
        end
    end
    open(out, "w") do io
        for s in seqs
            for mol in (:auto, :dna, :rna)
                (mol === :dna && occursin('U', s)) && continue
                (mol === :rna && occursin('T', s)) && continue
                if mol === :auto && occursin('T', s) && occursin('U', s)
                    continue
                end
                st = fold(s; molecule=mol)
                d = dg(s; molecule=mol)
                c = SeqFold.dg_cache(s; molecule=mol)
                print(io, s, "|", mol, "|dg=", repr(d), "|fold=")
                for x in st
                    print(io, x.energy, ",", Int(x.kind), ",", x.pairs, ",", x.detail, ";")
                end
                print(io, "|cache=")
                for i in 1:size(c,1), j in 1:size(c,2)
                    print(io, repr(c[i,j]), ",")
                end
                println(io)
            end
        end
    end
end
main(ARGS[1])
