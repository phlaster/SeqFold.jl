# ArchiveII RNA folding runtime benchmark (warmup excluded).
# Usage: julia --startup-file=no --project=. test/benchmarks/measure_archiveii_runtime.jl [reps]
# Prints CSV: subset,n,median_s,min_s,max_s

using SeqFold, Statistics, Printf

function loadseqs(path)
    seqs = String[]
    for line in readlines(path)[2:end]
        isempty(line) && continue
        p = split(line, ',')
        length(p) >= 4 && push!(seqs, p[4])
    end
    return seqs
end

base = "test/gold/layer3_structure/data"
files = [
    ("routine", "archiveii_subset80.csv"),
    ("heavy", "archiveii_subset_heavy.csv"),
    ("extended", "archiveii_extended.csv"),
]
reps = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 3
datasets = [(name, loadseqs(joinpath(base, file))) for (name, file) in files]
fold(datasets[1][2][1]; molecule=:rna)  # compile once

println("subset,n,median_s,min_s,max_s")
for (name, seqs) in datasets
    ts = Float64[]
    for _ in 1:reps
        GC.gc()
        push!(ts, @elapsed begin
            for s in seqs
                fold(s; molecule=:rna)
            end
        end)
    end
    @printf("%s,%d,%.3f,%.3f,%.3f\n", name, length(seqs), median(ts), minimum(ts), maximum(ts))
end
