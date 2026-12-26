# Long-RNA per-call benchmark on representative ArchiveII extended sequences.
# Usage: julia --startup-file=no --project=. test/benchmarks/measure_long_rna.jl [csv] [reps]
# Prints CSV: length,id,family,median_ms,alloc_mb

using SeqFold, Statistics, Printf

function loadseqs(path)
    rows = NamedTuple[]
    for line in readlines(path)[2:end]
        isempty(line) && continue
        p = split(line, ',')
        length(p) < 5 && continue
        push!(rows, (id=p[1], family=p[2], len=parse(Int, p[3]), seq=p[4]))
    end
    return rows
end

csv = length(ARGS) >= 1 ? ARGS[1] : "test/gold/layer3_structure/data/archiveii_extended.csv"
reps = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 3
rows = loadseqs(csv)
selected = NamedTuple[]
for target in (512, 446, 397, 350, 320, 299, 250, 200, 173)
    idx = argmin([abs(r.len - target) for r in rows])
    r = rows[idx]
    any(x -> x.id == r.id, selected) || push!(selected, r)
end
fold(selected[end].seq; molecule=:rna)  # compile once

println("length,id,family,median_ms,alloc_mb")
for r in selected
    warm = fold(r.seq; molecule=:rna)
    ts = Float64[]
    for _ in 1:reps
        GC.gc()
        push!(ts, @elapsed fold(r.seq; molecule=:rna))
    end
    al = @allocated fold(r.seq; molecule=:rna)
    @printf("%d,%s,%s,%.3f,%.2f\n", r.len, r.id, r.family, median(ts) * 1000, al / 1e6)
end
