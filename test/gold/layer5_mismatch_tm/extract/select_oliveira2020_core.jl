#!/usr/bin/env julia
# Deterministically select a compact stratified Oliveira 2020 subset for routine CI:
# all 64 canonical duplexes plus 64 evenly spaced rows from each mismatch class.
#
# Usage:
#   julia --startup-file=no --project=. test/gold/layer5_mismatch_tm/extract/select_oliveira2020_core.jl \
#       test/gold/layer5_mismatch_tm/data/oliveira2020_mismatch_tm.tsv \
#       > test/gold/layer5_mismatch_tm/data/oliveira2020_mismatch_tm_core.tsv

function main()
    length(ARGS) == 1 || error("usage: select_oliveira2020_core.jl FULL_TSV")
    lines = filter(l -> !isempty(strip(l)), readlines(ARGS[1]))
    header = split(lines[1], '\t')
    col = Dict(name => i for (i, name) in enumerate(header))
    rows = [split(l, '\t'; keepempty=true) for l in lines[2:end]]
    length(rows) == 4096 || error("expected 4096 full rows, found $(length(rows))")

    selected = String[]
    for (class, target) in (("canonical", 64), ("single", 64), ("double", 64), ("triple", 64))
        candidates = filter(r -> r[col["mismatch_class"]] == class, rows)
        sort!(candidates; by = r -> (r[col["sequence_top_5to3"]], r[col["sequence_bottom_aligned"]]))
        length(candidates) >= target ||
            error("class $class has only $(length(candidates)) rows, need $target")
        if length(candidates) == target
            append!(selected, join.(candidates, '\t'))
        else
            idx = round.(Int, range(1, length(candidates); length = target))
            unique!(idx)
            length(idx) == target || error("selection stride produced duplicates for $class")
            append!(selected, [join(candidates[i], '\t') for i in idx])
        end
    end
    sort!(selected; by = s -> parse(Int, split(s, '\t'; limit = 2)[1]))
    println(lines[1])
    for line in selected
        println(line)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
