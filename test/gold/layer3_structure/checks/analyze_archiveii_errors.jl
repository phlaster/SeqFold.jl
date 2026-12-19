#!/usr/bin/env julia
#
# Error-pattern analysis for the extended ArchiveII benchmark.
# Reports per-family/length sensitivity/PPV/F1 and missed-reference-pair rates
# by pair class (leaf/single/multi child) and pair span.
#
# Run with:
#   julia --project=. test/gold/layer3_structure/checks/analyze_archiveii_errors.jl

using SeqFold, Printf

function parse_pairs(db::AbstractString)
    stack = Int[]
    pairs = Tuple{Int,Int}[]
    for (i,c) in enumerate(db)
        if c == '('
            push!(stack, i)
        elseif c == ')'
            j = pop!(stack)
            push!(pairs, (j, i))
        end
    end
    sort!(pairs)
    return pairs
end

function pair_classes(pairs)
    # classify each pair by number of immediate child pairs: 0=leaf,1=single,>=2=multi
    set = Set(pairs)
    count = Dict{Tuple{Int,Int},Int}()
    stack = Tuple{Int,Int}[]
    for p in pairs
        while !isempty(stack) && p[1] > stack[end][2]
            pop!(stack)
        end
        if !isempty(stack)
            parent = stack[end]
            count[parent] = get(count, parent, 0) + 1
        end
        push!(stack, p)
    end
    return count
end

function classify(pairs)
    count = pair_classes(pairs)
    cls = Dict{Tuple{Int,Int},Symbol}()
    for p in pairs
        c = get(count, p, 0)
        cls[p] = c == 0 ? :leaf : c == 1 ? :single : :multi
    end
    return cls
end

path = joinpath(@__DIR__, "..", "data", "archiveii_extended.csv")
lines = readlines(path)
fam = Dict{String, Vector{Tuple{Float64,Float64}} }()
# store per family: [ref multi, pred multi, missed multi, total ref multi, ...] simpler arrays of records
records = NamedTuple[]
t0 = time()
for (ln,line) in enumerate(lines)
    ln == 1 && continue
    parts = split(line, ',')
    family = parts[2]; len = parse(Int, parts[3]); seq = parts[4]; refdb = parts[5]
    preddb = dot_bracket(seq, fold(seq))
    rp = parse_pairs(refdb); pp = parse_pairs(preddb)
    rs = Set(rp); ps = Set(pp)
    tp = length(intersect(rs, ps))
    s = tp / max(length(rs),1); p = tp / max(length(ps),1)
    f = (s+p)==0 ? 0.0 : 2*s*p/(s+p)
    rcls = classify(rp); pcls = classify(pp)
    missed = [x for x in rp if !(x in ps)]
    extra = [x for x in pp if !(x in rs)]
    m_by = Dict(k=>0 for k in (:leaf,:single,:multi))
    r_by = Dict(k=>0 for k in (:leaf,:single,:multi))
    for x in rp
        k = rcls[x]; r_by[k]+=1
    end
    for x in missed
        k = rcls[x]; m_by[k]+=1
    end
    e_by = Dict(k=>0 for k in (:leaf,:single,:multi))
    for x in extra
        k = pcls[x]; e_by[k]+=1
    end
    # pair length bins for ref pairs missed
    mlen = Dict(k=>0 for k in (:short,:mid,:long))
    rlen = Dict(k=>0 for k in (:short,:mid,:long))
    for x in rp
        d=x[2]-x[1]; k = d<10 ? :short : d<50 ? :mid : :long
        rlen[k]+=1
    end
    for x in missed
        d=x[2]-x[1]; k = d<10 ? :short : d<50 ? :mid : :long
        mlen[k]+=1
    end
    push!(records, (;family, len, nref=length(rp), npred=length(pp), tp,
        sens=s, ppv=p, f1=f, n_multi_ref=count(==( :multi),values(rcls)),
        n_multi_pred=count(==( :multi),values(pcls)),
        m_leaf=m_by[:leaf], r_leaf=r_by[:leaf], m_single=m_by[:single], r_single=r_by[:single],
        m_multi=m_by[:multi], r_multi=r_by[:multi],
        e_multi=e_by[:multi], e_single=e_by[:single], e_leaf=e_by[:leaf],
        m_short=mlen[:short], r_short=rlen[:short], m_mid=mlen[:mid], r_mid=rlen[:mid], m_long=mlen[:long], r_long=rlen[:long]))
end
elapsed=time()-t0
println("extended n=", length(records), " time=", round(elapsed;digits=1))
function summ(label, rs)
    n=length(rs)
    s=sum(r.sens for r in rs)/n; p=sum(r.ppv for r in rs)/n; f=sum(r.f1 for r in rs)/n
    @printf("%-16s n=%3d sens=%.3f ppv=%.3f f1=%.3f pairs ref=%d pred=%d miss_leaf=%.2f miss_single=%.2f miss_multi=%.2f extra_multi=%.1f multi_ref=%.1f multi_pred=%.1f\n",
      label,n,s,p,f,
      sum(r.nref for r in rs), sum(r.npred for r in rs),
      sum(r.r_leaf==0 ? 0.0 : r.m_leaf/r.r_leaf for r in rs)/n,
      sum(r.r_single==0 ? 0.0 : r.m_single/r.r_single for r in rs)/n,
      sum(r.r_multi==0 ? 0.0 : r.m_multi/r.r_multi for r in rs)/n,
      sum(r.e_multi for r in rs)/n, sum(r.n_multi_ref for r in rs)/n, sum(r.n_multi_pred for r in rs)/n)
end
summ("ALL", records)
for fam in sort(unique(r.family for r in records))
    summ(fam, filter(r->r.family==fam, records))
end
for (name, lo, hi) in [("len<=120",0,120),("121-250",121,250),("251-512",251,512)]
    summ(name, filter(r->r.len>=lo && r.len<=hi, records))
end
println("ref pair length miss rates:")
for k in (:short,:mid,:long)
    tot = sum(getfield(r, Symbol("r_"*String(k))) for r in records)
    miss = sum(getfield(r, Symbol("m_"*String(k))) for r in records)
    println("  ", k, " total=", tot, " missed=", miss, " rate=", round(miss/max(tot,1);digits=3))
end
