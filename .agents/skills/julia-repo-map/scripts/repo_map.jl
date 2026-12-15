#!/usr/bin/env julia
#
# repo_map.jl — derive a live structural map of a Julia package.
#
# Prints markdown to stdout and never modifies a file, so the map cannot go
# stale: it is regenerated on demand. Standard library only (TOML), works
# without instantiating the package.
#
# Usage:
#   julia --startup-file=no repo_map.jl [PKG_ROOT] [--short]
#
#   PKG_ROOT  package root (default: current directory)
#   --short   omit the docstring/doctest audit sections
#
# Sections: Project, Modules, Files, Public surface, Extensions, Tests,
#           Docs hygiene, Undocumented public symbols (heuristic).

using TOML: TOML

# ---------------------------------------------------------------------------
# helpers

strip_bom(s) = replace(s, "\r\n" => "\n", "\ufeff" => "")

readtext(p) = strip_bom(read(p, String))

showpath(p, root) = relpath(p, root)

function collect_files(root::AbstractString, dir::AbstractString)
    base = joinpath(root, dir)
    out = String[]
    isdir(base) || return out
    for (dirpath, _, names) in walkdir(base)
        parts = splitpath(relpath(dirpath, base))
        any(p -> p in (".git", ".venv", "node_modules", "__pycache__", "build", ".julia"), parts) && continue
        for n in names
            endswith(n, ".jl") && push!(out, joinpath(dirpath, n))
        end
    end
    sort!(out)
end

linecount(p) = begin
    t = readtext(p)
    count(==('\n'), t) + (isempty(t) || endswith(t, "\n") ? 0 : 1)
end

doc_quotes(l) = length(collect(eachmatch(r"\"\"\"", l)))

"Per-line flag: is this line part of a (triple-quoted) docstring block?"
function docstring_mask(lines)
    mask = falses(length(lines))
    open = false
    for (i, l) in enumerate(lines)
        nq = doc_quotes(l)
        if open
            mask[i] = true
            nq == 1 && (open = false)
        elseif nq >= 1
            mask[i] = true
            nq == 1 && (open = true)
        end
    end
    return mask
end

"Line indices where a docstring block closes."
function docstring_closings(lines, mask)
    closes = Int[]
    for (i, l) in enumerate(lines)
        mask[i] || continue
        nq = doc_quotes(l)
        nq == 0 && continue
        nxt = i < length(lines) ? mask[i+1] : false
        if !nxt || nq == 2
            push!(closes, i)
        end
    end
    return closes
end

"Does `line` define `name` (common Julia definition forms)?"
function is_definition_line(name::AbstractString, line::AbstractString)
    s = lstrip(line)
    startswith(s, "#") && return false
    # note: `(?![A-Za-z0-9_])` rather than `\b`, so names ending in `!` match too
    rx = Regex("^(?:function|macro|const|struct|mutable\\s+struct|abstract\\s+type|primitive\\s+type|module)\\s+" *
               escape_string(name) * "(?![A-Za-z0-9_])|^" * escape_string(name) * "(?:\\{|\\()")
    return occursin(rx, s)
end

# ---------------------------------------------------------------------------
# data

function project_data(root)
    path = joinpath(root, "Project.toml")
    isfile(path) || return nothing
    try
        return TOML.parsefile(path)
    catch
        return nothing
    end
end

function entry_module(root, name)
    src = joinpath(root, "src")
    isdir(src) || return nothing
    if name isa AbstractString
        candidate = joinpath(src, name * ".jl")
        isfile(candidate) && return candidate
    end
    for f in collect_files(root, "src")
        occursin(r"^\s*module\s+\w+", readtext(f)) && return f
    end
    return nothing
end

function include_order(entry)
    out = String[]
    for line in split(readtext(entry), '\n')
        m = match(r"^\s*include\(\"([^\"]+)\.jl\"\)", line)
        m === nothing && continue
        push!(out, "./" * m.captures[1] * ".jl")
    end
    return out
end

function public_surface(files)
    exported = Tuple{String,String}[]
    publicd = Tuple{String,String}[]
    for f in files
        for line in split(readtext(f), '\n')
            s = strip(line)
            m = match(r"^(export|public)\s+(.+)$", s)
            m === nothing && continue
            target = m.captures[1] == "export" ? exported : publicd
            for raw in split(m.captures[2], ',')
                sym = strip(strip(first(split(raw, '#'))))
                isempty(sym) || push!(target, (sym, f))
            end
        end
    end
    return exported, publicd
end

function extension_map(proj)
    proj isa AbstractDict || return Tuple{String,String}[]
    ext = get(proj, "extensions", nothing)
    ext isa AbstractDict || return Tuple{String,String}[]
    return [(string(k), v isa AbstractVector ? join(string.(v), ", ") : string(v))
            for (k, v) in sort(collect(ext); by=first)]
end

"Testset names: top-level ones, plus children when a single root wraps everything."
function testset_names(root)
    p = joinpath(root, "test", "runtests.jl")
    isfile(p) || return String[]
    found = Tuple{Int,String}[]
    for line in split(readtext(p), '\n')
        m = match(r"^(\s*)@testset\b[^\"']*\"([^\"]+)\"", line)
        m === nothing && continue
        push!(found, (length(m.captures[1]), m.captures[2]))
    end
    isempty(found) && return String[]
    minind = minimum(first, found)
    roots = unique([n for (ind, n) in found if ind == minind])
    if length(roots) == 1
        rest = [(ind, n) for (ind, n) in found if ind > minind]
        if !isempty(rest)
            nextind = minimum(first, rest)
            children = unique([n for (ind, n) in rest if ind == nextind])
            return vcat(roots, children)
        end
    end
    return roots
end

"Public symbols with no docstring detected above any of their definitions."
function undocumented(files, symbols, root)
    seen = Dict{String,Bool}(s => false for s in symbols)       # any definition found
    documented = Dict{String,Bool}(s => false for s in symbols)
    where_seen = Dict{String,String}()
    for f in files
        lines = split(readtext(f), '\n')
        mask = docstring_mask(lines)
        closes = docstring_closings(lines, mask)
        for (i, l) in enumerate(lines)
            mask[i] && continue
            for name in symbols
                is_definition_line(name, l) || continue
                seen[name] = true
                get!(where_seen, name, "$(showpath(f, root)):$i")
                any(c -> i - c in 1:3, closes) && (documented[name] = true)
            end
        end
    end
    out = String[]
    for name in symbols
        seen[name] || push!(out, "$name  (definition not located)")
        seen[name] && !documented[name] && push!(out, "$name  ($(where_seen[name]))")
    end
    return out
end

# ---------------------------------------------------------------------------
# output

function emit(root::AbstractString, short::Bool)
    proj = project_data(root)
    name = proj isa AbstractDict ? get(proj, "name", nothing) : nothing
    version = proj isa AbstractDict ? get(proj, "version", nothing) : nothing

    src_files = collect_files(root, "src")
    ext_files = collect_files(root, "ext")
    test_files = collect_files(root, "test")
    doc_files = collect_files(root, "docs/src")

    println("# Package map (generated — regenerate, do not store)")
    println()
    println("## Project")
    println()
    if proj === nothing
        println("- `Project.toml` not readable; check the package root.")
    else
        name === nothing || println("- name: `", name, "`")
        version === nothing || println("- version: `", version, "`")
        deps = get(proj, "deps", Dict())
        weak = get(proj, "weakdeps", Dict())
        println("- deps: ", deps isa AbstractDict && !isempty(deps) ? join(sort(collect(keys(deps))), ", ") : "none")
        weak isa AbstractDict && !isempty(weak) && println("- weakdeps: ", join(sort(collect(keys(weak))), ", "))
    end

    entry = entry_module(root, name)
    println()
    println("## Modules")
    println()
    if entry === nothing
        println("- entry module not located under `src/`")
    else
        inc = include_order(entry)
        println("- entry: `", showpath(entry, root), "`", isempty(inc) ? "" : " → " * join(inc, ", "))
    end

    println()
    println("## Files")
    println()
    for (label, files) in (("src", src_files), ("ext", ext_files), ("test", test_files), ("docs/src", doc_files))
        isempty(files) && continue
        println("- `", label, "` — ", length(files), " files, ", sum(linecount, files), " lines")
    end

    exported, publicd = public_surface(src_files)
    println()
    println("## Public surface")
    println()
    if isempty(exported) && isempty(publicd)
        println("- none declared in `src/`")
    else
        order = String[]
        byfile = Dict{String,Tuple{Vector{String},Vector{String}}}()
        for (list, is_export) in ((exported, true), (publicd, false))
            for (sym, f) in list
                rel = showpath(f, root)
                rel in order || push!(order, rel)
                e, p = get!(byfile, rel, (String[], String[]))
                is_export ? push!(e, sym) : push!(p, sym)
            end
        end
        for rel in order
            e, p = byfile[rel]
            parts = String[]
            isempty(e) || push!(parts, "export: " * join(unique(e), ", "))
            isempty(p) || push!(parts, "public: " * join(unique(p), ", "))
            println("- `", rel, "` — ", join(parts, " · "))
        end
    end

    exts = extension_map(proj)
    println()
    println("## Extensions")
    println()
    isempty(exts) ? println("- none") : foreach(t -> println("- `", t[1], "` ← ", t[2]), exts)

    ts = testset_names(root)
    println()
    println("## Tests")
    println()
    isempty(ts) ? println("- no `test/runtests.jl` testsets found") :
        println("- suites: ", join(["\"$t\"" for t in ts], ", "))

    if !short
        println()
        println("## Docs hygiene")
        println()
        if isempty(src_files)
            println("- no source files")
        else
            stats = [(count(l -> occursin("jldoctest", l), split(readtext(f), '\n')), showpath(f, root)) for f in src_files]
            sort!(stats; rev=true, by=first)
            println("- doctest blocks: ", join(["`$(f)` $(n)" for (n, f) in stats], " · "))
        end

        syms = unique(vcat([s for (s, _) in exported], [s for (s, _) in publicd]))
        println()
        println("## Undocumented public symbols (heuristic)")
        println()
        if isempty(syms)
            println("- nothing to check")
        else
            und = undocumented(src_files, syms, root)
            if isempty(und)
                println("- none detected")
            else
                foreach(u -> println("- ", u), und)
                println()
                println("Heuristic: expects a docstring immediately above a definition. Verify before acting.")
            end
        end
    end
end

function main(args)
    short = "--short" in args
    positional = [a for a in args if !startswith(a, "-")]
    root = isempty(positional) ? pwd() : abspath(first(positional))
    if !isdir(root)
        println(stderr, "repo_map: not a directory: ", root)
        return 1
    end
    try
        emit(root, short)
    catch err
        # Piping into `head` closes stdout early; exit quietly instead of a
        # stack trace on EPIPE.
        err isa Base.IOError && return 0
        rethrow()
    end
    return 0
end

exit(main(ARGS))
