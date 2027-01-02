module CLI

import ..SeqFold
using ..SeqFold: tm, dg, fold, dot_bracket, tm_batch, dg_batch, fold_batch,
                 MeltingConditions, FoldingConditions, FoldResult

struct UsageError <: Exception
    msg::String
end
Base.showerror(io::IO, e::UsageError) = print(io, e.msg)

struct InputError <: Exception
    msg::String
end
Base.showerror(io::IO, e::InputError) = print(io, e.msg)

const _TM_BOOL_FLAGS = Set(["--overhangs"])
const _TM_VALUE_FLAGS = Set([
    "--conditions", "--seq1-conc", "--seq2-conc", "--na", "--k", "--tris",
    "--mg", "--dntps", "--fasta", "--format", "--threads",
])
const _FOLD_VALUE_FLAGS = Set([
    "--temp", "--molecule", "--salt", "--na", "--k", "--tris", "--mg",
    "--dntps", "--fasta", "--format", "--threads",
])

function _parse_args(args::Vector{String}; bool_flags::Set{String},
                     value_flags::Set{String})
    positionals = String[]
    options = Dict{String,String}()
    bools = Set{String}()
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--"
            append!(positionals, String.(args[(i + 1):end]))
            break
        elseif startswith(arg, "--")
            if occursin('=', arg)
                key_raw, value_raw = split(arg, '='; limit = 2)
                key, value = String(key_raw), String(value_raw)
                if !(key in value_flags)
                    key in bool_flags &&
                        throw(UsageError("option $key does not accept a value"))
                    throw(UsageError("unknown option $key"))
                end
                isempty(value) && throw(UsageError("missing value for option $key"))
                haskey(options, key) && throw(UsageError("duplicate option $key"))
                options[key] = value
            elseif arg in bool_flags
                arg in bools && throw(UsageError("duplicate option $arg"))
                push!(bools, arg)
            elseif arg in value_flags
                i == length(args) && throw(UsageError("missing value for option $arg"))
                raw_value = String(args[i + 1])
                startswith(raw_value, "--") &&
                    throw(UsageError("missing value for option $arg"))
                haskey(options, arg) && throw(UsageError("duplicate option $arg"))
                options[arg] = raw_value
                i += 1
            else
                throw(UsageError("unknown option $arg"))
            end
        elseif arg == "-"
            throw(UsageError("'-' is only valid as the value of --fasta for stdin"))
        elseif startswith(arg, "-")
            throw(UsageError("unknown option $arg"))
        else
            push!(positionals, String(arg))
        end
        i += 1
    end
    return positionals, options, bools
end

function _option_float(options::Dict{String,String}, key::String, default::Float64)
    haskey(options, key) || return default
    raw = options[key]
    value = tryparse(Float64, raw)
    (value === nothing || !isfinite(value)) &&
        throw(UsageError("invalid value for $key: '$raw'"))
    return value
end

function _option_string(options::Dict{String,String}, key::String, default::String)
    return get(options, key, default)
end

function _parse_threads(options::Dict{String,String})
    haskey(options, "--threads") || return 1
    raw = lowercase(options["--threads"])
    raw == "half" && return :half
    raw == "all" && return :all
    value = tryparse(Int, raw)
    (value === nothing || value < 1) &&
        throw(UsageError("invalid value for --threads: '$(options["--threads"])' (expected a positive integer, half, or all)"))
    value > Threads.nthreads() &&
        throw(UsageError("invalid value for --threads: $value exceeds available threads ($(Threads.nthreads()))"))
    return value
end

function _parse_molecule(options::Dict{String,String})
    raw = lowercase(_option_string(options, "--molecule", "auto"))
    raw in ("auto", "dna", "rna") ||
        throw(UsageError("invalid value for --molecule: '$raw' (expected auto, dna, or rna)"))
    return Symbol(raw)
end

function _parse_temp(options::Dict{String,String})
    temp = _option_float(options, "--temp", 37.0)
    -50.0 <= temp <= 150.0 ||
        throw(UsageError("temperature must be between -50 and 150 °C"))
    return temp
end

function _make_melting_conditions(options::Dict{String,String})
    preset_raw = lowercase(_option_string(options, "--conditions", "pcr"))
    preset_raw in ("pcr", "std") ||
        throw(UsageError("invalid value for --conditions: '$preset_raw' (expected pcr or std)"))
    base = MeltingConditions(Symbol(preset_raw))
    seq1 = _option_float(options, "--seq1-conc", base.seq1_conc)
    seq2 = _option_float(options, "--seq2-conc", base.seq2_conc)
    na = _option_float(options, "--na", base.Na)
    k = _option_float(options, "--k", base.K)
    tris = _option_float(options, "--tris", base.Tris)
    mg = _option_float(options, "--mg", base.Mg)
    dntps = _option_float(options, "--dntps", base.dNTPs)
    return try
        MeltingConditions(seq1, seq2, na, k, tris, mg, dntps)
    catch err
        err isa Union{ArgumentError,DomainError,TypeError} || rethrow()
        throw(UsageError(sprint(showerror, err)))
    end
end

function _make_folding_options(options::Dict{String,String}, molecule::Symbol)
    ionic_keys = ("--na", "--k", "--tris", "--mg", "--dntps")
    has_salt = haskey(options, "--salt")
    has_ionic = any(key -> haskey(options, key), ionic_keys)
    has_salt && has_ionic &&
        throw(UsageError("--salt cannot be combined with --na/--k/--tris/--mg/--dntps"))

    salt = has_salt ? _option_float(options, "--salt", NaN) : nothing
    if salt !== nothing
        50.0 <= salt <= 1100.0 ||
            throw(UsageError("invalid value for --salt: $(salt) (expected 50–1100 mM)"))
        molecule == :rna &&
            throw(UsageError("explicit --salt is not supported with --molecule rna"))
    end

    conditions = nothing
    if has_ionic
        na = _option_float(options, "--na", 0.0)
        k = _option_float(options, "--k", 0.0)
        tris = _option_float(options, "--tris", 0.0)
        mg = _option_float(options, "--mg", 0.0)
        dntps = _option_float(options, "--dntps", 0.0)
        conditions = try
            FoldingConditions(na, k, tris, mg, dntps)
        catch err
            err isa Union{ArgumentError,DomainError,TypeError} || rethrow()
            throw(UsageError(sprint(showerror, err)))
        end
    end
    return salt, conditions
end

function _parse_format(options::Dict{String,String}, allowed::Tuple{Vararg{String}})
    fmt = lowercase(_option_string(options, "--format", "text"))
    fmt in allowed ||
        throw(UsageError("invalid value for --format: '$fmt' (expected $(join(allowed, ", ")))"))
    return fmt
end

function _read_fasta(io::IO)
    records = Tuple{String,String}[]
    name = nothing
    sequence = IOBuffer()
    for raw_line in eachline(io)
        line = strip(raw_line)
        isempty(line) && continue
        if startswith(line, '>')
            if name !== nothing
                seq = String(take!(sequence))
                isempty(seq) && throw(InputError("empty FASTA sequence for record '$name'"))
                push!(records, (name, uppercase(seq)))
            end
            header = strip(line[2:end])
            if isempty(header)
                name = "seq$(length(records) + 1)"
            else
                name = String(first(split(header)))
            end
        else
            name === nothing &&
                throw(InputError("malformed FASTA: sequence data before first header"))
            print(sequence, replace(line, r"\s+" => ""))
        end
    end
    if name !== nothing
        seq = String(take!(sequence))
        isempty(seq) && throw(InputError("empty FASTA sequence for record '$name'"))
        push!(records, (name, uppercase(seq)))
    end
    isempty(records) && throw(InputError("empty FASTA input"))
    return records
end

function _read_fasta_option(options::Dict{String,String}, input::IO)
    path = options["--fasta"]
    if path == "-"
        return _read_fasta(input)
    end
    isfile(path) || throw(InputError("FASTA file not found: $path"))
    return open(path, "r") do io
        _read_fasta(io)
    end
end

function _print_tm_single(out::IO, fmt::String, seq::String, value::Float64)
    if fmt == "tsv"
        println(out, "id\tsequence\ttm_c")
        println(out, seq, '\t', seq, '\t', value)
    else
        println(out, "Tm = ", value, " °C")
    end
    return nothing
end

function _print_tm_pair(out::IO, fmt::String, seq1::String, seq2::String, value::Float64)
    if fmt == "tsv"
        println(out, "seq1\tseq2\ttm_c")
        println(out, seq1, '\t', seq2, '\t', value)
    else
        println(out, "Tm = ", value, " °C")
    end
    return nothing
end

function _print_tm_batch(out::IO, fmt::String, records::Vector{Tuple{String,String}},
                         values::Vector{Float64})
    if fmt == "tsv"
        println(out, "id\tsequence\ttm_c")
        for ((id, seq), value) in zip(records, values)
            println(out, id, '\t', seq, '\t', value)
        end
    else
        for ((id, _), value) in zip(records, values)
            println(out, id, "\tTm = ", value, " °C")
        end
    end
    return nothing
end

function _print_dg_single(out::IO, fmt::String, seq::String, value::Float64)
    if fmt == "tsv"
        println(out, "id\tsequence\tdg_kcal_mol")
        println(out, seq, '\t', seq, '\t', value)
    else
        println(out, "dG = ", value, " kcal/mol")
    end
    return nothing
end

function _print_dg_batch(out::IO, fmt::String, records::Vector{Tuple{String,String}},
                         values::Vector{Float64})
    if fmt == "tsv"
        println(out, "id\tsequence\tdg_kcal_mol")
        for ((id, seq), value) in zip(records, values)
            println(out, id, '\t', seq, '\t', value)
        end
    else
        for ((id, _), value) in zip(records, values)
            println(out, id, "\tdG = ", value, " kcal/mol")
        end
    end
    return nothing
end

function _print_fold_single(out::IO, fmt::String, result::FoldResult)
    if fmt == "tsv"
        println(out, "id\tsequence\tdg_kcal_mol\tdot_bracket")
        println(out, result.sequence, '\t', result.sequence, '\t', dg(result),
                '\t', dot_bracket(result))
    elseif fmt == "dot-bracket"
        println(out, dot_bracket(result))
    else
        println(out, "sequence: ", result.sequence)
        println(out, "dG: ", dg(result), " kcal/mol")
        println(out, "structure: ", dot_bracket(result))
    end
    return nothing
end

function _print_fold_batch(out::IO, fmt::String, records::Vector{Tuple{String,String}},
                           results::AbstractVector{FoldResult})
    if fmt == "tsv"
        println(out, "id\tsequence\tdg_kcal_mol\tdot_bracket")
        for ((id, _), result) in zip(records, results)
            println(out, id, '\t', result.sequence, '\t', dg(result),
                    '\t', dot_bracket(result))
        end
    elseif fmt == "dot-bracket"
        for result in results
            println(out, dot_bracket(result))
        end
    else
        for ((id, _), result) in zip(records, results)
            println(out, "id: ", id)
            println(out, "sequence: ", result.sequence)
            println(out, "dG: ", dg(result), " kcal/mol")
            println(out, "structure: ", dot_bracket(result))
            println(out)
        end
    end
    return nothing
end

function _run_tm(args::Vector{String}, input::IO, out::IO)
    positionals, options, bools = _parse_args(args;
        bool_flags = _TM_BOOL_FLAGS, value_flags = _TM_VALUE_FLAGS)
    fmt = _parse_format(options, ("text", "tsv"))
    conditions = _make_melting_conditions(options)
    threads = _parse_threads(options)
    overhangs = "--overhangs" in bools

    if haskey(options, "--fasta")
        isempty(positionals) ||
            throw(UsageError("--fasta cannot be combined with positional sequences"))
        overhangs &&
            throw(UsageError("--overhangs is only valid for a duplex pair"))
        records = _read_fasta_option(options, input)
        values = tm_batch([seq for (_, seq) in records]; conditions = conditions,
                          nthreads = threads)
        _print_tm_batch(out, fmt, records, values)
        return 0
    end

    length(positionals) in (1, 2) ||
        throw(UsageError("tm expects one sequence, two sequences for a duplex, or --fasta FILE/-"))
    if length(positionals) == 1
        overhangs &&
            throw(UsageError("--overhangs is only valid for a duplex pair"))
        seq = uppercase(positionals[1])
        value = tm(seq; conditions = conditions)
        _print_tm_single(out, fmt, seq, value)
    else
        seq1 = uppercase(positionals[1])
        seq2 = uppercase(positionals[2])
        value = tm(seq1, seq2; conditions = conditions, overhangs = overhangs)
        _print_tm_pair(out, fmt, seq1, seq2, value)
    end
    return 0
end

function _run_fold_command(command::String, args::Vector{String}, input::IO, out::IO)
    positionals, options, _ = _parse_args(args;
        bool_flags = Set{String}(), value_flags = _FOLD_VALUE_FLAGS)
    allowed_formats = command == "fold" ? ("text", "tsv", "dot-bracket") : ("text", "tsv")
    fmt = _parse_format(options, allowed_formats)
    temp = _parse_temp(options)
    molecule = _parse_molecule(options)
    salt, conditions = _make_folding_options(options, molecule)
    threads = _parse_threads(options)

    if haskey(options, "--fasta")
        isempty(positionals) ||
            throw(UsageError("--fasta cannot be combined with positional sequences"))
        records = _read_fasta_option(options, input)
        seqs = [seq for (_, seq) in records]
        if command == "dg"
            values = dg_batch(seqs; temp = temp, molecule = molecule, salt = salt,
                              conditions = conditions, nthreads = threads)
            _print_dg_batch(out, fmt, records, values)
        else
            results = fold_batch(seqs; temp = temp, molecule = molecule, salt = salt,
                                 conditions = conditions, nthreads = threads)
            _print_fold_batch(out, fmt, records, results)
        end
        return 0
    end

    length(positionals) == 1 ||
        throw(UsageError("$command expects one sequence or --fasta FILE/-"))
    seq = uppercase(positionals[1])
    if command == "dg"
        value = dg(seq; temp = temp, molecule = molecule, salt = salt,
                   conditions = conditions)
        _print_dg_single(out, fmt, seq, value)
    else
        result = fold(seq; temp = temp, molecule = molecule, salt = salt,
                      conditions = conditions)
        _print_fold_single(out, fmt, result)
    end
    return 0
end

function _version_string()
    version = Base.pkgversion(parentmodule(@__MODULE__))
    return version === nothing ? "seqfold-jl unknown" : "seqfold-jl $version"
end

function _help_text(command::Union{Nothing,String})
    if command === nothing
        return """
        SeqFold.jl command-line interface

        Usage:
          seqfold-jl <command> [options]
          seqfold-jl --help
          seqfold-jl --version

        Commands:
          tm      Calculate DNA melting temperature (single, duplex pair, or FASTA batch)
          dg      Calculate minimum free energy (single or FASTA batch)
          fold    Predict minimum free energy secondary structure (single or FASTA batch)

        Run 'seqfold-jl <command> --help' for command-specific options.
        """
    elseif command == "tm"
        return """
        Usage:
          seqfold-jl tm SEQUENCE [options]
          seqfold-jl tm TOP BOTTOM [options]
          seqfold-jl tm --fasta FILE [options]
          seqfold-jl tm --fasta - [options]

        Options:
          --conditions pcr|std   Condition preset (default: pcr)
          --seq1-conc N          First-strand concentration, nM
          --seq2-conc N          Second-strand concentration, nM
          --na N                 Na+ concentration, mM
          --k N                  K+ concentration, mM
          --tris N               Tris concentration, mM
          --mg N                 Mg2+ concentration, mM
          --dntps N              Total dNTP concentration, mM
          --overhangs            Enable dangling ends (duplex pair only)
          --fasta FILE|-         Read sequences from FASTA input
          --format text|tsv      Output format (default: text)
          --threads N|half|all   Batch worker count (default: 1)
        """
    elseif command == "dg"
        return """
        Usage:
          seqfold-jl dg SEQUENCE [options]
          seqfold-jl dg --fasta FILE [options]
          seqfold-jl dg --fasta - [options]

        Options:
          --temp C               Temperature in °C (default: 37)
          --molecule auto|dna|rna Molecule type (default: auto)
          --salt N               DNA monovalent salt, mM (50–1100)
          --na N                 Na+ concentration, mM
          --k N                  K+ concentration, mM
          --tris N               Tris concentration, mM
          --mg N                 Mg2+ concentration, mM
          --dntps N              Total dNTP concentration, mM
          --fasta FILE|-         Read sequences from FASTA input
          --format text|tsv      Output format (default: text)
          --threads N|half|all   Batch worker count (default: 1)
        """
        else
        return """
        Usage:
          seqfold-jl fold SEQUENCE [options]
          seqfold-jl fold --fasta FILE [options]
          seqfold-jl fold --fasta - [options]

        Options:
          --temp C                 Temperature in °C (default: 37)
          --molecule auto|dna|rna Molecule type (default: auto)
          --salt N                 DNA monovalent salt, mM (50–1100)
          --na N                   Na+ concentration, mM
          --k N                    K+ concentration, mM
          --tris N                 Tris concentration, mM
          --mg N                   Mg2+ concentration, mM
          --dntps N                Total dNTP concentration, mM
          --fasta FILE|-           Read sequences from FASTA input
          --format text|tsv|dot-bracket Output format (default: text)
          --threads N|half|all     Batch worker count (default: 1)
        """
    end
end

function _dispatch(args::Vector{String}, input::IO, out::IO)
    isempty(args) && throw(UsageError("missing command; use 'seqfold-jl --help'"))
    command = args[1]
    rest = args[2:end]
    if command == "--help"
        isempty(rest) || throw(UsageError("--help does not accept arguments"))
        print(out, _help_text(nothing))
        return 0
    elseif command == "--version"
        isempty(rest) || throw(UsageError("--version does not accept arguments"))
        println(out, _version_string())
        return 0
    elseif command in ("tm", "dg", "fold")
        if any(==("--help"), rest)
            print(out, _help_text(command))
            return 0
        end
        return command == "tm" ? _run_tm(rest, input, out) :
               _run_fold_command(command, rest, input, out)
    else
        throw(UsageError("unknown command '$command'"))
    end
end

"""
    run_cli(args; input=stdin, out=stdout, err=stderr) -> Int

Run the `seqfold-jl` command-line interface with `args` and return the process
exit code (`0` success, `1` input/data error, `2` usage error). Results are
written to `out`; diagnostics are written to `err`.
"""
function run_cli(args::AbstractVector{<:AbstractString};
                 input::IO = stdin, out::IO = stdout, err::IO = stderr)::Int
    try
        return _dispatch(String.(args), input, out)
    catch e
        if e isa UsageError
            println(err, "seqfold-jl: error: ", sprint(showerror, e))
            println(err, "Try 'seqfold-jl --help' for usage.")
            return 2
        elseif e isa InputError
            println(err, "seqfold-jl: error: ", sprint(showerror, e))
            return 1
        elseif e isa InterruptException
            rethrow()
        else
            println(err, "seqfold-jl: error: ", sprint(showerror, e))
            return 1
        end
    end
end

function (@main)(args)
    return run_cli(args)
end

end # module
