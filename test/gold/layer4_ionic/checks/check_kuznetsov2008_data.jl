# Data-provenance/schema checks for Layer 4 ionic folding observations.
# Source: Kuznetsov et al. (2008), NAR 36:1098-1112, DOI 10.1093/nar/gkm1083,
# Table 1 (RNA hairpins in 2.5 mM MgCl2).

const KUZNETSOV_TSV = joinpath(@__DIR__, "..", "data", "kuznetsov2008_rna_hairpins.tsv")

function _read_kuznetsov_rows(path = KUZNETSOV_TSV)
    lines = filter(l -> !isempty(strip(l)) && !startswith(strip(l), '#'), readlines(path))
    header = split(lines[1], '\t')
    rows = Dict{String, Vector{String}}()
    for line in lines[2:end]
        fields = split(line, '\t')
        length(fields) == length(header) ||
            error("Kuznetsov TSV column count mismatch: got $(length(fields)), expected $(length(header))")
        rows[fields[1]] = String.(fields)
    end
    return header, rows
end

@testset "Kuznetsov 2008 RNA Mg hairpin data" begin
    header, rows = _read_kuznetsov_rows()
    @test header[1:5] == ["name", "sequence", "molecule", "loop_size_nt", "modified_nucleotide"]
    @test length(rows) == 4
    for (name, loop_size, expected_seq, expected_pos) in (
        ("RNA_Mg_loop4", 4, "CGAUCUUCCGAUCG", 11),
        ("RNA_Mg_loop9", 9, "CGAUCUUUUUUUCCGAUCG", 16),
        ("RNA_Mg_loop19", 19, "CGAUCUUUUUUUUUUUUUUUUUCCGAUCG", 26),
        ("RNA_Mg_loop34", 34, "CGAUCUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUUCCGAUCG", 41),
    )
        fields = rows[name]
        row = Dict(zip(header, fields))
        @test row["molecule"] == "RNA"
        @test parse(Int, row["loop_size_nt"]) == loop_size
        @test row["sequence"] == expected_seq
        @test length(row["sequence"]) == length(expected_seq)
        # The paper reports 2AP substituted at stem A* (Figure 1); the TSV
        # keeps the canonical A sequence and records the modified position.
        @test row["modified_nucleotide"] == "2AP"
        @test parse(Int, row["modified_position_1based"]) == expected_pos
        @test row["sequence"][expected_pos] == 'A'
        @test parse(Float64, row["Mg_mM"]) == 2.5
        @test parse(Float64, row["Tris_mM"]) == 10.0
        @test parse(Float64, row["Tm_C"]) > 0.0
        @test parse(Float64, row["Tm_uncertainty_C"]) == 1.0
        @test parse(Float64, row["deltaH_vH_kcal_mol"]) < 0.0
        @test parse(Float64, row["deltaH_uncertainty_kcal_mol"]) == 5.0
        @test row["doi"] == "10.1093/nar/gkm1083"
    end
end

@testset "Kuznetsov 2008 RNA Mg hairpin model check" begin
    # Validate the opt-in Tan & Chen (2008) hairpin loop correction against
    # primary experimental values. The published empirical loop relations were
    # fitted/validated for loop sizes up to 18 nt (N <= 20); the larger-loop
    # rows are retained as gold observations but are outside the current model
    # applicability range and are not used for this gate.
    #
    # Experimental folding ΔG at 37 °C is derived from the two-state van't Hoff
    # parameters in Table 1 using ΔG(T) = ΔH_vH * (1 - T/Tm). ΔH_vH is negative
    # as printed in the paper, giving negative folding ΔG below Tm.
    header, rows = _read_kuznetsov_rows()
    T37 = 37.0 + 273.15
    errors = Float64[]
    by_loop = Dict{Int, Tuple{Float64, Float64}}()
    for fields in values(rows)
        row = Dict(zip(header, fields))
        loop_size = parse(Int, row["loop_size_nt"])
        loop_size <= 18 || continue
        tm_K = parse(Float64, row["Tm_C"]) + 273.15
        dh = parse(Float64, row["deltaH_vH_kcal_mol"])
        expected = dh * (1.0 - T37 / tm_K)
        cond = FoldingConditions(
            Na = parse(Float64, row["Na_mM"]),
            K = parse(Float64, row["K_mM"]),
            Tris = parse(Float64, row["Tris_mM"]),
            Mg = parse(Float64, row["Mg_mM"]),
            dNTPs = parse(Float64, row["dNTPs_mM"]),
        )
        predicted = dg(row["sequence"]; temp = 37.0, molecule = :rna, conditions = cond)
        push!(errors, predicted - expected)
        by_loop[loop_size] = (expected, predicted)
    end
    @test length(errors) == 2 # loop sizes 4 and 9 nt are within model range
    # Absolute ΔG check is a composite check: it includes the loop correction,
    # the not-yet-modeled stem Mg2+ contribution, and the 2AP modification in
    # the experimental stem. Keep it as a loose sanity gate.
    @test maximum(abs, errors) <= 1.5
    @test sum(abs, errors) / length(errors) <= 1.2
    mae = sum(abs, errors) / length(errors)
    # Loop9 and loop4 share the same stem and 2AP modification, so ΔΔG isolates
    # the loop-size dependence of the experimental vs predicted stability.
    ddg_expected = by_loop[9][1] - by_loop[4][1]
    ddg_predicted = by_loop[9][2] - by_loop[4][2]
    ddg_error = ddg_predicted - ddg_expected
    @test abs(ddg_error) <= 1.0
    if mae <= 1.2 && abs(ddg_error) <= 1.0
        println("Kuznetsov 2008 RNA Mg hairpin validation: n=$(length(errors)), " *
                "MAE=$(round(mae, digits=2)) kcal/mol, " *
                "ΔΔG(loop9-loop4) error=$(round(ddg_error, digits=2)) kcal/mol")
    end
end