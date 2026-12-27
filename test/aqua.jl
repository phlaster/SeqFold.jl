# Aqua.jl package-quality checks.

@testset "Aqua.jl" begin
    Aqua.test_all(SeqFold)
end
