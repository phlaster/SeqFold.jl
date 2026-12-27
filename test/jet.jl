# JET.jl type-stability checks.

@testset "JET.jl" begin
    JET.test_package(SeqFold; target_modules = (SeqFold,))
end
