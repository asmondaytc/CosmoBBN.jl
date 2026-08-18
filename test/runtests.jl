using CosmoBBN
using Test

@testset "CosmoBBN" begin
    include("test_parameters.jl")
    include("test_cosmology.jl")
    include("test_network.jl")
    include("test_integrate.jl")
    include("test_sm_compare.jl")
end
