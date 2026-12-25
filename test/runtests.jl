using Incertus
using DataFrames
using Random
using Statistics
using Test

include("testutils.jl")

@testset "Incertus.jl" begin
    include("test_constructors.jl")
    include("test_probabilities.jl")
    include("test_properties.jl")
    include("test_characteristics.jl")
    include("test_reproducibility.jl")
    include("test_aqua.jl")
end
