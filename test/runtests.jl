using PermanentalNetworks
using Test
using Aqua
using JET
using LinearAlgebra
using Random
using SparseArrays

include("helpers.jl")

@testset "PermanentalNetworks.jl" begin

include("fixtures.jl")
include("identities.jl")
include("regimes.jl")
include("phase2.jl")
include("multilayer.jl")
include("temporal.jl")
include("nulls.jl")
include("exchange.jl")
include("audit.jl")
include("fractional.jl")
include("susceptibility.jl")
include("cyclelengths.jl")
include("bosegas.jl")
include("feedback.jl")

@testset "Graphs extension" begin
    @test Base.get_extension(PermanentalNetworks, :PermanentalNetworksGraphsExt) === nothing
    @eval using Graphs
    @test Base.get_extension(PermanentalNetworks, :PermanentalNetworksGraphsExt) isa Module
    include("graphs_ext.jl")
end

@testset "ExchangeClearing extension" begin
    @test Base.get_extension(PermanentalNetworks, :PermanentalNetworksExchangeClearingExt) === nothing
    @eval using ExchangeClearing
    @test Base.get_extension(PermanentalNetworks, :PermanentalNetworksExchangeClearingExt) isa Module
    include("exchangeclearing_ext.jl")
end

@testset "Code quality (Aqua.jl)" begin
    Aqua.test_all(PermanentalNetworks)
end

@testset "Code linting (JET.jl)" begin
    JET.test_package(PermanentalNetworks; target_modules = (PermanentalNetworks,))
end

end
