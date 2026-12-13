using PermanentalNetworks
using Test
using Aqua
using JET

@testset "PermanentalNetworks.jl" begin

@testset "loads" begin
    @test isdefined(PermanentalNetworks, :MatrixPermanents)
end

@testset "Graphs extension" begin
    @test Base.get_extension(PermanentalNetworks, :PermanentalNetworksGraphsExt) === nothing
    @eval using Graphs
    @test Base.get_extension(PermanentalNetworks, :PermanentalNetworksGraphsExt) isa Module
end

@testset "Code quality (Aqua.jl)" begin
    Aqua.test_all(PermanentalNetworks)
end

@testset "Code linting (JET.jl)" begin
    JET.test_package(PermanentalNetworks; target_modules = (PermanentalNetworks,))
end

end
