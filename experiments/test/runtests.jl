using Test
using SatelliteToolboxBase: OrbitStateVector
include("../scripts/constellation.jl")

@testset "constellation builder" begin
    @test isempty(build_optimized_constellation(; orbits=0))
    satellites = build_optimized_constellation(; orbits=1)
    @test length(satellites) == 100
    @test all(satellite -> satellite isa Propagator, satellites)
    for satellite in satellites
        position = Propagators.propagate!(satellite, 0, OrbitStateVector).r
        @test 7.3e6 < sqrt(sum(abs2, position)) < 7.5e6
    end
end
