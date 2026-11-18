using Test: @testset

using QuantumSatelliteTools

include("test_tles.jl")

@testset "QuantumSatelliteTools.jl" begin
    include("test_helpers.jl")
    include("test_astronomy_geometry.jl")
    include("test_types.jl")
    include("test_freespace_channels.jl")
    include("test_geographic_data.jl")
    include("test_generate_ground_stations.jl")
    include("test_loss_calculation.jl")
    include("test_generate_satellites.jl")
    include("test_simulator.jl")
end
