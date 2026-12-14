using Test: @testset

using QuantumSatelliteTools

include("fixtures/tles.jl")

@testset "QuantumSatelliteTools.jl" begin
    include("physics/test_astronomy_geometry.jl")
    include("physics/test_freespace_channels.jl")
    include("physics/test_loss_calculation.jl")
    include("network/test_network.jl")
    include("inputs/test_geographic_data.jl")
    include("inputs/test_ground_stations.jl")
    include("inputs/test_satellite_catalog.jl")
    include("inputs/test_satellites.jl")
    include("network/test_simulator.jl")
    include("ext/test_pythonplot_ext.jl")
end
