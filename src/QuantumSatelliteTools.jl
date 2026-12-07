"""
    QuantumSatelliteTools

Geometry, optical channels, satellite/station generation, and network simulation.
Import functions from their owning submodules. Plotting is an optional PyPlot/PyCall
extension; geographic datasets load on first use.
"""
module QuantumSatelliteTools

export AstronomyGeometry, FreespaceChannels, LossCalculation
export GroundStations, SatelliteCatalog, Satellites
export Network, Simulator

include("Physics/AstronomyGeometry/AstronomyGeometry.jl")
include("Physics/FreespaceChannels.jl")
include("Physics/LossCalculation.jl")
include("Inputs/GroundStations/GeographicData.jl")
include("Inputs/GroundStations/GroundStations.jl")
include("Inputs/Satellites/SatelliteCatalog.jl")
include("Inputs/Satellites/Satellites.jl")
include("Network/Network.jl")
include("Network/Simulator.jl")

end
