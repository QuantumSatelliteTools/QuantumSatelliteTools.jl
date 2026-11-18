"""
    QuantumSatelliteTools

Satellite quantum-link tools organized into public submodules for geometry,
station and satellite generation, channels, losses, and simulation. Import the
needed functions from those namespaces. Plotting is enabled separately by loading
PyPlot; geographic datasets are loaded only when needed.
"""
module QuantumSatelliteTools

export Constants, Types, Helpers
export AstronomyGeometry, FreespaceChannels
export GenerateGroundStations, GenerateSatellites
export LossCalculation, Simulator, VisualizeMap

include("GeographicData.jl")
include("Constants.jl")
include("Types/Types.jl")
include("Helpers.jl")
include("AstronomyGeometry.jl")
include("FreespaceChannels.jl")
include("GenerateGroundStations/GenerateGroundStations.jl")
include("GenerateSatellites.jl")
include("LossCalculation.jl")
include("Simulator.jl")
include("VisualizeMap.jl")

end
