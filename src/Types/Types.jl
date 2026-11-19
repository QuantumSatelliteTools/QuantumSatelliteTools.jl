"""
    Types

Coordinate/time aliases, channel abstractions and environment enums, and network
nodes and links. These definitions retain a common public namespace while their
implementations are grouped by domain.
"""
module Types

export InputGS, GS, Point3D
export AbstractChannel
export Conditions, clear, fog, rain, snow
export LightCondition, umbra, penumbra, sunlight
export Propagator
export NodeTypes, satellite, ground_station
export NodeLabel, Node, Link
export is_satellite, is_ground_station
export Time

# Assemble the domain definitions in a shared namespace.
include("CoordinateTypes.jl")
include("ChannelTypes.jl")
include("NetworkTypes.jl")

end
