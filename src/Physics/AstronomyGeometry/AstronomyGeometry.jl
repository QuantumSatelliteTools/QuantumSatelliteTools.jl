"""
    AstronomyGeometry

Coordinate transformations, Earth intersections, satellite separation, and solar
illumination.
"""
module AstronomyGeometry

export InputGS, GS, Point3D
export SEMIMAJOR_RADIUS, SEMIMINOR_RADIUS, SECONDS_PER_DAY, AU_M
export LightCondition, umbra, penumbra, sunlight
export validate_coordinates
export ellipsoid_line_intersection
export eci_to_ecef, eci_to_geodetic
export eci_to_ecef!, eci_to_geodetic!
export gs_gs_distance, sat_sat_distance, sat_sat_distance!
export sun_position, light_at_point

# Public but not exported: these names would clash with `Dates.Time` and with the
# SatelliteToolbox functions of the same names. Import them explicitly or qualify them.
public Time, geodetic_to_ecef, ecef_to_geodetic

using Dates: DateTime, datetime2julian
using LinearAlgebra: norm

using StaticArrays: SVector
using SatelliteAnalysis: lighting_condition
using SatelliteToolboxBase: JD_J2000, WGS84_ELLIPSOID, Ellipsoid, OrbitStateVector
using SatelliteToolboxPropagators: Propagators, OrbitPropagatorSgp4
using SatelliteToolboxTle: TLE
using SatelliteToolboxTransformations:
    SatelliteToolboxTransformations, PEF, TEME, sv_eci_to_ecef

"""
    SEMIMAJOR_RADIUS

Adopted Earth equatorial semiaxis [m], used by the geometric models.
"""
const SEMIMAJOR_RADIUS = 6378137.0

"""
    SEMIMINOR_RADIUS

Adopted Earth polar semiaxis [m], used by the geometric models.
"""
const SEMIMINOR_RADIUS = 6356752.3142

include("Timing.jl")
include("Coordinates.jl")
include("EarthInteractions.jl")
include("Distances.jl")
include("Illumination.jl")

end
