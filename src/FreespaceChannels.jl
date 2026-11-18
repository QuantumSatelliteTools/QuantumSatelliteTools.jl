"""
    FreespaceChannels

Free-space optical channel parameters and construction from propagated endpoint geometry.
"""
module FreespaceChannels

export FreespaceChannel

using SatelliteAnalysis: is_ground_facility_visible
using SatelliteToolboxPropagators: OrbitPropagatorSgp4
using SatelliteToolboxTransformations: ecef_to_ned

using ..Helpers: norm
using ..Types: AbstractChannel, GS, Time, LightCondition, umbra, Conditions, clear
using ..AstronomyGeometry: light_at_point
using ..AstronomyGeometry:
    geodetic_to_ecef, eci_to_ecef, _propagate_to, _satellite_pair_geometry, _to_JD

"""
    FreespaceChannel(distance_m::Real, elevation_angle_rad::Real;
                     min_altitude_m=0, transmitter_diameter_m=0.6,
                     receiver_diameter_m=0.6, wavelength_nm=1550,
                     conditions=clear, light_condition=umbra)
    FreespaceChannel(sat::OrbitPropagatorSgp4, gs::GS;
                     transmitter_diameter_m=0.6, receiver_diameter_m=0.6,
                     wavelength_nm=1550, time, conditions=clear,
                     min_angle=deg2rad(20))
    FreespaceChannel(sat1::OrbitPropagatorSgp4, sat2::OrbitPropagatorSgp4;
                     transmitter_diameter_m=0.6, receiver_diameter_m=0.6,
                     wavelength_nm=1550, time, conditions=clear)

Construct a free-space optical channel from explicit parameters or propagated
satellite geometry. Direct construction converts numeric fields to `Float64`
without range or finiteness validation.

# Arguments

- `sat`, `sat1`, `sat2`: SGP4 propagators, mutated by geometry-based construction.
- `gs`: `Float64` ground-station tuple or static vector
  `(latitude, longitude[, height])`, with angles [rad] and ellipsoidal height [m].
  Omitted height defaults to zero.

# Keywords

- `transmitter_diameter_m::Real`, `receiver_diameter_m::Real`: Telescope diameters
  [m], each defaulting to `0.6`.
- `wavelength_nm::Real`: Wavelength [nm], defaulting to `1550`.
- `conditions::Conditions`: Stored atmospheric condition, defaulting to `clear`.
- `time::Time`: Required evaluation epoch for geometry-based construction,
  as a Julian date [days] or `DateTime`.
- `min_angle::Real`: Minimum ground-link elevation [rad], defaulting to `deg2rad(20)`.
  Applies only to satellite-ground construction.
- `min_altitude_m::Real`: Altitude parameter [m], defaulting to zero for direct
  construction. Geometry-based forms calculate it internally.
- `light_condition::LightCondition`: Stored illumination for direct construction,
  defaulting to `umbra`. Geometry-based forms compute it from the Sun position.

# Fields

- `distance_m::Float64`: Endpoint separation [m].
- `elevation_angle_rad::Float64`: Ground-link elevation [rad]; zero for satellite pairs.
- `min_altitude_m::Float64`: Atmospheric-path height parameter [m]; see notes below.
- `transmitter_diameter_m::Float64`, `receiver_diameter_m::Float64`: Diameters [m].
- `wavelength_nm::Float64`: Wavelength [nm].
- `conditions::Conditions`, `light_condition::LightCondition`: Stored environment.

# Returns

A `FreespaceChannel`, or `nothing` when a ground-link visibility constraint fails
or the segment between two satellites intersects or touches Earth. Intersections
beyond the satellite endpoints do not obstruct a channel.
The satellite-pair obstruction check uses no clearance margin or numerical tolerance;
classification extremely close to tangency is subject to floating-point rounding.

# Notes

Positions are propagated to `time` and transformed from TEME to PEF for geometry.
Satellite-pair illumination is the darker endpoint condition. The pair constructor
currently stores the smaller geocentric endpoint radius in `min_altitude_m`.
Ground-link construction stores station height when the satellite is above the
local horizon, and satellite geocentric radius otherwise; these radius values
are not converted to altitude above the ellipsoid.
"""
struct FreespaceChannel <: AbstractChannel
    distance_m::Float64
    elevation_angle_rad::Float64
    min_altitude_m::Float64
    transmitter_diameter_m::Float64
    receiver_diameter_m::Float64
    wavelength_nm::Float64
    conditions::Conditions
    light_condition::LightCondition

    function FreespaceChannel(
        distance_m::Real,
        elevation_angle_rad::Real;
        min_altitude_m::Real=0,
        transmitter_diameter_m::Real=0.6,
        receiver_diameter_m::Real=0.6,
        wavelength_nm::Real=1550,
        conditions::Conditions=clear,
        light_condition::LightCondition=umbra,
    )
        return new(
            Float64(distance_m),
            Float64(elevation_angle_rad),
            Float64(min_altitude_m),
            Float64(transmitter_diameter_m),
            Float64(receiver_diameter_m),
            Float64(wavelength_nm),
            conditions,
            light_condition,
        )
    end
end

function FreespaceChannel(
    sat::OrbitPropagatorSgp4,
    gs::GS;
    transmitter_diameter_m::Real=0.6,
    receiver_diameter_m::Real=0.6,
    wavelength_nm::Real=1550,
    time::Time,
    conditions::Conditions=clear,
    min_angle::Real=deg2rad(20),
)
    gs_height = length(gs) > 2 ? gs[3] : 0

    time = _to_JD(time)
    sat_sv = _propagate_to(sat, time)
    sat_pos = eci_to_ecef(sat_sv; time=time)

    if !is_ground_facility_visible(sat_pos, gs[1], gs[2], gs_height, min_angle)
        return nothing
    end

    n, e, d = ecef_to_ned(sat_pos, gs[1], gs[2], gs_height; translate=true)
    elevation_angle_rad = atan(-d / √(n^2 + e^2))

    min_altitude_m = d < 0 ? gs_height : norm(sat_pos)
    distance_m = norm(geodetic_to_ecef(gs) .- sat_pos)

    light_condition = light_at_point(sat_sv.r, time)

    return FreespaceChannel(
        distance_m,
        elevation_angle_rad;
        min_altitude_m,
        transmitter_diameter_m,
        receiver_diameter_m,
        wavelength_nm,
        conditions,
        light_condition,
    )
end

function FreespaceChannel(
    sat1::OrbitPropagatorSgp4,
    sat2::OrbitPropagatorSgp4;
    transmitter_diameter_m::Real=0.6,
    receiver_diameter_m::Real=0.6,
    wavelength_nm::Real=1550,
    time::Time,
    conditions::Conditions=clear,
)
    geometry = _satellite_pair_geometry(sat1, sat2; time=time)

    if isnothing(geometry)
        return nothing
    end

    min_altitude_m = min(norm(geometry.position1), norm(geometry.position2))
    distance_m = geometry.distance
    light_condition = min(
        light_at_point(geometry.state1.r, geometry.time),
        light_at_point(geometry.state2.r, geometry.time),
    )

    return FreespaceChannel(
        distance_m,
        0;
        min_altitude_m,
        transmitter_diameter_m,
        receiver_diameter_m,
        wavelength_nm,
        conditions,
        light_condition,
    )
end

end
