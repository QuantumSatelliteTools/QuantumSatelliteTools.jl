"""
    FreespaceChannels

Free-space optical channel parameters and construction from propagated endpoint geometry.
"""
module FreespaceChannels

export AbstractChannel, FreespaceChannel
export Conditions, clear, fog, rain, snow

using LinearAlgebra: norm
using SatelliteAnalysis: is_ground_facility_visible
using SatelliteToolboxPropagators: OrbitPropagatorSgp4
using SatelliteToolboxTransformations: ecef_to_geodetic, ecef_to_ned, geodetic_to_ecef

using ..AstronomyGeometry:
    GS,
    InputGS,
    Time,
    LightCondition,
    umbra,
    eci_to_ecef,
    light_at_point,
    _to_JD,
    _propagate_to!,
    _satellite_pair_geometry!

"""
    AbstractChannel

Abstract supertype for communication-channel models stored in network links.
"""
abstract type AbstractChannel end

"""
    Conditions

Atmospheric conditions: `clear = 0`, `fog = 1`, `rain = 2`, and `snow = 3`.
Storing a condition does not apply a weather-dependent loss model.
"""
@enum Conditions begin
    clear
    fog
    rain
    snow
end

"""
    FreespaceChannel(distance_m::Real, elevation_angle_rad::Real;
                     min_altitude_m=0, transmitter_diameter_m=0.6,
                     receiver_diameter_m=0.6, wavelength_nm=1550,
                     conditions=clear, light_condition=umbra)
    FreespaceChannel(sat::OrbitPropagatorSgp4, gs::Union{GS,InputGS};
                     transmitter_diameter_m=0.6, receiver_diameter_m=0.6,
                     wavelength_nm=1550, time, conditions=clear,
                     min_angle=deg2rad(20))
    FreespaceChannel(gs::Union{GS,InputGS}, sat::OrbitPropagatorSgp4; kwargs...)
    FreespaceChannel(sat1::OrbitPropagatorSgp4, sat2::OrbitPropagatorSgp4;
                     transmitter_diameter_m=0.6, receiver_diameter_m=0.6,
                     wavelength_nm=1550, time, conditions=clear)

Construct a channel from distance [m] and elevation [rad], or from propagated
satellite geometry at finite `time` (Julian date [days] or `DateTime`). A station
is a [`GS`](@ref) or an [`InputGS`](@ref) `(latitude, longitude[, height])`, with
angles [rad] and ellipsoidal height [m], defaulting to zero.

Geometry-based forms mutate supplied propagators. Return `nothing` when visibility
or Earth obstruction prevents a link. The first endpoint transmits; the second
receives. Optical keywords keep those roles when endpoints are reversed.

# Keywords

- `transmitter_diameter_m`, `receiver_diameter_m`: Positive telescope diameters [m].
- `wavelength_nm`: Positive wavelength [nm].
- `conditions`: Stored weather condition; does not itself apply attenuation.
- `min_angle`: Finite ground-link elevation cutoff [rad], defaulting to `deg2rad(20)`.
- `min_altitude_m`: Direct-construction height [m]; geometry uses the lower endpoint
  height, not the minimum along the segment.
- `light_condition`: Direct-construction illumination; geometry computes it,
  using the darker endpoint for satellite pairs.

Numeric fields are `Float64`. Throw `ArgumentError` for negative/nonfinite distance,
nonfinite elevation/height, or nonpositive/nonfinite optical values after conversion.
Nonfinite station coordinates, `min_angle`, and epochs fail before propagation.

Satellite obstruction includes tangency between endpoints, without a clearance
margin or tolerance. Atmospheric calculations do not trace curved-Earth limb paths.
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
        distance_m = Float64(distance_m)
        elevation_angle_rad = Float64(elevation_angle_rad)
        min_altitude_m = Float64(min_altitude_m)
        transmitter_diameter_m = Float64(transmitter_diameter_m)
        receiver_diameter_m = Float64(receiver_diameter_m)
        wavelength_nm = Float64(wavelength_nm)

        if !isfinite(distance_m) || distance_m < 0
            throw(
                ArgumentError("distance_m must be finite and nonnegative, got $distance_m")
            )
        end
        for (name, value) in (
            ("elevation_angle_rad", elevation_angle_rad), ("min_altitude_m", min_altitude_m)
        )
            if !isfinite(value)
                throw(ArgumentError("$name must be finite, got $value"))
            end
        end
        for (name, value) in (
            ("transmitter_diameter_m", transmitter_diameter_m),
            ("receiver_diameter_m", receiver_diameter_m),
            ("wavelength_nm", wavelength_nm),
        )
            if !isfinite(value) || value <= 0
                throw(ArgumentError("$name must be positive and finite, got $value"))
            end
        end

        return new(
            distance_m,
            elevation_angle_rad,
            min_altitude_m,
            transmitter_diameter_m,
            receiver_diameter_m,
            wavelength_nm,
            conditions,
            light_condition,
        )
    end
end

function FreespaceChannel(
    sat::OrbitPropagatorSgp4,
    gs::Union{GS,InputGS};
    transmitter_diameter_m::Real=0.6,
    receiver_diameter_m::Real=0.6,
    wavelength_nm::Real=1550,
    time::Time,
    conditions::Conditions=clear,
    min_angle::Real=deg2rad(20),
)
    gs = GS(gs)
    if !isfinite(min_angle)
        throw(ArgumentError("min_angle must be finite, got $min_angle"))
    end

    time = _to_JD(time)
    sat_sv = _propagate_to!(sat, time)
    sat_pos = eci_to_ecef(sat_sv; time=time)

    if !is_ground_facility_visible(
        sat_pos, gs.latitude_rad, gs.longitude_rad, gs.height_m, min_angle
    )
        return nothing
    end

    # NED points downward, so elevation uses the negative down component.
    n, e, d = ecef_to_ned(
        sat_pos, gs.latitude_rad, gs.longitude_rad, gs.height_m; translate=true
    )
    elevation_angle_rad = atan(-d, √(n^2 + e^2))

    min_altitude_m = min(gs.height_m, ecef_to_geodetic(sat_pos)[3])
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
    gs::Union{GS,InputGS},
    sat::OrbitPropagatorSgp4;
    transmitter_diameter_m::Real=0.6,
    receiver_diameter_m::Real=0.6,
    wavelength_nm::Real=1550,
    time::Time,
    conditions::Conditions=clear,
    min_angle::Real=deg2rad(20),
)
    return FreespaceChannel(
        sat,
        gs;
        transmitter_diameter_m,
        receiver_diameter_m,
        wavelength_nm,
        time,
        conditions,
        min_angle,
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
    geometry = _satellite_pair_geometry!(sat1, sat2; time=time)

    if isnothing(geometry)
        return nothing
    end

    min_altitude_m = min(
        ecef_to_geodetic(geometry.position1)[3], ecef_to_geodetic(geometry.position2)[3]
    )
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
