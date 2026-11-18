"""
    AstronomyGeometry

Coordinate transformations, Earth-intersection geometry, satellite separation, and solar
illumination.
"""
module AstronomyGeometry

export ellipsoid_line_intersection
export geodetic_to_ecef, ecef_to_geodetic, eci_to_ecef, eci_to_geodetic
export gs_gs_distance, sat_sat_distance
export sun_position, light_at_point

using Dates: DateTime, datetime2julian

using SatelliteAnalysis: lighting_condition
using SatelliteToolboxBase: JD_J2000, WGS84_ELLIPSOID, Ellipsoid, OrbitStateVector
using SatelliteToolboxPropagators: Propagators, OrbitPropagatorSgp4
using SatelliteToolboxTle: TLE
using SatelliteToolboxTransformations:
    SatelliteToolboxTransformations, PEF, TEME, sv_eci_to_ecef

using ..Constants: SEMIMAJOR_RADIUS, SEMIMINOR_RADIUS
using ..Helpers: norm, _to_float64, validate_coordinates, _JD_to_seconds
using ..Types: Point3D, InputGS, Time, sunlight, penumbra, umbra

"""
    _to_JD(time::Time)

Convert a `DateTime` to a Julian date [days]. Numeric values are returned
unchanged and are not forced to `Float64`.
"""
function _to_JD(time::Time)
    return typeof(time) == DateTime ? datetime2julian(time) : time
end

# Propagate to an absolute Julian date, keeping state-vector construction in one place.
function _propagate_to(sat::OrbitPropagatorSgp4, time::Real)
    elapsed_s = _JD_to_seconds(time - sat.sgp4d.epoch)
    return Propagators.propagate!(sat, elapsed_s, OrbitStateVector)
end

"""
    geodetic_to_ecef(gs::InputGS; ellipsoid=WGS84_ELLIPSOID)
    geodetic_to_ecef(gs::AbstractVector{<:Real}; ellipsoid=WGS84_ELLIPSOID)
    geodetic_to_ecef(latitude::Real, longitude::Real, height::Real; ellipsoid=WGS84_ELLIPSOID)

Convert geodetic ground station coordinates `gs` to Earth-centered, Earth-fixed
(ECEF) Cartesian coordinates using `ellipsoid`.

Finite latitude and longitude values outside conventional ranges are accepted.
Angles are used directly in trigonometric calculations without explicit normalization
modulo `2π`.

# Arguments

- `gs`: Tuple or vector `(latitude, longitude[, height])`, with angles [rad]
  and ellipsoidal height [m]. Omitted height defaults to zero.
  Alternatively, supply all three components as separate arguments.

# Keywords

- `ellipsoid::Ellipsoid`: Reference ellipsoid. Defaults to `WGS84_ELLIPSOID`.

# Returns

A three-element vector `(x, y, z)` [m].

# Throws

- `ArgumentError` if any input coordinate is not finite, or a vector does not
  contain two or three coordinates.

See also [`ecef_to_geodetic`](@ref).
"""
function geodetic_to_ecef(
    gs::Union{InputGS,AbstractVector{<:Real}}; ellipsoid::Ellipsoid{T}=WGS84_ELLIPSOID
) where {T<:Real}
    if !(length(gs) in (2, 3))
        throw(
            ArgumentError("Expected two or three geodetic coordinates, got $(length(gs)).")
        )
    end

    gs_height = length(gs) > 2 ? gs[3] : 0
    validate_coordinates(gs[1], gs[2], gs_height)

    return SatelliteToolboxTransformations.geodetic_to_ecef(
        gs[1], gs[2], gs_height; ellipsoid=ellipsoid
    )
end

function geodetic_to_ecef(
    latitude::Real, longitude::Real, height::Real; ellipsoid::Ellipsoid{T}=WGS84_ELLIPSOID
) where {T<:Real}
    validate_coordinates(latitude, longitude, height)

    return SatelliteToolboxTransformations.geodetic_to_ecef(
        latitude, longitude, height; ellipsoid=ellipsoid
    )
end

"""
    ecef_to_geodetic(x::Real, y::Real, z::Real; ellipsoid=WGS84_ELLIPSOID)
    ecef_to_geodetic(point_ecef::Point3D; ellipsoid=WGS84_ELLIPSOID)
    ecef_to_geodetic(point_ecef::AbstractVector{<:Real}; ellipsoid=WGS84_ELLIPSOID)

Convert Earth-centered, Earth-fixed (ECEF) Cartesian coordinates [m] to geodetic
coordinates using `ellipsoid`. Supply separate components or a three-element tuple
or vector `point_ecef`.

# Keywords

- `ellipsoid::Ellipsoid`: Reference ellipsoid. Defaults to `WGS84_ELLIPSOID`.

# Returns

A tuple `(latitude, longitude, height)`, with angles [rad] and ellipsoidal height [m].

# Throws

- `ArgumentError` if any input coordinate is not finite, or a vector does not
  contain exactly three coordinates.

See also [`geodetic_to_ecef`](@ref).
"""
function ecef_to_geodetic(
    x::Real, y::Real, z::Real; ellipsoid::Ellipsoid{T}=WGS84_ELLIPSOID
) where {T<:Real}
    validate_coordinates((x, y, z))

    return SatelliteToolboxTransformations.ecef_to_geodetic([x, y, z]; ellipsoid=ellipsoid)
end

function ecef_to_geodetic(
    point_ecef::Union{Point3D,AbstractVector{<:Real}};
    ellipsoid::Ellipsoid{T}=WGS84_ELLIPSOID,
) where {T<:Real}
    if length(point_ecef) != 3
        throw(ArgumentError("Expected three ECEF coordinates, got $(length(point_ecef))."))
    end
    validate_coordinates(point_ecef[1], point_ecef[2], point_ecef[3])

    coordinates = point_ecef isa AbstractVector ? point_ecef : collect(point_ecef)
    return SatelliteToolboxTransformations.ecef_to_geodetic(
        coordinates; ellipsoid=ellipsoid
    )
end

"""
    eci_to_ecef(sat_sv::OrbitStateVector; time)
    eci_to_ecef(sat::OrbitPropagatorSgp4; time)
    eci_to_ecef(point_eci::Point3D; time)
    eci_to_ecef(x::Real, y::Real, z::Real; time)

Transform Earth-centered inertial (ECI) Cartesian coordinates [m] from the True
Equator, Mean Equinox (TEME) frame to the Pseudo-Earth-Fixed (PEF) frame.
Supply an orbit state vector, an SGP4 propagator, a three-element tuple or static
vector, or separate components.

# Keywords

- `time::Time`: Required transformation epoch as a Julian date [days] or `DateTime`.

# Returns

A three-element position vector `(x, y, z)` [m] in PEF.

# Notes

A propagator is advanced to `time` and mutated. For supplied state vectors or raw
coordinates, `time` sets only the frame transformation epoch. PEF omits the polar
motion correction used for an Earth-fixed ITRF frame.

# Throws

- `ArgumentError` if any input position coordinate is not finite.

See also [`eci_to_geodetic`](@ref).
"""
function eci_to_ecef(sat_sv::OrbitStateVector; time::Time)
    validate_coordinates(sat_sv.r)

    time = _to_JD(time)

    return sv_eci_to_ecef(sat_sv, TEME(), PEF(), time).r
end

function eci_to_ecef(sat::OrbitPropagatorSgp4; time::Time)
    time = _to_JD(time)
    return eci_to_ecef(_propagate_to(sat, time); time=time)
end

function eci_to_ecef(point_eci::Point3D; time::Time)
    return eci_to_ecef(
        OrbitStateVector(
            _to_JD(time), [point_eci[1], point_eci[2], point_eci[3]], [0, 0, 0]
        );
        time=time,
    )
end

function eci_to_ecef(x::Real, y::Real, z::Real; time::Time)
    return eci_to_ecef((x, y, z); time=time)
end

"""
    eci_to_geodetic(sat_sv::OrbitStateVector; time)
    eci_to_geodetic(sat::OrbitPropagatorSgp4; time)
    eci_to_geodetic(point_eci::Point3D; time)
    eci_to_geodetic(x::Real, y::Real, z::Real; time)

Convert Earth-centered inertial (ECI) Cartesian coordinates [m] in the TEME frame
to geodetic coordinates on the WGS84 ellipsoid via [`eci_to_ecef`](@ref).
Supply an orbit state vector, an SGP4 propagator, a three-element tuple or static
vector, or separate components.

# Keywords

- `time::Time`: Required transformation epoch as a Julian date [days] or `DateTime`.

# Returns

A tuple `(latitude, longitude, height)`, with angles [rad] and ellipsoidal height [m].

# Notes

A propagator is advanced to `time` and mutated. For supplied state vectors or raw
coordinates, `time` sets only the frame transformation epoch. The intermediate
Earth-fixed coordinates are in PEF, without polar motion.

# Throws

- `ArgumentError` if any input position coordinate is not finite.

See also [`ecef_to_geodetic`](@ref).
"""
function eci_to_geodetic(sat_sv::OrbitStateVector; time::Time)
    return ecef_to_geodetic(eci_to_ecef(sat_sv; time=time))
end

function eci_to_geodetic(sat::OrbitPropagatorSgp4; time::Time)
    return ecef_to_geodetic(eci_to_ecef(sat; time=time))
end

function eci_to_geodetic(point_eci::Point3D; time::Time)
    return eci_to_geodetic(
        OrbitStateVector(
            _to_JD(time), [point_eci[1], point_eci[2], point_eci[3]], [0, 0, 0]
        );
        time=time,
    )
end

function eci_to_geodetic(x::Real, y::Real, z::Real; time::Time)
    return eci_to_geodetic((x, y, z); time=time)
end

"""
    ellipsoid_line_intersection(major::Real, minor::Real,
                                point1::Point3D, point2::Point3D; only_between=false)

Find the intersections of the line through `point1` and `point2` with an ellipsoid
centered at the origin, with equatorial radius `major` and polar radius `minor`.

# Arguments

- `major`, `minor`: Positive ellipsoid semiaxes [m].
- `point1`, `point2`: Distinct Cartesian points [m], each a three-element tuple or
  static vector. Use the same reference frame, with the polar axis along `z`.

# Keywords

- `only_between::Bool`: If `true`, retain only intersections strictly between the
  two points, excluding endpoints according to `isapprox`. Defaults to `false`,
  which considers the entire infinite line.

# Returns

A vector of zero, one, or two coordinate tuples [m] in the input frame, ordered
along the line from `point1` toward `point2`. Tangency yields one intersection.

# Throws

- `ArgumentError` if any semiaxis or input coordinate is not finite.
"""
function ellipsoid_line_intersection(
    major::Real, minor::Real, point1::Point3D, point2::Point3D; only_between::Bool=false
)
    if !isfinite(major) || !isfinite(minor)
        throw(ArgumentError("Ellipsoid axes must be finite, got $(major), $(minor)."))
    end

    validate_coordinates(point1)
    validate_coordinates(point2)

    x₁, y₁, z₁ = point1
    x₂, y₂, z₂ = point2

    # Substitute p(t) = point1 + t(point2 - point1) into the ellipsoid equation.
    c = (x₁ / major)^2 + (y₁ / major)^2 + (z₁ / minor)^2 - 1
    b =
        2 * x₁ * (x₂ - x₁) / major^2 +
            2 * y₁ * (y₂ - y₁) / major^2 +
            2 * z₁ * (z₂ - z₁) / minor^2
    a = ((x₂ - x₁) / major)^2 + ((y₂ - y₁) / major)^2 + ((z₂ - z₁) / minor)^2

    Δ = b^2 - 4 * a * c

    if Δ < 0
        return []
    end

    t₁ = (-b - √Δ) / 2a
    t₂ = (-b + √Δ) / 2a

    t_values = isapprox(t₁, t₂) ? [t₁] : sort([t₁, t₂])

    out = []
    for t in t_values
        point = (x₁ + t * (x₂ - x₁), y₁ + t * (y₂ - y₁), z₁ + t * (z₂ - z₁))

        on_segment = isapprox(
            norm(point1 .- point) + norm(point .- point2), norm(point1 .- point2)
        )
        at_start = isapprox(norm(point1 .- point), 0)
        at_end = isapprox(norm(point .- point2), 0)
        between = on_segment && !at_start && !at_end

        if !only_between || between
            push!(out, point)
        end
    end

    return out
end

"""
    gs_gs_distance(gs1::InputGS, gs2::InputGS)
    gs_gs_distance(::Val{:lat_lon}, gs1::InputGS, gs2::InputGS)
    gs_gs_distance(::Val{:ECEF}, gs1::InputGS, gs2::InputGS)

Compute the distance [m] between two ground stations.

# Arguments

- `gs1`, `gs2`: Geodetic tuples or static vectors `(latitude, longitude[, height])`,
  with angles [rad] and ellipsoidal height [m]. Omitted heights default to zero.
  With `Val(:ECEF)`, supply three Cartesian components `(x, y, z)` [m] instead.
  `Val(:lat_lon)` is equivalent to the default geodetic form.

# Returns

The Euclidean distance [m] if the connecting segment has no interior Earth
intersection and the stations are not both on the surface. Otherwise, return the
spherical great-circle distance using radius `(SEMIMAJOR_RADIUS + SEMIMINOR_RADIUS) / 2`.
Heights within 5 m of zero are treated as surface locations for this choice.

# Throws

- `ArgumentError` if any input coordinate is not finite.

See also [`geodetic_to_ecef`](@ref), [`ellipsoid_line_intersection`](@ref).
"""
function gs_gs_distance(gs1::InputGS, gs2::InputGS)
    pos1 = Tuple(geodetic_to_ecef(gs1))
    pos2 = Tuple(geodetic_to_ecef(gs2))

    intersection_points = ellipsoid_line_intersection(
        SEMIMAJOR_RADIUS, SEMIMINOR_RADIUS, pos1, pos2; only_between=true
    )

    both_on_surface =
        (length(gs1) == 2 || isapprox(gs1[3], 0; atol=5)) &&
            (length(gs2) == 2 || isapprox(gs2[3], 0; atol=5))

    if isempty(intersection_points) && !both_on_surface
        return norm(pos1 .- pos2)
    end

    # Haversine distance on a sphere with the mean of the two semiaxes.
    lat1, lon1 = gs1[1:2]
    lat2, lon2 = gs2[1:2]
    havθ = (1 - cos(lat2 - lat1) + cos(lat1) * cos(lat2) * (1 - cos(lon2 - lon1))) / 2
    θ = acos(1 - havθ * 2)

    return θ * (SEMIMAJOR_RADIUS + SEMIMINOR_RADIUS) / 2
end

function gs_gs_distance(::Val{:ECEF}, gs1::InputGS, gs2::InputGS)
    return gs_gs_distance(ecef_to_geodetic(gs1), ecef_to_geodetic(gs2))
end

function gs_gs_distance(::Val{:lat_lon}, gs1::InputGS, gs2::InputGS)
    return gs_gs_distance(gs1, gs2)
end

# The closest point on the scaled segment determines intersection with the unit sphere.
function _earth_obstructs_segment(point1::Point3D, point2::Point3D)
    validate_coordinates(point1)
    validate_coordinates(point2)

    axes = (SEMIMAJOR_RADIUS, SEMIMAJOR_RADIUS, SEMIMINOR_RADIUS)
    start = Tuple(point1) ./ axes
    direction = Tuple(point2) ./ axes .- start
    length_squared = sum(abs2, direction)
    fraction = if iszero(length_squared)
        zero(length_squared)
    else
        clamp(-sum(start .* direction) / length_squared, 0, 1)
    end

    return sum(abs2, start .+ fraction .* direction) <= 1
end

# Both distance queries and channels use the same epoch, frame, and obstruction test.
function _satellite_pair_geometry(
    sat1::OrbitPropagatorSgp4, sat2::OrbitPropagatorSgp4; time::Time
)
    time = _to_JD(time)
    state1 = _propagate_to(sat1, time)
    state2 = _propagate_to(sat2, time)
    position1 = eci_to_ecef(state1; time=time)
    position2 = eci_to_ecef(state2; time=time)

    if _earth_obstructs_segment(position1, position2)
        return nothing
    end

    distance = norm(position1 .- position2)
    return (; time, state1, state2, position1, position2, distance)
end

"""
    sat_sat_distance(sat_prop1::OrbitPropagatorSgp4,
                     sat_prop2::OrbitPropagatorSgp4; time)
    sat_sat_distance(sat_tle1::TLE, sat_tle2::TLE; time)

Propagate two satellites to `time` and compute their separation [m], subject to an
Earth intersection check. Supply two SGP4 propagators or two TLEs.

# Keywords

- `time::Time`: Required evaluation epoch as a Julian date [days] or `DateTime`.

# Returns

The Euclidean distance [m], or `nothing` if the segment connecting the satellite
positions intersects or touches the Earth ellipsoid defined by `SEMIMAJOR_RADIUS`
and `SEMIMINOR_RADIUS`. Coincident positions outside Earth have zero separation.

# Notes

Supplied propagators are mutated. Positions are transformed to PEF before the
obstruction check; Earth intersections beyond either satellite do not block the link.
The geometric check uses no clearance margin or numerical tolerance; classification
extremely close to tangency is subject to floating-point rounding.

See also [`ellipsoid_line_intersection`](@ref).
"""
function sat_sat_distance(
    sat_prop1::OrbitPropagatorSgp4, sat_prop2::OrbitPropagatorSgp4; time::Time
)
    geometry = _satellite_pair_geometry(sat_prop1, sat_prop2; time=time)
    return isnothing(geometry) ? nothing : geometry.distance
end

function sat_sat_distance(sat_tle1::TLE, sat_tle2::TLE; time::Time)
    return sat_sat_distance(
        Propagators.init(Val(:SGP4), sat_tle1),
        Propagators.init(Val(:SGP4), sat_tle2);
        time=time,
    )
end

"""
    sun_position(time::Real)
    sun_position(time::DateTime)

Estimate the geocentric position of the Sun in Earth-centered inertial (ECI)
coordinates using an analytical approximation to the solar longitude, obliquity,
and Earth-Sun distance.

# Arguments

- `time`: Evaluation epoch as a Julian date [days] or `DateTime`.

# Returns

A three-element position vector `(x, y, z)` [m].

See also [`light_at_point`](@ref).
"""
function sun_position(time::Real)
    days_since_j2000 = time - JD_J2000
    # https://astronomy.stackexchange.com/questions/28802/calculating-the-sun-s-position-in-eci

    # Mean longitude and anomaly, ecliptic longitude, and obliquity [rad].
    mean_longitude = (280.4606184 + ((36000.77005361 / 36525) * days_since_j2000)) * π / 180
    mean_anomaly = (357.5277233 + ((35999.05034 / 36525) * days_since_j2000)) * π / 180
    ecliptic_longitude =
        mean_longitude +
            ((1.914666471 * sin(mean_anomaly)) + (0.918994643 * sin(2 * mean_anomaly))) * π /
            180
    obliquity = (23.43929 - ((46.8093 / 3600) * (days_since_j2000 / 36525))) * π / 180

    # Sun direction in ECI coordinates.
    sun_direction = [
        cos(ecliptic_longitude),
        cos(obliquity) * sin(ecliptic_longitude),
        sin(obliquity) * sin(ecliptic_longitude),
    ]

    # Earth–Sun distance [AU], converted to meters.
    distance_au =
        1.000140612 - (0.016708617 * cos(mean_anomaly)) -
            (0.000139589 * cos(2 * mean_anomaly))
    distance_m = distance_au * 149597870700

    return distance_m .* sun_direction
end

function sun_position(time::DateTime)
    return sun_position(datetime2julian(time))
end

"""
    light_at_point(point_eci::Point3D, time::Union{Real,DateTime})

Determine the lighting condition at `point_eci`, accounting for Earth's shadow,
using `SatelliteAnalysis.lighting_condition` and [`sun_position`](@ref).

# Arguments

- `point_eci`: Three-element position tuple or static vector [m] in the same ECI
  frame as the position returned by `sun_position`.
- `time`: Evaluation epoch as a Julian date [days] or `DateTime`.

# Returns

A `LightCondition` value: `sunlight` for full illumination, `penumbra` for partial
shadow, or `umbra` for full shadow.

# Throws

- `ArgumentError` if any position coordinate is not finite after conversion to `Float64`.
"""
function light_at_point(point_eci::Point3D, time::Union{Real,DateTime})
    point_eci = _to_float64(point_eci)
    validate_coordinates(point_eci)

    sun_pos = sun_position(time)
    light_symbol = lighting_condition([point_eci[1], point_eci[2], point_eci[3]], sun_pos)

    if light_symbol == :sunlight
        return sunlight
    elseif light_symbol == :penumbra
        return penumbra
    elseif light_symbol == :umbra
        return umbra
    end
end

end
