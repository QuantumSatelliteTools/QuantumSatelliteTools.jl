# Coordinate representations and validation

"""
    InputGS

Two- or three-element real tuples and static vectors accepted as ground-station
coordinates `(latitude, longitude[, height])`, with angles [rad] and ellipsoidal
height [m]. Each function defines its default height.

See also [`GS`](@ref), [`Point3D`](@ref).
"""
const InputGS = Union{
    Tuple{<:Real,<:Real},Tuple{<:Real,<:Real,<:Real},SVector{2,<:Real},SVector{3,<:Real}
}

"""
    GS

Ground-station coordinates `(latitude, longitude[, height])` stored as a tuple
or static vector of `Float64`, with angles [rad] and ellipsoidal height [m].

See also [`InputGS`](@ref).
"""
const GS = Union{NTuple{2,Float64},NTuple{3,Float64},SVector{2,Float64},SVector{3,Float64}}

"""
    Point3D

Three-element real tuples and static vectors. The calling function specifies
the coordinate frame and units.
"""
const Point3D = Union{Tuple{<:Real,<:Real,<:Real},SVector{3,<:Real}}

# Convert components to Float64, preserving container form and units; no validation.
function _to_float64(coords::InputGS)
    return Float64.(coords)
end

function _to_float64(lat::Real, lon::Real)
    return (Float64(lat), Float64(lon))
end

function _to_float64(lat::Real, lon::Real, height::Real)
    return (Float64(lat), Float64(lon), Float64(height))
end

"""
    validate_coordinates(lat::Real, lon::Real)
    validate_coordinates(lat::Real, lon::Real, height::Real)
    validate_coordinates(coords::InputGS)

Require finite components, throwing `ArgumentError` otherwise. Return `nothing`
on success. Accept separate components or a two- or three-element tuple/static
vector; geographic angle ranges are not restricted.
"""
function validate_coordinates(lat::Real, lon::Real)
    if !isfinite(lat) || !isfinite(lon)
        throw(ArgumentError("Coordinates must be finite, got ($(lat), $(lon))."))
    end
end

function validate_coordinates(lat::Real, lon::Real, height::Real)
    if !isfinite(lat) || !isfinite(lon) || !isfinite(height)
        throw(ArgumentError("Coordinates must be finite, got ($(lat), $(lon), $(height))."))
    end
end

function validate_coordinates(coords::InputGS)
    return validate_coordinates(coords...)
end

# Coordinate transformations

"""
    geodetic_to_ecef(gs::InputGS; ellipsoid=WGS84_ELLIPSOID)
    geodetic_to_ecef(gs::AbstractVector{<:Real}; ellipsoid=WGS84_ELLIPSOID)
    geodetic_to_ecef(latitude::Real, longitude::Real, height::Real; ellipsoid=WGS84_ELLIPSOID)

Convert `(latitude, longitude[, height])` to an ECEF position vector [m] using
`ellipsoid` (default: WGS84). Angles use [rad] and ellipsoidal height uses [m],
defaulting to zero when omitted. Alternatively, supply three components.

Finite angles are used directly without normalization modulo `2π`.
Throw `ArgumentError` for nonfinite coordinates or vectors of length other than
two or three.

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
    return geodetic_to_ecef(gs[1], gs[2], gs_height; ellipsoid=ellipsoid)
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

Convert an ECEF position [m] to `(latitude, longitude, height)`, with angles [rad]
and ellipsoidal height [m], using `ellipsoid` (default: WGS84). Accept separate
components or a three-element tuple/vector.

Throw `ArgumentError` for nonfinite coordinates or vectors of length other than
three.

See also [`geodetic_to_ecef`](@ref).
"""
function ecef_to_geodetic(
    x::Real, y::Real, z::Real; ellipsoid::Ellipsoid{T}=WGS84_ELLIPSOID
) where {T<:Real}
    validate_coordinates(x, y, z)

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
    eci_to_ecef(point_eci::Point3D; time)
    eci_to_ecef(x::Real, y::Real, z::Real; time)

Transform a TEME position [m] to a PEF position vector [m]. Accept an orbit state,
three-element tuple/static vector, or separate components.
The required `time` is a Julian date [days] or `DateTime`.

Supplied states and coordinates are only transformed. PEF omits the polar-motion
correction to ITRF.
Throw `ArgumentError` for nonfinite position coordinates or evaluation epochs.

See also [`eci_to_geodetic`](@ref), [`eci_to_ecef!`](@ref).
"""
function eci_to_ecef(sat_sv::OrbitStateVector; time::Time)
    validate_coordinates(sat_sv.r)
    time = _to_JD(time)

    return sv_eci_to_ecef(sat_sv, TEME(), PEF(), time).r
end

"""
    eci_to_ecef!(sat::OrbitPropagatorSgp4; time)

Advance `sat` to the required Julian date [days] or `DateTime` and return its
TEME-to-PEF position vector [m], mutating the propagator. PEF omits polar motion.
Throw `ArgumentError` for nonfinite evaluation epochs or propagated coordinates.

See also [`eci_to_ecef`](@ref).
"""
function eci_to_ecef!(sat::OrbitPropagatorSgp4; time::Time)
    time = _to_JD(time)
    return eci_to_ecef(_propagate_to!(sat, time); time=time)
end

function eci_to_ecef(point_eci::Point3D; time::Time)
    # Velocity is a placeholder; the transformed position depends only on position.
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
    eci_to_geodetic(point_eci::Point3D; time)
    eci_to_geodetic(x::Real, y::Real, z::Real; time)

Convert a TEME position [m] to WGS84 `(latitude, longitude, height)`, with angles
[rad] and ellipsoidal height [m], via [`eci_to_ecef`](@ref). Accept an orbit state,
three-element tuple/static vector, or separate components.
The required `time` is a Julian date [days] or `DateTime`.

Supplied states and coordinates are only transformed, using PEF without polar
motion as the intermediate frame.
Throw `ArgumentError` for nonfinite position coordinates or evaluation epochs.

See also [`ecef_to_geodetic`](@ref), [`eci_to_geodetic!`](@ref).
"""
function eci_to_geodetic(sat_sv::OrbitStateVector; time::Time)
    return ecef_to_geodetic(eci_to_ecef(sat_sv; time=time))
end

"""
    eci_to_geodetic!(sat::OrbitPropagatorSgp4; time)

Advance `sat` to the required Julian date [days] or `DateTime` and return WGS84
`(latitude, longitude, height)`, with angles [rad] and ellipsoidal height [m].
Mutate the propagator and transform through PEF without polar motion.
Throw `ArgumentError` for nonfinite evaluation epochs or propagated coordinates.

See also [`eci_to_geodetic`](@ref).
"""
function eci_to_geodetic!(sat::OrbitPropagatorSgp4; time::Time)
    return ecef_to_geodetic(eci_to_ecef!(sat; time=time))
end

function eci_to_geodetic(point_eci::Point3D; time::Time)
    return ecef_to_geodetic(eci_to_ecef(point_eci; time=time))
end

function eci_to_geodetic(x::Real, y::Real, z::Real; time::Time)
    return eci_to_geodetic((x, y, z); time=time)
end
