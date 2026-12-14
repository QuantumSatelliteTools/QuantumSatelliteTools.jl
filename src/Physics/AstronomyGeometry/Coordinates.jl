# Coordinate representations and validation

"""
    GS(latitude_rad::Real, longitude_rad::Real, height_m::Real=0)
    GS(coordinates::InputGS)

Ground-station position in geodetic coordinates, stored as `Float64`: latitude and
longitude [rad] and ellipsoidal height [m], which defaults to zero.

Accept separate components, or `(latitude, longitude[, height])` as a two- or
three-element real tuple or static vector; `GS(gs::GS)` returns `gs`. Angles are
kept as given, without range checks or normalization modulo `2π`. Throw
`ArgumentError` for components that are nonfinite after conversion to `Float64`.

# Fields

- `latitude_rad::Float64`: Geodetic latitude [rad].
- `longitude_rad::Float64`: Longitude [rad].
- `height_m::Float64`: Height above the ellipsoid [m].

See also [`InputGS`](@ref), [`geodetic_to_ecef`](@ref).
"""
struct GS
    latitude_rad::Float64
    longitude_rad::Float64
    height_m::Float64

    function GS(latitude_rad::Real, longitude_rad::Real, height_m::Real=0)
        gs = new(latitude_rad, longitude_rad, height_m)
        # Check the stored values, so that overflow during conversion is caught too.
        validate_coordinates(gs.latitude_rad, gs.longitude_rad, gs.height_m)
        return gs
    end
end

"""
    InputGS

Two- or three-element real tuples and static vectors accepted in place of a
[`GS`](@ref) as ground-station coordinates `(latitude, longitude[, height])`, with
angles [rad] and ellipsoidal height [m]. `GS(coordinates)` converts them; an
omitted height becomes zero.

See also [`Point3D`](@ref).
"""
const InputGS = Union{
    Tuple{<:Real,<:Real},Tuple{<:Real,<:Real,<:Real},SVector{2,<:Real},SVector{3,<:Real}
}

function GS(coordinates::InputGS)
    return GS(coordinates...)
end

function GS(gs::GS)
    return gs
end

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
    geodetic_to_ecef(gs::GS; ellipsoid=WGS84_ELLIPSOID)

Convert a ground station to an ECEF position vector [m] on `ellipsoid` (default:
WGS84). Angles are used directly, without normalization modulo `2π`.

This is a method of `SatelliteToolboxTransformations.geodetic_to_ecef`. This module
re-exports that function and `ecef_to_geodetic`, so both names also resolve when
SatelliteToolbox is loaded. SatelliteToolbox's own methods take three numbers or a
three-element vector and do not check for nonfinite values; build a `GS` to have
station coordinates checked.

See also [`GS`](@ref), [`eci_to_geodetic`](@ref).
"""
function SatelliteToolboxTransformations.geodetic_to_ecef(
    gs::GS; ellipsoid::Ellipsoid=WGS84_ELLIPSOID
)
    return geodetic_to_ecef(gs.latitude_rad, gs.longitude_rad, gs.height_m; ellipsoid)
end

"""
    _ecef_to_gs(point_ecef::InputGS)

Return the `GS` at a WGS84 ECEF position [m], supplied as three real components in
a tuple or static vector. Throw `ArgumentError` for nonfinite coordinates or a
number of components other than three, and `DomainError` at the ECEF origin.
"""
function _ecef_to_gs(point_ecef::InputGS)
    if length(point_ecef) != 3
        throw(ArgumentError("Expected three ECEF coordinates, got $(length(point_ecef))."))
    end
    validate_coordinates(point_ecef)

    return GS(ecef_to_geodetic(SVector{3}(point_ecef)))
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

See also `ecef_to_geodetic`, [`eci_to_geodetic!`](@ref).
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
