"""
    gs_gs_distance(gs1, gs2)
    gs_gs_distance(::Val{:lat_lon}, gs1, gs2)
    gs_gs_distance(::Val{:ECEF}, point1::InputGS, point2::InputGS)

Return the distance [m] between two ground stations, each a [`GS`](@ref) or an
[`InputGS`](@ref) `(latitude, longitude[, height])` with angles [rad] and ellipsoidal
height [m], defaulting to zero. `Val(:lat_lon)` is equivalent to the default;
`Val(:ECEF)` accepts three Cartesian components [m] per station instead.

Use Euclidean distance when the connecting segment has no interior Earth
intersection and the stations are not both on the surface. Otherwise, use a
spherical great-circle distance with radius `(SEMIMAJOR_RADIUS + SEMIMINOR_RADIUS) / 2`.
Heights within 5 m of zero count as surface locations for this choice.
Convert coordinates to `Float64`; throw `ArgumentError` for nonfinite coordinates.
With `Val(:ECEF)`, throw `DomainError` at the ECEF origin, which has no geodetic
coordinates.

See also [`geodetic_to_ecef`](@ref), [`ellipsoid_line_intersection`](@ref).
"""
function gs_gs_distance(gs1::GS, gs2::GS)
    pos1 = Tuple(geodetic_to_ecef(gs1))
    pos2 = Tuple(geodetic_to_ecef(gs2))

    # Coincident stations have zero separation but do not define a line.
    if pos1 == pos2
        return norm(pos1 .- pos2)
    end

    intersection_points = ellipsoid_line_intersection(
        SEMIMAJOR_RADIUS, SEMIMINOR_RADIUS, pos1, pos2; only_between=true
    )

    # Surface stations use an arc even when endpoint intersections are excluded.
    both_on_surface = isapprox(gs1.height_m, 0; atol=5) && isapprox(gs2.height_m, 0; atol=5)

    if isempty(intersection_points) && !both_on_surface
        return norm(pos1 .- pos2)
    end

    # Invert haversine(angle) = (1 - cos(angle)) / 2, then scale by the mean semiaxis.
    lat1, lon1 = gs1.latitude_rad, gs1.longitude_rad
    lat2, lon2 = gs2.latitude_rad, gs2.longitude_rad
    haversine = (1 - cos(lat2 - lat1) + cos(lat1) * cos(lat2) * (1 - cos(lon2 - lon1))) / 2
    # Rounding can leave the cosine just outside [-1, 1] for antipodal stations.
    central_angle_rad = acos(clamp(1 - haversine * 2, -1, 1))

    return central_angle_rad * (SEMIMAJOR_RADIUS + SEMIMINOR_RADIUS) / 2
end

function gs_gs_distance(gs1::Union{GS,InputGS}, gs2::Union{GS,InputGS})
    return gs_gs_distance(GS(gs1), GS(gs2))
end

function gs_gs_distance(::Val{:ECEF}, point1::InputGS, point2::InputGS)
    return gs_gs_distance(_ecef_to_gs(point1), _ecef_to_gs(point2))
end

function gs_gs_distance(::Val{:lat_lon}, gs1::Union{GS,InputGS}, gs2::Union{GS,InputGS})
    return gs_gs_distance(gs1, gs2)
end

"""
    _satellite_pair_geometry!(sat1, sat2; time)

Propagate both satellites to `time` (Julian date [days] or `DateTime`), mutating them.
Return `nothing` when their connecting segment touches or intersects Earth;
otherwise return a named tuple with Julian `time`, TEME `state1`/`state2`, PEF
`position1`/`position2` [m], and `distance` [m].
"""
function _satellite_pair_geometry!(
    sat1::OrbitPropagatorSgp4, sat2::OrbitPropagatorSgp4; time::Time
)
    time = _to_JD(time)
    state1 = _propagate_to!(sat1, time)
    state2 = _propagate_to!(sat2, time)
    # Align positions with the Earth ellipsoid before testing obstruction.
    position1 = eci_to_ecef(state1; time=time)
    position2 = eci_to_ecef(state2; time=time)

    if _earth_obstructs_segment(position1, position2)
        return nothing
    end

    distance = norm(position1 .- position2)
    return (; time, state1, state2, position1, position2, distance)
end

"""
    sat_sat_distance!(sat_prop1::OrbitPropagatorSgp4,
                     sat_prop2::OrbitPropagatorSgp4; time)

Advance both propagators to finite `time` (Julian date [days] or `DateTime`) and
return separation [m]. Return `nothing` when the PEF connecting segment touches
or intersects Earth; intersections beyond endpoints do not obstruct it.
Coincident exterior points have zero separation.

Mutate both propagators. Throw `ArgumentError` for nonfinite epochs before
propagation. No clearance margin or numerical tolerance is applied; classification
near tangency depends on floating-point rounding.

See also [`sat_sat_distance`](@ref).
"""
function sat_sat_distance!(
    sat_prop1::OrbitPropagatorSgp4, sat_prop2::OrbitPropagatorSgp4; time::Time
)
    geometry = _satellite_pair_geometry!(sat_prop1, sat_prop2; time=time)
    return isnothing(geometry) ? nothing : geometry.distance
end

"""
    sat_sat_distance(sat_tle1::TLE, sat_tle2::TLE; time)

Initialize fresh SGP4 propagators and return their separation [m] at `time`, a
Julian date [days] or `DateTime`. Return `nothing` for an Earth-obstructed segment,
using the same geometry as [`sat_sat_distance!`](@ref). Inputs are not mutated.
Throw `ArgumentError` for a nonfinite evaluation epoch.
"""
function sat_sat_distance(sat_tle1::TLE, sat_tle2::TLE; time::Time)
    return sat_sat_distance!(
        Propagators.init(Val(:SGP4), sat_tle1),
        Propagators.init(Val(:SGP4), sat_tle2);
        time=time,
    )
end
