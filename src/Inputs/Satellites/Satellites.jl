"""
    Satellites

Active-satellite selection and synthetic constellation generation. Catalog access
and caching belong to SatelliteCatalog.
"""
module Satellites

export Propagator
export get_active_satellite_TLEs, get_active_satellites
export generate_regular_array_TLEs, generate_regular_array

using CSV: Rows
using SatelliteAnalysis: frozen_orbit
using SatelliteToolboxPropagators: OrbitPropagatorSgp4, Propagators
using SatelliteToolboxTle: TLE

using ..AstronomyGeometry: SEMIMAJOR_RADIUS, SECONDS_PER_DAY
using ..SatelliteCatalog: CelesTrakCache, get_satellite_TLEs, refresh_satcat

"""
    Propagator

Alias for `OrbitPropagatorSgp4{Float64,Float64}`, the concrete SGP4 propagator type
used for satellite node payloads.
"""
const Propagator = OrbitPropagatorSgp4{Float64,Float64}

"""
    EARTH_MASS_KG

Adopted Earth mass [kg], used to generate synthetic orbital mean motions.
"""
const EARTH_MASS_KG = 5.9722e24

"""
    G

Newtonian gravitational constant [m³ kg⁻¹ s⁻²].
"""
const G = 6.6743e-11

"""
    get_active_satellite_TLEs(
        cache::CelesTrakCache, selector::Union{Integer,AbstractString};
        catalog_path=nothing, OBJECT_NAME="", row_filter=row -> true
    )

Return `Vector{TLE}` in query order for SATCAT operational payloads (`+`, `PAY`).
`selector` is a group string or integer NORAD ID. Refresh cached SATCAT as needed
unless `catalog_path` supplies a local CSV.

`OBJECT_NAME` is a case-insensitive name substring; `row_filter(row)` further
filters eligible rows. Unknown status is excluded; no matches yield an empty
vector. Query/catalog errors propagate. See [`get_satellite_TLEs`](@ref).
"""
function get_active_satellite_TLEs(
    cache::CelesTrakCache,
    selector::Union{Integer,AbstractString};
    catalog_path::Union{Nothing,AbstractString}=nothing,
    OBJECT_NAME::AbstractString="",
    row_filter=row -> true,
)
    tles = get_satellite_TLEs(cache, selector)
    if isnothing(catalog_path)
        catalog_path = refresh_satcat(; cache)
    end
    return _filter_active_TLEs(tles, catalog_path, OBJECT_NAME, row_filter)
end

"""
    get_active_satellite_TLEs(source::Union{AbstractString,IO}; catalog_path,
                              OBJECT_NAME="", row_filter=row -> true)

Return active TLEs from a saved path/IO using an explicit local SATCAT CSV.
Preserve snapshot order and apply the cache overload's name/row filters.
Consume supplied IO without closing it; perform no requests or cache updates.
Parse/catalog errors propagate.
"""
function get_active_satellite_TLEs(
    source::Union{AbstractString,IO};
    catalog_path::AbstractString,
    OBJECT_NAME::AbstractString="",
    row_filter=row -> true,
)
    tles = get_satellite_TLEs(source)
    return _filter_active_TLEs(tles, catalog_path, OBJECT_NAME, row_filter)
end

"""
    _filter_active_TLEs(tles, catalog_path, OBJECT_NAME, row_filter)

Return TLEs in input order whose SATCAT rows are operational payloads (`+`,
`PAY`) matching the case-insensitive name substring and `row_filter(row)`.
Read the local CSV without modifying inputs; objects absent from SATCAT are excluded.
"""
function _filter_active_TLEs(tles, catalog_path, OBJECT_NAME, row_filter)
    catalog_ids = Set{Int}()
    name_filter = uppercase(OBJECT_NAME)
    for row in Rows(catalog_path)
        is_active =
            !ismissing(row.OPS_STATUS_CODE) &&
            row.OPS_STATUS_CODE == "+" &&
            row.OBJECT_TYPE == "PAY" &&
            occursin(name_filter, uppercase(row.OBJECT_NAME)) &&
            row_filter(row)
        if is_active
            push!(catalog_ids, parse(Int, row.NORAD_CAT_ID))
        end
    end
    return TLE[tle for tle in tles if tle.satellite_number in catalog_ids]
end

"""
    get_active_satellites(
        cache::CelesTrakCache, selector::Union{Integer,AbstractString};
        catalog_path=nothing, OBJECT_NAME="", row_filter=row -> true
    )

Return fresh SGP4 propagators for [`get_active_satellite_TLEs`](@ref), forwarding
its SATCAT-filter keywords. Require a group string or integer NORAD ID; preserve
the selected TLE order.
"""
function get_active_satellites(
    cache::CelesTrakCache,
    selector::Union{Integer,AbstractString};
    catalog_path::Union{Nothing,AbstractString}=nothing,
    OBJECT_NAME::AbstractString="",
    row_filter=row -> true,
)
    tles = get_active_satellite_TLEs(cache, selector; catalog_path, OBJECT_NAME, row_filter)
    return [Propagators.init(Val(:SGP4), tle) for tle in tles]
end

"""
    get_active_satellites(source::Union{AbstractString,IO}; catalog_path,
                          OBJECT_NAME="", row_filter=row -> true)

Return fresh SGP4 propagators for the local-snapshot overload of
[`get_active_satellite_TLEs`](@ref). No network access occurs.
"""
function get_active_satellites(
    source::Union{AbstractString,IO};
    catalog_path::AbstractString,
    OBJECT_NAME::AbstractString="",
    row_filter=row -> true,
)
    tles = get_active_satellite_TLEs(source; catalog_path, OBJECT_NAME, row_filter)
    return [Propagators.init(Val(:SGP4), tle) for tle in tles]
end

"""
    generate_regular_array_TLEs(; name_prefix="SAT", orbital_planes=12,
                               sats_per_plane=18, altitude_km=500,
                               inclination_rad=π/2, frozen_orbits=false,
                               gravity_model=nothing)

Return `Vector{TLE}` ordered by plane, then satellite. Names use `name_prefix`
with sequential numbers; mean anomalies are staggered across planes and ascending
nodes span `[0, 180)` [deg]. The element epoch is 2025-01-01.

`orbital_planes::Int` and `sats_per_plane::Int` set counts; nonpositive counts yield
an empty vector without skipping parameter calculations. `altitude_km::Int` is
nonnegative altitude [km]; `inclination_rad::Float64` must be finite in `[0, π]` [rad].
Throw `ArgumentError` for invalid altitude/inclination.

`frozen_orbits=true` obtains eccentricity/perigee from SatelliteAnalysis; otherwise
use `1e-7` and `90` [deg]. `gravity_model=nothing` may download/cache upstream EGM96;
a supplied model is used only for frozen orbits.

See also [`generate_regular_array`](@ref).
"""
function generate_regular_array_TLEs(;
    name_prefix::String="SAT",
    orbital_planes::Int=12,
    sats_per_plane::Int=18,
    altitude_km::Int=500,
    inclination_rad::Float64=π / 2,
    frozen_orbits::Bool=false,
    gravity_model=nothing,
)
    if altitude_km < 0
        throw(ArgumentError("altitude_km must be nonnegative, got $altitude_km"))
    end
    if !isfinite(inclination_rad) || !(0 <= inclination_rad <= π)
        throw(
            ArgumentError(
                "inclination_rad must be finite and in [0, π], got $inclination_rad"
            ),
        )
    end
    tles = TLE[]

    orbital_radius_m = float(altitude_km) * 1000 + SEMIMAJOR_RADIUS
    inclination_deg = rad2deg(inclination_rad)
    # Keplerian angular rate converted from rad/s to revolutions/day for TLEs.
    mean_motion = SECONDS_PER_DAY * √(G * EARTH_MASS_KG / orbital_radius_m^3) / 2 / π

    if frozen_orbits
        eccentricity, perigee_rad = frozen_orbit(
            orbital_radius_m, inclination_rad; gravity_model
        )
        perigee_deg = rad2deg(perigee_rad)
    else
        eccentricity = 1e-7
        perigee_deg = 90.0
    end

    for plane in 1:orbital_planes
        plane_fraction = (plane - 1) / orbital_planes
        raan_deg = 180 * plane_fraction

        for satellite in 1:sats_per_plane
            satellite_number = (plane - 1) * sats_per_plane + satellite
            # Offset adjacent planes by a fraction of the along-track spacing.
            mean_anomaly_deg = 360 / sats_per_plane * (satellite - 1 + plane_fraction)
            push!(
                tles,
                TLE(;
                    name="$name_prefix $satellite_number",
                    epoch_year=25,
                    epoch_day=1,
                    inclination=inclination_deg,
                    raan=raan_deg,
                    eccentricity,
                    argument_of_perigee=perigee_deg,
                    mean_anomaly=mean_anomaly_deg,
                    mean_motion,
                ),
            )
        end
    end

    return tles
end

"""
    generate_regular_array(; name_prefix="SAT", orbital_planes=12,
                           sats_per_plane=18, altitude_km=500,
                           inclination_rad=π/2, frozen_orbits=false,
                           gravity_model=nothing)

Generate TLEs with [`generate_regular_array_TLEs`](@ref) and initialize an SGP4
propagator for each. All keyword meanings and defaults are inherited from that
function; return propagators in the same plane/satellite order.
"""
function generate_regular_array(;
    name_prefix::String="SAT",
    orbital_planes::Int=12,
    sats_per_plane::Int=18,
    altitude_km::Int=500,
    inclination_rad::Float64=π / 2,
    frozen_orbits::Bool=false,
    gravity_model=nothing,
)
    tles = generate_regular_array_TLEs(;
        name_prefix,
        orbital_planes,
        sats_per_plane,
        altitude_km,
        inclination_rad,
        frozen_orbits,
        gravity_model,
    )
    return [Propagators.init(Val(:SGP4), tle) for tle in tles]
end

end
