"""
    GenerateSatellites

CelesTrak catalog access, TLE persistence, and synthetic constellation generation.
"""
module GenerateSatellites

export refresh_satcat, update_starlink_TLEs, save_TLEs
export get_active_satellites, get_active_satellite_TLEs
export generate_regular_array, generate_regular_array_TLEs

using Downloads: download

using CSV: Rows
using SatelliteAnalysis: frozen_orbit
using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxTle:
    TLE, CelestrakTleFetcher, create_tle_fetcher, fetch_tles, read_tles_from_file

using ..Constants: SEMIMAJOR_RADIUS, EARTH_MASS_KG, SECONDS_PER_DAY, G

"""
    SATCAT_FILE_PATH

Path to `databases/satcat.csv`, read by satellite-catalog queries and written by
[`refresh_satcat`](@ref).
"""
const SATCAT_FILE_PATH = joinpath(@__DIR__, "../databases/satcat.csv")
"""
    STARLINK_TLE_FILE_PATH

Path to `databases/starlink.tle`, read and written by [`update_starlink_TLEs`](@ref).
"""
const STARLINK_TLE_FILE_PATH = joinpath(@__DIR__, "../databases/starlink.tle")

"""
    refresh_satcat()

Download the current CelesTrak satellite catalog to `SATCAT_FILE_PATH`.
Return the destination path. Network and filesystem errors propagate to the caller.

See also [`get_active_satellite_TLEs`](@ref).
"""
function refresh_satcat()
    return download("https://celestrak.org/pub/satcat.csv", SATCAT_FILE_PATH)
end

"""
    update_starlink_TLEs(; verbose=false)

Fetch active Starlink TLEs whose catalog IDs are absent from `STARLINK_TLE_FILE_PATH`,
using the local satellite catalog to choose IDs. `verbose=true` prints progress;
the default is `false`.

# Returns

If saving succeeds, the byte count returned by [`save_TLEs`](@ref).

# Notes

Only newly fetched TLEs are passed to the saver; existing records are not merged
into that vector, and inactive entries are not filtered from the existing file.
The current fetch result has type `Vector{Any}`, which does not match
`save_TLEs(::Vector{TLE}, ...)`; forwarding it raises `MethodError` before writing.
A fetch failure can also leave only partial results to save.

See also [`get_active_satellite_TLEs`](@ref).
"""
function update_starlink_TLEs(; verbose::Bool=false)
    existing_ids = Int[]
    if isfile(STARLINK_TLE_FILE_PATH)
        existing_tles = read_tles_from_file(STARLINK_TLE_FILE_PATH)
        if verbose
            println("Using $(length(existing_tles)) existing TLEs")
        end
        existing_ids = [tle.satellite_number for tle in existing_tles]
    end
    return save_TLEs(
        get_active_satellite_TLEs(;
            OBJECT_NAME="starlink",
            row_filter=row->!(parse(Int, row.NORAD_CAT_ID)∈existing_ids),
            verbose=verbose,
        ),
        STARLINK_TLE_FILE_PATH,
    )
end

"""
    save_TLEs(TLE_vector::Vector{TLE}, file_path::String)

Write newline-separated TLE representations to `file_path`, creating it if needed.
Return the number of bytes written. Existing contents are truncated.
Filesystem errors propagate to the caller.
"""
function save_TLEs(TLE_vector::Vector{TLE}, file_path::String)
    tle_text = join(string.(TLE_vector), "\n")
    return open(file->write(file, tle_text), file_path; create=true, write=true)
end

"""
    TLE_FETCHER

Shared CelesTrak fetcher used by [`get_active_satellite_TLEs`](@ref).
Requests are made when catalog functions are called, not when this binding is created.
"""
const TLE_FETCHER = create_tle_fetcher(CelestrakTleFetcher)

"""
    get_active_satellite_TLEs(; OBJECT_NAME="", row_filter=sat_row->true,
                             return_partial=true, verbose=false)

Read `SATCAT_FILE_PATH` and fetch one TLE per selected CelesTrak catalog ID.
Select payload rows with operational status `+`; the local catalog is not refreshed
automatically.

# Keywords

- `OBJECT_NAME::String`: Substring filter for the catalog object name. The filter
  is uppercased before matching. Defaults to `""`, which matches all names.
- `row_filter::Function`: Additional predicate on each eligible CSV row.
  Defaults to `sat_row->true`.
- `return_partial::Bool`: Keep already fetched records when a fetch fails.
  Defaults to `true`; `false` returns an empty vector on failure.
- `verbose::Bool`: Print fetch-failure progress. Defaults to `false`.

# Returns

A `Vector{Any}` containing fetched TLEs in catalog order. Fetching stops at the first exception;
CSV-reading and row-filter errors occur outside that exception handler and propagate.

See also [`refresh_satcat`](@ref), [`get_active_satellites`](@ref).
"""
function get_active_satellite_TLEs(;
    OBJECT_NAME::String="",
    row_filter::Function=sat_row->true,
    return_partial::Bool=true,
    verbose::Bool=false,
)
    catalog_ids = Int[]
    OBJECT_NAME = uppercase(OBJECT_NAME)

    for row in Rows(SATCAT_FILE_PATH)
        if !ismissing(row.OPS_STATUS_CODE) &&
            only(row.OPS_STATUS_CODE) == '+' &&
            row.OBJECT_TYPE == "PAY" &&
            occursin(OBJECT_NAME, row.OBJECT_NAME) &&
            row_filter(row)
            push!(catalog_ids, parse(Int, row.NORAD_CAT_ID))
        end
    end

    tles = Any[]

    for id_number in catalog_ids
        try
            push!(tles, fetch_tles(TLE_FETCHER; satellite_number=id_number)[1])
        catch
            if verbose
                if !isempty(tles)
                    println(
                        "Fetched $(length(tles)) TLEs before being denied. " *
                        "Last fetched ID#: $(tles[end].satellite_number)",
                    )
                else
                    println("Denied by Celestrak before fetching any TLEs")
                end
            end
            if return_partial
                return tles
            end
            return []
        end
    end

    return tles
end

"""
    get_active_satellites(; OBJECT_NAME="", row_filter=sat_row->true,
                         return_partial=true, verbose=false)

Fetch TLEs with [`get_active_satellite_TLEs`](@ref) and initialize an SGP4 propagator
for each returned record. Keywords, filtering, and partial-result behavior are the
same as that function. Return a vector of propagators; initialization errors propagate.
"""
function get_active_satellites(;
    OBJECT_NAME::String="",
    row_filter::Function=sat_row->true,
    return_partial::Bool=true,
    verbose::Bool=false,
)
    tles = get_active_satellite_TLEs(;
        OBJECT_NAME=OBJECT_NAME,
        row_filter=row_filter,
        return_partial=return_partial,
        verbose=verbose,
    )
    return [Propagators.init(Val(:SGP4), tle) for tle in tles]
end

"""
    generate_regular_array_TLEs(; name_prefix="SAT", orbital_planes=12,
                               sats_per_plane=18, altitude_km=500,
                               inclination_rad=π/2, frozen_orbits=false)

Generate synthetic TLEs with staggered mean anomalies across orbital planes.
The ascending-node angles span `[0°, 180°)`, and every TLE uses epoch 2025-01-01.

# Keywords

- `name_prefix::String`: Prefix for sequentially numbered names. Defaults to `"SAT"`.
- `orbital_planes::Int`, `sats_per_plane::Int`: Numbers of planes and satellites
  per plane. Defaults to `12` and `18`; positive counts produce their product in TLEs.
- `altitude_km::Int`: Nominal altitude [km], added to `SEMIMAJOR_RADIUS` to compute
  orbital mean motion. Defaults to `500`.
- `inclination_rad::Float64`: Inclination [rad]. Defaults to `π/2`.
- `frozen_orbits::Bool`: Obtain eccentricity and argument of perigee from
  `SatelliteAnalysis.frozen_orbit`. Defaults to `false`, which uses eccentricity
  `1e-7` and argument of perigee `90°`.

# Returns

A `Vector{TLE}` ordered by plane, then satellite within each plane.
Input ranges are not explicitly validated.

See also [`generate_regular_array`](@ref).
"""
function generate_regular_array_TLEs(;
    name_prefix::String="SAT",
    orbital_planes::Int=12,
    sats_per_plane::Int=18,
    altitude_km::Int=500,
    inclination_rad::Float64=π/2,
    frozen_orbits::Bool=false,
)
    tles = TLE[]

    for plane in 1:orbital_planes
        raan_deg = 180 * (plane - 1)/orbital_planes
        for sat_in_orbit in 1:sats_per_plane
            mean_anomaly_deg =
                360/sats_per_plane*(sat_in_orbit - 1 + (plane - 1)/orbital_planes)
            satellite_number = (plane - 1)*sats_per_plane + sat_in_orbit
            name = name_prefix * " " * string(satellite_number)
            if frozen_orbits
                eccentricity, argument_of_perigee = frozen_orbit(
                    altitude_km*1000+SEMIMAJOR_RADIUS, rad2deg(inclination_rad)
                )
            else
                eccentricity, argument_of_perigee = (10^-7, 90)
            end
            push!(
                tles,
                TLE(;
                    name=name,
                    epoch_year=25,
                    epoch_day=1,
                    inclination=inclination_rad/π*180,
                    raan=raan_deg,
                    eccentricity=eccentricity,
                    argument_of_perigee=argument_of_perigee,
                    mean_anomaly=mean_anomaly_deg,
                    mean_motion=SECONDS_PER_DAY*√(
                        G*EARTH_MASS_KG/(altitude_km*1000+SEMIMAJOR_RADIUS)^3
                    )/2/π,
                ),
            )
        end
    end

    return tles
end

"""
    generate_regular_array(; name_prefix="SAT", orbital_planes=12,
                           sats_per_plane=18, altitude_km=500,
                           inclination_rad=π/2, frozen_orbits=false)

Generate TLEs with [`generate_regular_array_TLEs`](@ref) and initialize an SGP4
propagator for each. All keyword meanings and defaults are inherited from that
function; return propagators in the same plane/satellite order.
"""
function generate_regular_array(;
    name_prefix::String="SAT",
    orbital_planes::Int=12,
    sats_per_plane::Int=18,
    altitude_km::Int=500,
    inclination_rad::Float64=π/2,
    frozen_orbits::Bool=false,
)
    tles = generate_regular_array_TLEs(;
        name_prefix=name_prefix,
        orbital_planes=orbital_planes,
        sats_per_plane=sats_per_plane,
        altitude_km=altitude_km,
        inclination_rad=inclination_rad,
        frozen_orbits=frozen_orbits,
    )
    return [Propagators.init(Val(:SGP4), tle) for tle in tles]
end

end
