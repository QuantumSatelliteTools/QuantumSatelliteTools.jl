"""
    GenerateGroundStations

Ground-station generation from city catalogs, random sampling, Fibonacci lattices,
and spherical grids, with shared spacing, duplicate, and land-classification utilities.
"""
module GenerateGroundStations

export is_duplicate, is_land
export is_outside_min_distance
export generate_population_center_gses
export generate_city_gses
export generate_random_gses
export generate_equispaced_gses
export generate_grid_gses

using Random: Xoshiro, rand, seed!
using Unicode: normalize

using CSV: Rows

using ..Constants: EQUATORIAL_CIRCUMFERENCE_KM, SIN_60, LAND_SEA_MASK
using ..Helpers: _to_float64, validate_coordinates
using ..Helpers: validate_non_negative_finite, _validate_timeout
using ..GeographicData: land_sea_mask
using ..Types: GS, InputGS
using ..AstronomyGeometry: gs_gs_distance

include("GroundStationUtilities.jl")

"""
    CITY_DATA_FILE

Path to the bundled `databases/worldcities.csv` city catalog from
[SimpleMaps](https://simplemaps.com/data/world-cities). Generation reads `city_ascii`,
`lat`, and `lng`, with coordinates [deg]. Population-center selection follows file
order; the file should be ordered by decreasing population for that use.
"""
const CITY_DATA_FILE = normpath(
    joinpath(@__DIR__, "..", "..", "databases", "worldcities.csv")
)

"""
    GS_GENERATION_RNG

Shared `Xoshiro` generator reseeded and mutated by [`generate_random_gses`](@ref).
Its initial seed is drawn from Julia's default RNG during module initialization.
"""
const GS_GENERATION_RNG = Xoshiro(rand(0:(2 ^ 31 - 1)))

"""
    is_outside_min_distance(lat::Real, lon::Real, gses::Vector, min_distance::Real)

Return whether `(lat, lon)` [rad], at zero height, is at least `min_distance` [km]
from every station in `gses`. Existing stations may include ellipsoidal height [m].
Distances use `AstronomyGeometry.gs_gs_distance`; an empty list returns `true`.

# Throws

- `ArgumentError` if `min_distance` is negative or non-finite, or any coordinate
  is non-finite after conversion to `Float64`.
"""
function is_outside_min_distance(lat::Real, lon::Real, gses::Vector, min_distance::Real)
    validate_non_negative_finite("min_distance", min_distance)

    coords = _to_float64(lat, lon)
    validate_coordinates(coords)

    gses = _to_float64.(gses)
    validate_coordinates.(gses)

    return all(gs -> gs_gs_distance((lat, lon), gs) >= min_distance * 1000, gses)
end

"""
    generate_population_center_gses(n::Integer; other_gses=[], timeout=Inf,
                                    min_distance=0, verbose=false)
    generate_population_center_gses(::Val{:rows}, n::Integer; other_gses=[],
                                    timeout=Inf, min_distance=0, verbose=false)

Select up to `n` eligible cities in catalog order, normally decreasing population.
New stations are `(latitude, longitude)` tuples [rad]. The `Val(:rows)` form
returns the selected raw CSV rows instead of coordinates.

# Keywords

- `other_gses::Vector`: Existing stations used for spacing checks. Defaults to `[]`.
- `timeout`: Maximum number of catalog rows examined, not elapsed time.
  Defaults to `Inf`; reaching the limit returns partial results.
- `min_distance::Real`: Minimum distance [km] from existing and newly selected
  stations. Defaults to zero, which bypasses spacing checks.
- `verbose::Bool`: Print a timeout message. Defaults to `false`.

# Returns

A vector of new coordinate tuples followed by `other_gses`, whose entries are
retained as supplied. The raw-row form returns only newly selected rows in a
vector with the catalog iterator's row element type.
Fewer than `n` new stations may be returned if the catalog or row budget is exhausted.

# Throws

- `ArgumentError` if `n` or `min_distance` is negative or non-finite, `timeout`
  is negative or NaN, or an existing coordinate is non-finite after conversion.

See also [`generate_city_gses`](@ref).
"""
function generate_population_center_gses(
    n::Integer;
    other_gses::Vector=[],
    timeout::Union{Integer,Float64}=Inf,
    min_distance::Real=0,
    verbose::Bool=false,
)
    rows = generate_population_center_gses(
        Val(:rows), n; other_gses, timeout, min_distance, verbose
    )
    new_stations = [_parse_lat_lon(row.lat, row.lng) for row in rows]

    return vcat(new_stations, other_gses)
end

function generate_population_center_gses(
    ::Val{:rows},
    n::Integer;
    other_gses::Vector=[],
    timeout::Union{Integer,Float64}=Inf,
    min_distance::Real=0,
    verbose::Bool=false,
)
    validate_non_negative_finite("n", n)
    _validate_timeout(timeout)
    validate_non_negative_finite("min_distance", min_distance)

    gses::Vector{GS} = _to_float64.(other_gses)
    validate_coordinates.(gses)

    catalog = Rows(CITY_DATA_FILE)
    selected_rows = eltype(catalog)[]
    count = 0

    for (i, row) in enumerate(catalog)
        if count >= n || i > timeout
            if i > timeout && verbose
                println("Timeout: generated $count of $n population centers")
            end
            return selected_rows
        end

        lat, lon = _parse_lat_lon(row.lat, row.lng)

        if min_distance == 0 || is_outside_min_distance(lat, lon, gses, min_distance)
            push!(gses, (lat, lon))
            push!(selected_rows, row)
            count += 1
        end
    end

    return selected_rows
end

"""
    generate_city_gses(city_names::Vector{String}; other_gses=[], verbose=false)

Find requested cities in the catalog and append their coordinates to a copy of
`other_gses`. Match names case-insensitively against `city_ascii`, stripping
Unicode diacritics from the requests. The first matching catalog entry satisfies
each requested name; approximately duplicate stations are skipped.

# Keywords

- `other_gses::Vector`: Existing stations, converted to `Float64`. Defaults to `[]`.
- `verbose::Bool`: Print duplicate and unmatched-city messages. Defaults to `false`.

# Returns

A `Vector{GS}` containing existing stations followed by new `(latitude, longitude)`
tuples [rad], in catalog order. Unmatched names do not add stations.

# Throws

- `ArgumentError` if an existing coordinate is non-finite after conversion.

See also [`is_duplicate`](@ref), [`generate_population_center_gses`](@ref).
"""
function generate_city_gses(
    city_names::Vector{String}; other_gses::Vector=[], verbose::Bool=false
)
    gses::Vector{GS} = _to_float64.(other_gses)
    validate_coordinates.(gses)

    remaining = normalize.(lowercase.(city_names); stripmark=true)

    for row in Rows(CITY_DATA_FILE)
        if isempty(remaining)
            break
        end

        row_city_normalized = normalize(lowercase(row.city_ascii))
        if row_city_normalized ∈ remaining
            city_gs = _parse_lat_lon(row.lat, row.lng)

            if !is_duplicate(city_gs, gses)
                push!(gses, city_gs)
            elseif verbose
                println("Duplicate: $(row.city_ascii) already in station list, skipping")
            end

            filter!(name -> name ≠ row_city_normalized, remaining)
        end
    end

    if verbose && !isempty(remaining)
        println("Not found in database: $(join(remaining, ", "))")
    end

    return gses
end

"""
    generate_random_gses(n::Integer; other_gses=[], timeout=Inf, min_distance=0,
                         force_land=false, verbose=false, seed=false)

Generate up to `n` additional stations with candidate points sampled uniformly
on a sphere. Generated stations are `(latitude, longitude)` tuples [rad].

# Keywords

- `other_gses::Vector`: Existing stations, converted to `Float64` and retained
  without applying the land constraint. Defaults to `[]`.
- `timeout`: Maximum number of candidate draws, not elapsed time. Defaults to
  `Inf`; exhausting the budget returns partial results.
- `min_distance::Real`: Minimum separation [km] from retained and newly generated
  stations. Defaults to zero.
- `force_land::Bool`: Accept only candidates classified as land. Defaults to `false`.
- `verbose::Bool`: Print the seed and timeout progress. Defaults to `false`.
- `seed`: Seed passed to `Random.seed!` for `GS_GENERATION_RNG`. Defaults to
  `false`, which draws a random integer seed from Julia's default RNG.

# Returns

A vector containing existing stations followed by accepted candidates.
The shared generation RNG is reseeded and mutated on every call.

# Throws

- `ArgumentError` if `n` or `min_distance` is negative or non-finite, `timeout`
  is negative or NaN, or an existing coordinate is non-finite after conversion.

See also [`generate_equispaced_gses`](@ref), [`is_land`](@ref).
"""
function generate_random_gses(
    n::Integer;
    other_gses::Vector=[],
    timeout::Union{Integer,Float64}=Inf,
    min_distance::Real=0,
    force_land::Bool=false,
    verbose::Bool=false,
    seed::Union{Integer,AbstractString,Bool}=false,
)
    validate_non_negative_finite("n", n)
    _validate_timeout(timeout)
    validate_non_negative_finite("min_distance", min_distance)

    seed = seed === false ? rand(1:(2 ^ 31 - 1)) : seed
    if verbose
        println("Generating $n random stations using seed $seed")
    end
    seed!(GS_GENERATION_RNG, seed)

    gses = _to_float64.(other_gses)
    validate_coordinates.(gses)

    generated = 0
    attempts = 0

    while generated < n && attempts < timeout
        attempts += 1

        # Uniform spherical sampling.
        lat = acos(2 * rand(GS_GENERATION_RNG) - 1) - π/2
        lon = π * (2 * rand(GS_GENERATION_RNG) - 1)

        outside_min_distance = is_outside_min_distance(lat, lon, gses, min_distance)
        distance_ok = min_distance == 0 || outside_min_distance
        land_ok = !force_land || is_land(lat, lon)

        if distance_ok && land_ok
            push!(gses, _to_float64((lat, lon)))
            generated += 1
        end
    end

    if attempts >= timeout && verbose
        println("Timeout reached: $generated out of $n random ground stations generated")
    end

    return gses
end

"""
    generate_equispaced_gses(n::Integer; fail_on_even=true)

Generate a symmetric Fibonacci lattice of approximately equispaced stations on
a sphere. Return a `Vector{GS}` containing `Float64` `(latitude, longitude)`
tuples [rad].

# Keywords

- `fail_on_even::Bool`: Require odd `n` when `true` (the default). When `false`,
  increase an even `n` to the next odd integer, including zero to one.

# Throws

- `ArgumentError` if `n` is negative.
- `ErrorException` if `n` is even and `fail_on_even=true`.

See also [`generate_random_gses`](@ref), [`generate_grid_gses`](@ref).
"""
function generate_equispaced_gses(n::Integer; fail_on_even::Bool=true)
    validate_non_negative_finite("n", n)

    if iseven(n) && fail_on_even
        error("Fibonacci lattice algorithm only works for odd n, got n=$n")
    elseif iseven(n)
        n += 1
    end

    gses = GS[]

    half_count = n ÷ 2
    golden_ratio = (1 + √5) / 2

    for i in (-half_count):half_count
        lon_sign = sign(i) == 0 ? 1 : sign(i)

        lat = asin(2 * i / (2 * half_count + 1))
        lon = lon_sign * ((lon_sign * i) % golden_ratio) * 2π / golden_ratio

        if lon < -π
            lon += 2π
        end
        if lon > π
            lon -= 2π
        end

        push!(gses, (Float64(lat), Float64(lon)))
    end

    return gses
end

"""
    generate_grid_gses(; equatorial_distance_km=400, discount_func=lat_rad->0,
                       other_gses=[], force_land=false)

Generate staggered latitude layers on a sphere, starting at the equator and
adding symmetric northern and southern layers toward the poles.

# Keywords

- `equatorial_distance_km::Integer`: Positive target spacing [km] at the equator.
  Defaults to `400`.
- `discount_func::Function`: Function of positive latitude [rad] whose result [km]
  is added to the base spacing for each northern/southern layer pair.
  Defaults to `lat_rad->0`; the resulting spacing must remain positive and finite.
- `other_gses::Vector`: Copied into the result unchanged. Defaults to `[]`.
- `force_land::Bool`: Filter generated points through `is_land`. Defaults to `false`;
  existing stations are retained regardless of land classification.

# Returns

A vector containing existing stations followed by generated `Float64`
`(latitude, longitude)` tuples [rad]. No minimum-distance or duplicate check is
applied against `other_gses`.

# Throws

- `ArgumentError` if `equatorial_distance_km` is negative.

See also [`generate_equispaced_gses`](@ref), [`is_land`](@ref).
"""
function generate_grid_gses(;
    equatorial_distance_km::Integer=400,
    discount_func::Function=lat_rad->0,
    other_gses::Vector=[],
    force_land::Bool=false,
)
    validate_non_negative_finite("equatorial_distance_km", equatorial_distance_km)

    gses = copy(other_gses)

    stations_per_layer = ceil(EQUATORIAL_CIRCUMFERENCE_KM / equatorial_distance_km)
    latitude_step_rad = SIN_60 * equatorial_distance_km / EQUATORIAL_CIRCUMFERENCE_KM * 2π
    latitude_rad = 0.0
    layer_stations = [
        (latitude_rad, 2π / stations_per_layer * gs - π) for
        gs in 0:(stations_per_layer - 1)
    ]
    append!(gses, [gs for gs in layer_stations if !force_land || is_land(gs)])

    while latitude_step_rad + latitude_rad < π/2
        latitude_rad = latitude_rad + latitude_step_rad
        longitudinal_spacing_km = equatorial_distance_km + discount_func(latitude_rad)
        stations_per_layer = ceil(
            EQUATORIAL_CIRCUMFERENCE_KM * cos(latitude_rad) / longitudinal_spacing_km
        )
        latitude_step_rad =
            SIN_60 * longitudinal_spacing_km / EQUATORIAL_CIRCUMFERENCE_KM * 2π
        layer_stations = [
            (hemisphere*latitude_rad, 2π/stations_per_layer*gs-π) for
            gs in 0:(stations_per_layer - 1) for hemisphere in (-1, 1)
        ]
        append!(gses, [gs for gs in layer_stations if !force_land || is_land(gs)])
    end

    return gses
end

end
