"""
    GroundStations

Ground-station generation from city catalogs, random sampling, Fibonacci lattices,
and spherical grids, with shared spacing, duplicate, and land-classification utilities.
"""
module GroundStations

export is_duplicate, is_land
export is_outside_min_distance
export generate_population_center_gses
export generate_city_gses
export generate_random_gses
export generate_equispaced_gses
export generate_grid_gses

using Random: AbstractRNG, Xoshiro, default_rng, rand
using Unicode: normalize

using CSV: Rows

using ..AstronomyGeometry:
    GS, InputGS, SEMIMAJOR_RADIUS, _to_float64, validate_coordinates, gs_gs_distance
using ..GeographicData: LAND_SEA_MASK, land_sea_mask

include("GroundStationUtilities.jl")

"""
    EQUATORIAL_CIRCUMFERENCE_KM

Earth equatorial circumference [km], computed from `SEMIMAJOR_RADIUS`.
"""
const EQUATORIAL_CIRCUMFERENCE_KM = 2π * SEMIMAJOR_RADIUS / 1000

"""
    SIN_60

Dimensionless value of `sin(π / 3)`, used for staggered ground-station grids.
"""
const SIN_60 = √3 / 2

"""
    CITY_DATA_FILE

Path to the bundled `data/worldcities.csv` city catalog from
[SimpleMaps](https://simplemaps.com/data/world-cities). Generation reads `city_ascii`,
`lat`, and `lng`, with coordinates [deg]. Population-center selection follows file
order; the file should be ordered by decreasing population for that use.
"""
const CITY_DATA_FILE = normpath(
    joinpath(@__DIR__, "..", "..", "..", "data", "worldcities.csv")
)

"""
    is_outside_min_distance(lat::Real, lon::Real, gses::Vector, min_distance::Real)

Return whether `(lat, lon)` [rad], at zero height, is at least `min_distance` [km]
from every station in `gses`; an empty list returns `true`. Existing stations may
include ellipsoidal height [m]. Use [`gs_gs_distance`](@ref) for separation.
Throw `ArgumentError` for negative/nonfinite spacing or nonfinite coordinates
after `Float64` conversion.
"""
function is_outside_min_distance(lat::Real, lon::Real, gses::Vector, min_distance::Real)
    _validate_nonnegative("min_distance", min_distance)

    coords = _to_float64(lat, lon)
    validate_coordinates(coords)

    gses = _normalized_stations(gses)

    return _outside_min_distance(coords, gses, min_distance)
end

"""
    generate_population_center_gses(n::Integer; other_gses=[], max_rows=nothing,
                                    min_distance=0, verbose=false)
    generate_population_center_gses(::Val{:rows}, n::Integer; kwargs...)

Select up to `n` new cities in catalog order. Return `Vector{GS}` with a `Float64`
copy of `other_gses` first, then new `(latitude, longitude)` tuples [rad]. Retain
existing heights [m], container forms, order, and duplicates; do not mutate inputs.
New exact latitude/longitude duplicates are skipped without angle normalization.
`Val(:rows)` returns only the selected CSV rows.

`max_rows` is a nonnegative integer-valued row budget, or `nothing` for the whole
catalog. `min_distance` [km] sets spacing; zero disables it. Exhaustion yields
partial results; `verbose=true` reports an exhausted row limit. Zero count/budget
adds nothing. Throw `ArgumentError` for negative counts, invalid limits/spacing,
or nonfinite converted coordinates.
"""
function generate_population_center_gses(
    n::Integer;
    other_gses::Vector=[],
    max_rows::Union{Nothing,Real}=nothing,
    min_distance::Real=0,
    verbose::Bool=false,
)
    gses = _normalized_stations(other_gses)
    _population_rows!(gses, n; max_rows, min_distance, verbose)
    return gses
end

function generate_population_center_gses(
    ::Val{:rows},
    n::Integer;
    other_gses::Vector=[],
    max_rows::Union{Nothing,Real}=nothing,
    min_distance::Real=0,
    verbose::Bool=false,
)
    gses = _normalized_stations(other_gses)
    return _population_rows!(gses, n; max_rows, min_distance, verbose)
end

"""
    _population_rows!(gses, n; max_rows, min_distance, verbose)

Append up to `n` unique, spaced catalog stations to validated `gses`; return only
the selected CSV rows in catalog order. `min_distance` uses [km];
`max_rows=nothing` scans the full catalog. Exhausted rows yield partial results.
"""
function _population_rows!(gses, n; max_rows, min_distance, verbose)
    _validate_nonnegative("n", n)
    _validate_limit("max_rows", max_rows)
    _validate_nonnegative("min_distance", min_distance)

    seen = Set((gs[1], gs[2]) for gs in gses)

    catalog = Rows(CITY_DATA_FILE)
    selected_rows = eltype(catalog)[]
    count = 0

    for (i, row) in enumerate(catalog)
        if count >= n || (!isnothing(max_rows) && i > max_rows)
            if count < n && verbose
                println("Row limit reached: generated $count of $n population centers")
            end
            return selected_rows
        end

        lat, lon = _parse_lat_lon(row.lat, row.lng)

        coords = (lat, lon)
        if !(coords in seen) && _outside_min_distance(coords, gses, min_distance)
            push!(seen, coords)
            push!(gses, coords)
            push!(selected_rows, row)
            count += 1
        end
    end

    return selected_rows
end

"""
    generate_city_gses(city_names::Vector{String}; other_gses=[], verbose=false)

Return `Vector{GS}` with a `Float64` copy of `other_gses` followed by requested
cities as `(latitude, longitude)` tuples [rad]. Match `city_ascii` case-insensitively,
removing request diacritics; select first matches in catalog order. Missing names
add nothing; `verbose=true` reports unmatched or duplicate requests.

Preserve existing heights [m], forms, order, and duplicates without mutating inputs.
Skip new exact latitude/longitude duplicates. Throw `ArgumentError` for nonfinite
converted existing coordinates.
"""
function generate_city_gses(
    city_names::Vector{String}; other_gses::Vector=[], verbose::Bool=false
)
    gses = _normalized_stations(other_gses)
    seen = Set((gs[1], gs[2]) for gs in gses)

    remaining = normalize.(lowercase.(city_names); stripmark=true)

    for row in Rows(CITY_DATA_FILE)
        if isempty(remaining)
            break
        end

        row_city_normalized = normalize(lowercase(row.city_ascii))
        if row_city_normalized ∈ remaining
            city_gs = _parse_lat_lon(row.lat, row.lng)

            if !(city_gs in seen)
                push!(seen, city_gs)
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
    generate_random_gses(n::Integer; other_gses=[], max_attempts=max(1000, 100*n),
                         min_distance=0, force_land=false, verbose=false,
                         rng=nothing, seed=nothing)

Sample up to `n` new stations uniformly on a sphere. Return `Vector{GS}` with a
`Float64` copy of `other_gses` first, then latitude/longitude tuples [rad]. Preserve
existing heights [m], forms, order, and duplicates without mutating inputs; reject
new exact latitude/longitude duplicates without angle normalization.

`max_attempts` is a finite nonnegative integer-valued candidate budget; exhaustion
yields partial results. `min_distance` [km] sets spacing, disabled at zero.
`force_land=true` filters new points only; `verbose=true` reports progress.

Supply `rng::AbstractRNG` or a nonnegative integer `seed` for a local Xoshiro.
Without either, consume the default RNG without reseeding. Throw `ArgumentError`
for invalid counts/limits/spacing, Boolean or conflicting seeds, or nonfinite
converted coordinates. Zero count/budget adds nothing.
"""
function generate_random_gses(
    n::Integer;
    other_gses::Vector=[],
    max_attempts::Real=max(1000, 100 * n),
    min_distance::Real=0,
    force_land::Bool=false,
    verbose::Bool=false,
    rng::Union{Nothing,AbstractRNG}=nothing,
    seed::Union{Nothing,Integer}=nothing,
)
    _validate_nonnegative("n", n)
    _validate_limit("max_attempts", max_attempts)
    _validate_nonnegative("min_distance", min_distance)
    if !isnothing(seed) && (!isnothing(rng) || seed isa Bool)
        throw(ArgumentError("supply an integer seed or an RNG, not both or a Boolean seed"))
    end
    if !isnothing(seed)
        _validate_nonnegative("seed", seed)
        rng = Xoshiro(seed)
    elseif isnothing(rng)
        rng = default_rng()
    end
    if verbose
        println("Generating $n random ground stations")
    end
    gses = _normalized_stations(other_gses)
    seen = Set((gs[1], gs[2]) for gs in gses)

    generated = 0
    attempts = 0

    while generated < n && attempts < max_attempts
        attempts += 1

        # Uniform longitude and sine of latitude give uniform surface area.
        lat = acos(2 * rand(rng) - 1) - π / 2
        lon = π * (2 * rand(rng) - 1)

        coords = (lat, lon)
        if coords in seen || !_outside_min_distance(coords, gses, min_distance)
            continue
        end
        if force_land && !is_land(lat, lon)
            continue
        end
        push!(seen, coords)
        push!(gses, coords)
        generated += 1
    end

    if generated < n && verbose
        println("Attempt limit reached: generated $generated of $n random ground stations")
    end

    return gses
end

"""
    generate_equispaced_gses(n::Integer; fail_on_even=true)

Generate a symmetric Fibonacci lattice of approximately equispaced stations on a
sphere. Return `Vector{GS}` of `Float64` `(latitude, longitude)` tuples [rad].

`fail_on_even=true` requires odd `n`; when false, increase a positive even count
to the next odd integer. Zero returns `GS[]`. Throw `ArgumentError` for negative
counts and `ErrorException` for positive even counts with `fail_on_even=true`.

See also [`generate_random_gses`](@ref), [`generate_grid_gses`](@ref).
"""
function generate_equispaced_gses(n::Integer; fail_on_even::Bool=true)
    _validate_nonnegative("n", n)

    if n == 0
        return GS[]
    end
    if iseven(n) && fail_on_even
        error("Fibonacci lattice algorithm only works for odd n, got n=$n")
    elseif iseven(n)
        n += 1
    end

    gses = GS[]

    half_count = n ÷ 2
    golden_ratio = (1 + √5) / 2

    # Equal steps in sin(latitude) balance the shrinking circumference near the poles.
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

Return `Vector{GS}` with a `Float64` copy of `other_gses`, followed by staggered
latitude layers from equator toward poles. New points are latitude/longitude
tuples [rad]. Preserve existing heights [m], forms, order, and duplicates without
mutating inputs; skip new exact latitude/longitude duplicates.

`equatorial_distance_km::Integer` sets positive equatorial spacing [km].
`discount_func(latitude_rad)` adds a spacing adjustment [km] for each symmetric
layer pair. `force_land=true` filters new points only.

Throw `ArgumentError` for invalid base/adjusted spacing (nonreal, nonpositive,
nonfinite, or too small to advance latitude) or nonfinite converted coordinates.
"""
function generate_grid_gses(;
    equatorial_distance_km::Integer=400,
    discount_func=lat_rad -> 0,
    other_gses::Vector=[],
    force_land::Bool=false,
)
    _validate_nonnegative("equatorial_distance_km", equatorial_distance_km)

    if equatorial_distance_km == 0
        throw(ArgumentError("equatorial_distance_km must be positive"))
    end
    gses = _normalized_stations(other_gses)
    seen = Set((gs[1], gs[2]) for gs in gses)

    stations_per_layer = ceil(EQUATORIAL_CIRCUMFERENCE_KM / equatorial_distance_km)
    # Staggered rows use the equilateral-triangle height for north-south spacing.
    latitude_step_rad = SIN_60 * equatorial_distance_km / EQUATORIAL_CIRCUMFERENCE_KM * 2π
    latitude_rad = 0.0
    layer_stations = [
        (latitude_rad, 2π / stations_per_layer * gs - π) for
        gs in 0:(stations_per_layer - 1)
    ]
    for gs in layer_stations
        coords = _to_float64(gs)
        if !(coords in seen) && (!force_land || is_land(coords))
            push!(seen, coords)
            push!(gses, coords)
        end
    end

    while latitude_step_rad + latitude_rad < π / 2
        latitude_rad = latitude_rad + latitude_step_rad
        discount = discount_func(latitude_rad)
        if !(discount isa Real)
            throw(ArgumentError("discount_func must return a real spacing adjustment [km]"))
        end
        longitudinal_spacing_km = equatorial_distance_km + discount
        _validate_nonnegative("layer spacing", longitudinal_spacing_km)
        if longitudinal_spacing_km == 0
            throw(ArgumentError("layer spacing must be positive"))
        end
        stations_per_layer = ceil(
            EQUATORIAL_CIRCUMFERENCE_KM * cos(latitude_rad) / longitudinal_spacing_km
        )
        latitude_step_rad =
            SIN_60 * longitudinal_spacing_km / EQUATORIAL_CIRCUMFERENCE_KM * 2π
        if latitude_rad + latitude_step_rad <= latitude_rad
            throw(ArgumentError("layer spacing is too small to advance latitude"))
        end
        layer_stations = [
            (hemisphere * latitude_rad, 2π / stations_per_layer * gs - π) for
            gs in 0:(stations_per_layer - 1) for hemisphere in (-1, 1)
        ]
        for gs in layer_stations
            coords = _to_float64(gs)
            if !(coords in seen) && (!force_land || is_land(coords))
                push!(seen, coords)
                push!(gses, coords)
            end
        end
    end

    return gses
end

end
