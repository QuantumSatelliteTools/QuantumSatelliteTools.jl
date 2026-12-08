# Validate nonnegative counts and distances at station-generation boundaries.
function _validate_nonnegative(name::AbstractString, value::Real)
    if value < 0 || !isfinite(value)
        throw(ArgumentError("$name must be finite and nonnegative, got $value"))
    end
    return nothing
end

"""
    _normalized_stations(stations)

Return a new `Vector{GS}` holding `GS(station)` for each station, preserving order,
heights, and units. Throw `ArgumentError` for nonfinite converted values.
"""
function _normalized_stations(stations)
    return GS[GS(gs) for gs in stations]
end

# Accept an unspecified limit or a finite nonnegative integer-valued count.
function _validate_limit(name, value)
    if isnothing(value)
        return nothing
    end
    if !isfinite(value) || value < 0 || !isinteger(value)
        throw(ArgumentError("$name must be a finite nonnegative integer count"))
    end
    return nothing
end

# Inputs are validated; min_distance is in kilometers, coordinates in radians/meters.
function _outside_min_distance(station::GS, stations, min_distance)
    if min_distance == 0
        return true
    end
    min_distance_m = float(min_distance) * 1000
    return all(gs -> gs_gs_distance(station, gs) >= min_distance_m, stations)
end

# Parse degree strings as Float64 radians; coordinate validation is separate.
function _parse_lat_lon(lat_str::AbstractString, lng_str::AbstractString)
    return (deg2rad(parse(Float64, lat_str)), deg2rad(parse(Float64, lng_str)))
end

"""
    is_duplicate(new_gs::Union{GS,InputGS}, gses::Vector; atol=1e-2)

Return whether `new_gs` approximately matches any station in `gses` after
conversion to `Float64`. Compare components with absolute tolerance `atol`, using
[rad] for angles and [m] for height. If either station is a two-element tuple or
static vector, compare only latitude and longitude; a `GS` always has a height.
Finiteness of tuples and static vectors is not checked. Generator duplicate
checks use exact latitude/longitude pairs independently of this tolerance.
"""
function is_duplicate(new_gs::Union{GS,InputGS}, gses::Vector; atol=1e-2)
    new_coords = _coordinate_tuple(new_gs)

    for gs in gses
        gs_coords = _coordinate_tuple(gs)
        min_dim = min(length(new_coords), length(gs_coords))

        if all(isapprox.(new_coords[1:min_dim], gs_coords[1:min_dim]; atol=atol))
            return true
        end
    end

    return false
end

# Station components as `Float64`: three for a `GS`, two or three otherwise.
function _coordinate_tuple(gs::GS)
    return (gs.latitude_rad, gs.longitude_rad, gs.height_m)
end

function _coordinate_tuple(coords::InputGS)
    return Tuple(_to_float64(coords))
end

"""
    is_land(lat::Real, lon::Real, args...)
    is_land(gs::Union{GS,InputGS})

Return whether the nearest mask cell is land; ocean and lake return `false`.
The mask is loaded lazily and cached. Supply latitude in `[-π/2, π/2]` and
longitude in `[-π, π]` [rad], separately, as a `GS`, or as a tuple/static vector.
Height and extra positional arguments are ignored.

Convert angles to `Float64`; throw `ArgumentError` for nonfinite converted values
and `BoundsError` for indices outside the geographic grid.
"""
function is_land(lat::Real, lon::Real, args...)
    lat, lon = _to_float64(lat, lon)
    validate_coordinates((lat, lon))

    mask = land_sea_mask(LAND_SEA_MASK)

    # Map geographic radians to the nearest mask cell.
    lat_idx = round(Int, (lat + π / 2) / π * (length(mask[2]) - 1) + 1)
    lon_idx = round(Int, (lon + π) / 2π * (length(mask[1]) - 1) + 1)

    return mask[3][lon_idx, lat_idx] == 1
end

function is_land(coords::InputGS)
    return is_land(coords[1], coords[2])
end

function is_land(gs::GS)
    return is_land(gs.latitude_rad, gs.longitude_rad)
end
