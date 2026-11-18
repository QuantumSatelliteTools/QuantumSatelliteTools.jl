"""
    _parse_lat_lon(lat_str::AbstractString, lng_str::AbstractString)

Parse latitude and longitude strings [deg] and return a two-element `Float64`
tuple [rad]. Finiteness and geographic angle ranges are not checked.

# Throws

- `ArgumentError` if either string cannot be parsed as `Float64`.
"""
function _parse_lat_lon(lat_str::AbstractString, lng_str::AbstractString)
    return (deg2rad(parse(Float64, lat_str)), deg2rad(parse(Float64, lng_str)))
end

"""
    is_duplicate(new_gs::InputGS, gses::Vector; atol=1e-2)

Return whether `new_gs` approximately matches any station in `gses` after
conversion to `Float64`. Compare components with absolute tolerance `atol`, using
[rad] for angles and [m] for height. If either station omits height, compare only
the first two components. Input finiteness is not checked.
"""
function is_duplicate(new_gs::InputGS, gses::Vector; atol=1e-2)
    new_coords = _to_float64(new_gs)

    for gs in gses
        gs_coords = _to_float64(gs)
        min_dim = min(length(new_coords), length(gs_coords))

        if all(isapprox.(new_coords[1:min_dim], gs_coords[1:min_dim]; atol=atol))
            return true
        end
    end

    return false
end

"""
    is_land(lat::Real, lon::Real, args...)
    is_land(coords::InputGS)

Return whether the nearest land-mask grid point is classified as land.
Ocean and lake cells return `false`. The mask is loaded lazily and cached.

# Arguments

- `lat`, `lon`: Latitude in `[-π/2, π/2]` and longitude in `[-π, π]` [rad].
  Both are converted to `Float64` before lookup.
- `coords`: Two- or three-element coordinate tuple or static vector.
  Height and any extra positional arguments are ignored.

# Throws

- `ArgumentError` if latitude or longitude is non-finite after conversion.
- `BoundsError` if the computed mask indices fall outside the geographic grid.
"""
function is_land(lat::Real, lon::Real, args...)
    lat, lon = _to_float64(lat, lon)
    validate_coordinates((lat, lon))

    mask = land_sea_mask(LAND_SEA_MASK)

    # Map geographic radians to the nearest mask cell.
    lat_idx = round(Int, (lat + π/2) / π * (length(mask[2]) - 1) + 1)
    lon_idx = round(Int, (lon + π) / 2π * (length(mask[1]) - 1) + 1)

    return mask[3][lon_idx, lat_idx] == 1
end

function is_land(coords::InputGS)
    return is_land(coords[1], coords[2])
end
