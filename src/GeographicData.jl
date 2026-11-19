"""
    GeographicData

Lazy, cached geographic datasets shared by ground-station lookup and optional plotting.
"""
module GeographicData

using GeoDatasets: landseamask

"""
    LandSeaMask(resolution::Char, grid::Real)

Construct a lazy GeoDatasets land-sea mask. `resolution` selects coastline detail
(`'c'`, `'l'`, `'i'`, `'h'`, or `'f'`); `grid` is the sampling interval [arcmin],
accepted by GeoDatasets as `1.25`, `2.5`, `5`, or `10`.

Construction performs no loading or parameter validation. Each instance owns a
cache and lock; its first data access loads the dataset and subsequent accesses
reuse it. Indexing, slicing, and destructuring expose the cached tuple components.

See also [`land_sea_mask`](@ref).
"""
struct LandSeaMask{T<:Real}
    resolution::Char
    grid::T
    data::Base.RefValue{Union{Nothing,Tuple}}
    lock::ReentrantLock
end

function LandSeaMask(resolution::Char, grid::Real)
    return LandSeaMask(
        resolution, grid, Ref{Union{Nothing,Tuple}}(nothing), ReentrantLock()
    )
end

"""
    land_sea_mask(mask::LandSeaMask)

Return the cached `(longitudes, latitudes, data)` tuple, loading it through
GeoDatasets on first use. Coordinate arrays are in [deg]; data is indexed by
longitude then latitude, with values `0` for ocean, `1` for land, and `2` for lake.

Access is protected by the mask's lock. The tuple components are shared without
copying; failed loads leave the cache empty and propagate the underlying error.
"""
function land_sea_mask(mask::LandSeaMask)
    return lock(mask.lock) do
        if mask.data[] === nothing
            mask.data[] = landseamask(; resolution=mask.resolution, grid=mask.grid)
        end
        return mask.data[]::Tuple
    end
end

Base.getindex(mask::LandSeaMask, index) = getindex(land_sea_mask(mask), index)
Base.firstindex(::LandSeaMask) = 1
Base.lastindex(::LandSeaMask) = 3
Base.length(::LandSeaMask) = 3
Base.iterate(mask::LandSeaMask, state...) = iterate(land_sea_mask(mask), state...)

end
