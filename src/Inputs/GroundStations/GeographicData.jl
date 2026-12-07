"""
    GeographicData

Lazy, cached geographic datasets shared by ground-station lookup and optional plotting.
"""
module GeographicData

using GeoDatasets: landseamask

"""
    LandSeaMask(resolution::Char, grid::Real)

Construct a lazy GeoDatasets mask. `resolution` selects coastline detail (`'c'`,
`'l'`, `'i'`, `'h'`, `'f'`); `grid` is the sampling interval [arcmin], supported
as `1.25`, `2.5`, `5`, or `10`.

Construction does not load or validate data. First access loads under a per-mask
lock; indexing/iteration then share cached components without copying.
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
    LAND_SEA_MASK

Lazy full-resolution land-sea mask sampled at 1.25 arcmin. First indexing/iteration
loads through GeoDatasets; subsequent access shares the cached
`(longitudes, latitudes, data)` tuple. Angles use [deg]; data is indexed by longitude
then latitude with values `0` (ocean), `1` (land), and `2` (lake).
"""
const LAND_SEA_MASK = LandSeaMask('f', 1.25)

"""
    land_sea_mask(mask::LandSeaMask)

Return cached `(longitudes, latitudes, data)`, loading through GeoDatasets on first
use under the mask's lock. Coordinates use [deg]; data is indexed by longitude
then latitude with values `0` (ocean), `1` (land), and `2` (lake).

Share components without copying. Load errors propagate and leave the cache empty.
"""
function land_sea_mask(mask::LandSeaMask)
    return lock(mask.lock) do
        if mask.data[] === nothing
            mask.data[] = landseamask(; resolution=mask.resolution, grid=mask.grid)
        end
        return mask.data[]::Tuple
    end
end

function Base.getindex(mask::LandSeaMask, index)
    return getindex(land_sea_mask(mask), index)
end

function Base.firstindex(::LandSeaMask)
    return 1
end

function Base.lastindex(::LandSeaMask)
    return 3
end

function Base.length(::LandSeaMask)
    return 3
end

function Base.iterate(mask::LandSeaMask, state...)
    return iterate(land_sea_mask(mask), state...)
end

end
