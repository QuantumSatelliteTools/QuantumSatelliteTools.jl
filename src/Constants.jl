"""
    Constants

Physical and numerical constants, plus the lazy `LAND_SEA_MASK` dataset handle.
"""
module Constants

export AU_M
export SEMIMAJOR_RADIUS, SEMIMINOR_RADIUS
export EQUATORIAL_CIRCUMFERENCE_KM
export EARTH_MASS_KG
export G
export SECONDS_PER_DAY
export SIN_60
export LAND_SEA_MASK

using ..GeographicData: LandSeaMask

"""
    AU_M

Astronomical unit [m].
"""
const AU_M = 1.495978707e11

"""
    SEMIMAJOR_RADIUS

Adopted Earth equatorial semiaxis [m], used by the geometric models.
"""
const SEMIMAJOR_RADIUS = 6378137.0

"""
    SEMIMINOR_RADIUS

Adopted Earth polar semiaxis [m], used by the geometric models.
"""
const SEMIMINOR_RADIUS = 6356752.3142

"""
    EARTH_MASS_KG

Adopted Earth mass [kg], used to generate synthetic orbital mean motions.
"""
const EARTH_MASS_KG = 5.9722e24

"""
    EQUATORIAL_CIRCUMFERENCE_KM

Earth equatorial circumference [km], computed from `SEMIMAJOR_RADIUS`.
"""
const EQUATORIAL_CIRCUMFERENCE_KM = 2π * SEMIMAJOR_RADIUS / 1000

"""
    G

Newtonian gravitational constant [m³ kg⁻¹ s⁻²].
"""
const G = 6.6743e-11

"""
    SECONDS_PER_DAY

Number of seconds in a nominal 24-hour day, used for Julian-date intervals.
"""
const SECONDS_PER_DAY = 60 * 60 * 24

"""
    SIN_60

Dimensionless value of `sin(π / 3)`, used for staggered ground-station grids.
"""
const SIN_60 = √3 / 2

"""
    LAND_SEA_MASK

Lazy land-sea mask with full coastline resolution and a 1.25-arcminute grid.
GeoDatasets loads and caches the data on first indexing or iteration.

The tuple-like interface yields `(longitudes, latitudes, data)`, with angles [deg]
and `data[longitude_index, latitude_index]` equal to `0` for ocean, `1` for land,
or `2` for lake. Indexing, slicing, and destructuring reuse the cached components.
"""
const LAND_SEA_MASK = LandSeaMask('f', 1.25)

end
