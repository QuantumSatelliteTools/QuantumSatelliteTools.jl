```@meta
CurrentModule = QuantumSatelliteTools
```

# AstronomyGeometry

```@docs
QuantumSatelliteTools.AstronomyGeometry
```

```julia
using QuantumSatelliteTools.AstronomyGeometry

station = GS(deg2rad(42), deg2rad(-72), 100)
position_m = geodetic_to_ecef(station)
latitude_rad, longitude_rad, height_m = ecef_to_geodetic(position_m)
```

A ground station is a `GS`: latitude and longitude in radians and ellipsoidal
height in meters, zero by default. Functions that take a station also accept a
`(latitude, longitude[, height])` tuple or static vector and convert it with `GS`.

`geodetic_to_ecef` and `ecef_to_geodetic` are SatelliteToolbox's functions,
re-exported here. This package adds the `GS` method of `geodetic_to_ecef`, so both
names stay usable when SatelliteToolbox is loaded as well. SatelliteToolbox's own
methods take three numbers or a vector and do not check for nonfinite values.
The `Time` alias is public but not exported, because `Dates` exports the same name.

Geodetic angles are radians; Cartesian coordinates and ellipsoidal heights are
meters. Finite angles are used without normalization. ECI conversions assume TEME
input and produce PEF coordinates, omitting polar motion.

Supply `time` as a finite Julian date or `DateTime`. Propagator operations use
`eci_to_ecef!`, `eci_to_geodetic!`, and `sat_sat_distance!`. State/coordinate
conversions and TLE-based `sat_sat_distance` do not mutate inputs.

Satellite obstruction includes tangency along the connecting segment, with no
atmospheric margin. The infinite-line intersection function can also find
intersections beyond endpoints; coincident endpoints do not define a line.

## API

```@autodocs
Modules = [QuantumSatelliteTools.AstronomyGeometry]
Order = [:constant, :type, :function]
```
