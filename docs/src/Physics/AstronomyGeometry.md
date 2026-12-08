```@meta
CurrentModule = QuantumSatelliteTools
```

# AstronomyGeometry

```@docs
QuantumSatelliteTools.AstronomyGeometry
```

```julia
using QuantumSatelliteTools.AstronomyGeometry: geodetic_to_ecef, ecef_to_geodetic

position_m = geodetic_to_ecef((deg2rad(42), deg2rad(-72), 100))
latitude, longitude, height_m = ecef_to_geodetic(position_m)
```

`geodetic_to_ecef`, `ecef_to_geodetic`, and the `Time` alias are public but not
exported, because SatelliteToolbox and `Dates` export the same names. Import them
explicitly, as above, or qualify them with the module name.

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
