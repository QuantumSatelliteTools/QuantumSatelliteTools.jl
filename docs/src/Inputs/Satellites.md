```@meta
CurrentModule = QuantumSatelliteTools
```

# Satellites

```@docs
QuantumSatelliteTools.Satellites
```

## Synthetic constellations

```julia
using QuantumSatelliteTools.Satellites

satellites = generate_regular_array(;
    orbital_planes=4, sats_per_plane=8, altitude_km=550,
    inclination_rad=deg2rad(53.0),
)
```

Use `generate_regular_array_TLEs` for orbital elements instead of propagators.
Altitude is nonnegative integer kilometres; inclination is in `[0, π]` radians.
Elements use epoch 2025-01-01. Nonpositive counts produce empty arrays. Frozen
orbits may download a gravity model unless `gravity_model` is supplied.

## Active satellites

```julia
using QuantumSatelliteTools.SatelliteCatalog: CelesTrakCache

cache = CelesTrakCache()
satellites = get_active_satellites(cache, "gps-ops")
```

Select by CelesTrak group string or integer NORAD ID. Active getters retain SATCAT
operational payloads (`+`, `PAY`) and return fresh SGP4 propagators, or TLEs with
`get_active_satellite_TLEs`. Optional name/row filters narrow the selection.

For saved inputs, use
`get_active_satellites("snapshot.tle"; catalog_path="satcat.csv")`.
See [SatelliteCatalog](SatelliteCatalog.md) for queries, caching, and export.

## API

```@autodocs
Modules = [QuantumSatelliteTools.Satellites]
Order = [:constant, :type, :function]
Private = false
```
