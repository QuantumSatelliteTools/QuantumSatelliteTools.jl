```@meta
CurrentModule = QuantumSatelliteTools
```

# GroundStations

```@docs
QuantumSatelliteTools.GroundStations
```

```julia
using QuantumSatelliteTools.GroundStations

cities = generate_population_center_gses(10)
random_stations = generate_random_gses(10; seed=42)
grid = generate_grid_gses(; equatorial_distance_km=400, force_land=true)
```

Generators return Float64 `(latitude, longitude)` pairs in radians. Supplied
stations are copied first, retaining optional height [m] and container shape.
For population/random generation, `n` counts new stations. New exact coordinate
duplicates are skipped; existing duplicates remain. Spacing uses kilometres.

Random generation accepts an RNG or integer seed. Row/attempt limits can produce
partial results. Fibonacci generation requires an odd positive count by default;
zero returns an empty vector.

## Geographic data

```@docs
QuantumSatelliteTools.GeographicData
```

Population selection follows `data/worldcities.csv` order; its source and license
are recorded in `data/README.md`. Land masks come from GeoDatasets and load lazily,
possibly downloading on first use. `is_land` excludes ocean and lakes. Mask arrays
use degree coordinates and `[longitude_index, latitude_index]` indexing.

## API

```@autodocs
Modules = [QuantumSatelliteTools.GroundStations]
Order = [:constant, :type, :function]
```
