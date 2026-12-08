```@meta
CurrentModule = QuantumSatelliteTools
```

# SatelliteCatalog

```@docs
QuantumSatelliteTools.SatelliteCatalog
```

```julia
using QuantumSatelliteTools.SatelliteCatalog

cache = CelesTrakCache()
tles = get_satellite_TLEs(cache, "gps-ops")  # Or an integer NORAD ID.
save_TLEs(cache, "gps-ops.tle", "gps-ops")
saved = get_satellite_TLEs("gps-ops.tle")
```

Getters return vectors, including empty results. They do not filter operational
status; use [Satellites](Satellites.md) for active selection. TLE queries support
IDs in `1:99999`; complete modern constellation coverage is not guaranteed.

The default disk cache is under the first Julia depot; pass a path to
`CelesTrakCache(path)` to choose another location. Directory checks occur at most
hourly; TLE downloads at most every two hours per query. SATCAT refreshes are
checked hourly. Failures are not retried within those intervals. When a refresh
fails, queries log a warning and return the previous snapshot, which may be out of
date; they throw only when no snapshot exists. Concurrent writers are unsupported.

Exports require the exact cached selector and never fetch data. Local path/IO
loaders validate complete snapshots and checksums. Exports include a JSON
provenance sidecar; path loading verifies its hash when present. Keep both files
for repeatable inputs and record the evaluation epoch separately.

## API

```@autodocs
Modules = [QuantumSatelliteTools.SatelliteCatalog]
Order = [:constant, :type, :function]
Private = false
```
