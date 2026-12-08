```@meta
CurrentModule = QuantumSatelliteTools
```

# FreespaceChannels

```@docs
QuantumSatelliteTools.FreespaceChannels
```

```julia
using QuantumSatelliteTools.FreespaceChannels

channel = FreespaceChannel(500_000, deg2rad(30); wavelength_nm=1550)
# With a propagator and station coordinates:
# channel = FreespaceChannel(satellite, station; time=epoch)
```

Geometry-based construction advances supplied propagators and returns `nothing`
when visibility or Earth obstruction prevents a link. The first endpoint transmits;
the second receives. Reversing endpoints does not swap optical keyword values.

Distances and telescope diameters use meters, elevation uses radians, and
wavelength uses nanometers. Numeric fields are stored as Float64; diameters and
wavelength must be positive. The atmospheric height parameter is the lower
endpoint height, not the minimum height along the segment.

## API

```@autodocs
Modules = [QuantumSatelliteTools.FreespaceChannels]
Order = [:constant, :type, :function]
```
