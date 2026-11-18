```@meta
CurrentModule = QuantumSatelliteTools
```

# QuantumSatelliteTools

**QuantumSatelliteTools.jl** is a Julia package for modeling and simulating quantum communication scenarios involving satellites. It provides geometric, orbital, and optical loss tools for analyzing quantum link performance, visibility, and channel quality between satellite and ground nodes.

It makes heavy usage of [SatelliteToolbox.jl](https://github.com/JuliaSpace/SatelliteToolbox.jl), and familiarity with that package is necessary for most usage (i.e. for creating satellite propagator objects).

## Features

- Ground station and satellite geometry utilities (ECEF/ECI conversions, ellipsoid intersections)
- Optical line-of-sight calculations including atmospheric loss modeling
- Satellite visibility, and sun interference tracking

## Getting Started

With Julia 1.12 or later, install the package from its repository:
```julia
using Pkg
Pkg.add(url="https://github.com/abpw/QuantumSatelliteTools.jl")
```

**QuantumSatelliteTools.jl** contains several namespaces that each provide their own functionality. See their documentation linked below on use.

## Coordinate conventions

Geodetic latitude and longitude are in radians; ellipsoidal height and Cartesian
coordinates are in metres. The conversion functions in `AstronomyGeometry` are
package-owned wrappers around SatelliteToolboxTransformations. When using both
packages, import the desired functions explicitly or qualify their names.

ECI conversions, satellite distances, and geometry-based channel construction
require an explicit `time` keyword as a Julian date or `DateTime`, including when
supplying a state vector or propagator. ECI conversions assume TEME input and
produce PEF coordinates; see the function docstrings for details.

## Optional plotting

Install PyPlot in your environment and load it to enable `VisualizeMap`:

```julia
using Pkg
Pkg.add("PyPlot")
```

```julia
using QuantumSatelliteTools
using PyPlot
using QuantumSatelliteTools.VisualizeMap: plot_gses

plot_gses([(0.0, 0.0)])
```

Selection maps additionally require Cartopy in PyCall's Python environment.
Core calculations do not load Python or plotting libraries. Land-sea masks are
loaded and cached when first needed by land classification or map plotting.

## Index

```@index
Pages   = ["AstronomyGeometry.md", "GenerateGroundStations.md", "GenerateSatellites.md", "FreespaceChannels.md", "LossCalculation.md"]
Modules = []
```
