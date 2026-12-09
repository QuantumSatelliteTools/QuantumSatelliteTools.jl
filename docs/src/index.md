```@meta
CurrentModule = QuantumSatelliteTools
```

# QuantumSatelliteTools

```@docs
QuantumSatelliteTools
```

## Installation

Requires Julia 1.12 or later.

```julia
using Pkg
Pkg.add(url="https://github.com/QuantumSatelliteTools/QuantumSatelliteTools.jl")
```

## Usage

Import functions from the module that provides them:

```julia
using QuantumSatelliteTools.GroundStations: generate_equispaced_gses
using QuantumSatelliteTools.AstronomyGeometry: gs_gs_distance

stations = generate_equispaced_gses(9)
distance_m = gs_gs_distance(stations[1], stations[2])
```

| Module | Purpose |
| --- | --- |
| [AstronomyGeometry](Physics/AstronomyGeometry.md) | Coordinates, distances, Earth obstruction, and illumination |
| [FreespaceChannels](Physics/FreespaceChannels.md) | Optical channels from endpoint geometry |
| [LossCalculation](Physics/LossCalculation.md) | Optical losses and probability conversions |
| [GroundStations](Inputs/GroundStations.md) | Station generation and land lookup |
| [Satellites](Inputs/Satellites.md) | Synthetic constellations and active satellites |
| [SatelliteCatalog](Inputs/SatelliteCatalog.md) | CelesTrak queries, caching, and saved TLEs |
| [Network](Network/Network.md) | Nodes and links |
| [Simulator](Network/Simulator.md) | Time-stepped network evaluation |

Geographic angles use radians and distances use meters unless explicitly named
otherwise. Time-dependent geometry requires a Julian date or `DateTime`.
Functions ending in `!` mutate their arguments; geometry-based channel
constructors also advance supplied propagators. Names beginning with `_` are internal.

See `scripts/demo.jl` for a complete constellation comparison.

## Optional plotting

Install `PyPlot` and `PyCall`, with Matplotlib in PyCall's Python environment:

```julia
using Pkg
Pkg.add(["PyPlot", "PyCall"])

using QuantumSatelliteTools, PyPlot, PyCall
plotting = Base.get_extension(QuantumSatelliteTools, :QuantumSatelliteToolsPyPlotExt)
plotting.plot_gses([(0.0, 0.0)])
```

`plot_gs_selections` additionally requires Cartopy. Core calculations do not
require Python. Geographic data may download on first use.
