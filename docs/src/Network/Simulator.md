```@meta
CurrentModule = QuantumSatelliteTools
```

# Simulator

```@docs
QuantumSatelliteTools.Simulator
```

This example reads the epoch with `Propagators.epoch` from `SatelliteToolboxPropagators`. Add that package to your environment with `Pkg.add("SatelliteToolboxPropagators")`.

```julia
using SatelliteToolboxPropagators: Propagators
using QuantumSatelliteTools.Network
using QuantumSatelliteTools.GroundStations: generate_equispaced_gses
using QuantumSatelliteTools.Satellites: generate_regular_array
using QuantumSatelliteTools.Simulator: simulate!

satellites = generate_regular_array(; orbital_planes=1, sats_per_plane=2)
epoch = Propagators.epoch(first(satellites))
stations = generate_equispaced_gses(3)
nodes = [Node.(satellites); Node.(stations)]
metrics = simulate!(nodes, 120, 60; epoch)
```

`epoch` is a positive finite Julian date. Duration and step use seconds; samples
follow `0:step_s:duration_s`, including time zero. Each sample returns one metric;
the default sums link transmission probabilities, each multiplied by the weights
of its two nodes, without routing.

Use `pairwise_fns` to select node pairs and `evaluation_fn(links)` for a custom
metric. Predicates must return Bool. `progress=true` prints sampling progress.
Propagation mutates satellite state; use fresh propagators for independent runs.

A predicate can be a set of methods on the node types, as the built-in
`downlink_pairwise_fn` is. This example links satellites only to stations tagged `:hub`:

```julia
using QuantumSatelliteTools.AstronomyGeometry: GS
using QuantumSatelliteTools.Satellites: Propagator

hub_downlink(::Node, ::Node) = false
hub_downlink(satellite::Node{Propagator}, station::Node{GS}) = :hub in station.tags
hub_downlink(station::Node{GS}, satellite::Node{Propagator}) = :hub in station.tags

metrics = simulate!(nodes, 120, 60; epoch, pairwise_fns=[hub_downlink])
```

## API

```@autodocs
Modules = [QuantumSatelliteTools.Simulator]
Order = [:constant, :type, :function]
```
