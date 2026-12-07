```@meta
CurrentModule = QuantumSatelliteTools
```

# Simulator

```@docs
QuantumSatelliteTools.Simulator
```

```julia
using SatelliteToolboxPropagators: Propagators
using QuantumSatelliteTools.Network
using QuantumSatelliteTools.GroundStations: generate_equispaced_gses
using QuantumSatelliteTools.Satellites: generate_regular_array
using QuantumSatelliteTools.Simulator: simulate!

satellites = generate_regular_array(; orbital_planes=1, sats_per_plane=2)
epoch = Propagators.epoch(first(satellites))
nodes = [Node(sat, 1, NodeLabel(satellite)) for sat in satellites]
append!(nodes, [Node(gs, 1, NodeLabel(ground_station))
               for gs in generate_equispaced_gses(3)])
metrics = simulate!(nodes, 120, 60; epoch)
```

`epoch` is a positive finite Julian date. Duration and step use seconds; samples
follow `0:step_s:duration_s`, including time zero. Each sample returns one metric;
the default sums link transmission probabilities, without routing.

Use `pairwise_fns` to select node pairs and `evaluation_fn(links)` for a custom
metric. Predicates must return Bool. `progress=true` prints sampling progress.
Propagation mutates satellite state; use fresh propagators for independent runs.

## API

```@autodocs
Modules = [QuantumSatelliteTools.Simulator]
Order = [:constant, :type, :function]
```
