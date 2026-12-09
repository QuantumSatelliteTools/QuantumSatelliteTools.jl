```@meta
CurrentModule = QuantumSatelliteTools
```

# Network

```@docs
QuantumSatelliteTools.Network
```

```julia
using QuantumSatelliteTools.Network
using QuantumSatelliteTools.FreespaceChannels: FreespaceChannel

first_station = Node((0.0, 0.0), 1, NodeLabel(ground_station))
second_station = Node((0.0, 0.1), 1, NodeLabel(ground_station))
link = Link(first_station, second_station, FreespaceChannel(1000, 0))
```

Node payloads are `GS` stations or SGP4 propagators; labels must match
the payload. Station tuples are converted to `GS`. Nodes and links retain
propagators, labels, and channels without copying. Tags and
propagators are shared, and generated IDs are local to the Julia process.
See [Simulator](Simulator.md) for network evaluation.

## API

```@autodocs
Modules = [QuantumSatelliteTools.Network]
Order = [:constant, :type, :function]
Private = false
```
