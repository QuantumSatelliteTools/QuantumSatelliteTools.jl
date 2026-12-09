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

first_station = Node((0.0, 0.0))
second_station = Node((0.0, 0.1); weight=2, tags=Set([:hub]))
link = Link(first_station, second_station, FreespaceChannel(1000, 0))
```

Node payloads are `GS` stations or SGP4 propagators, and the payload type is the
node's type: a ground station is a `Node{GS}` and a satellite is a
`Node{Propagator}`. Station tuples are converted to `GS`. A vector holding both
kinds has element type `Node`; start from `Node[]` when filling one with `push!`,
because a vector built from satellites alone cannot take ground stations.

`weight` is a node's relative importance, a multiplicative factor that defaults
to $1$. `tags` are symbols for your own bookkeeping. Nodes and links retain
propagators, tag sets, and channels without copying. Tags and
propagators are shared, and generated IDs are local to the Julia process.
See [Simulator](Simulator.md) for network evaluation.

## API

```@autodocs
Modules = [QuantumSatelliteTools.Network]
Order = [:constant, :type, :function]
Private = false
```
