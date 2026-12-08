"""
    Network

Network nodes, links, labels, and process-local identity.
"""
module Network

export NodeTypes, satellite, ground_station, NodeLabel, Node, Link
export is_satellite, is_ground_station

using ..Satellites: Propagator
using ..AstronomyGeometry: GS, InputGS
using ..FreespaceChannels: AbstractChannel

"""
    NodeTypes

Network node roles: `satellite = 0` and `ground_station = 1`, stored in
[`NodeLabel`](@ref).
"""
@enum NodeTypes begin
    satellite
    ground_station
end

"""
    NodeLabel(type::NodeTypes, tags::Set{Symbol}=Set{Symbol}())

Construct a node label with optional symbolic tags. Retain the supplied tag set
without copying; omitting `tags` creates a fresh set.
"""
struct NodeLabel
    type::NodeTypes
    tags::Set{Symbol}

    function NodeLabel(type::NodeTypes, tags::Set{Symbol}=Set{Symbol}())
        return new(type, tags)
    end
end

# Each closure owns an independent ID sequence starting at one.
function _make_id_counter()
    count = 0
    return () -> (count += 1)
end

# Independent process-local node ID sequence.
_next_node_id = _make_id_counter()

# Independent process-local link ID sequence.
_next_link_id = _make_id_counter()

"""
    Node(obj::Union{Propagator,GS,InputGS}, weight::Real, label::NodeLabel)

Construct a node with a process-local `id`, payload `obj`, `Float64` `weight`, and
`label`. A station payload is stored as a [`GS`](@ref); an [`InputGS`](@ref) tuple
or static vector is converted with `GS(obj)`. Retain propagator and label without
copying. Throw `ArgumentError` if the label role does not match the
satellite/station payload, or for nonfinite station coordinates.

IDs are independent of link IDs and do not provide cross-session identity.
Distinct constructions remain distinct under tag/propagator mutation.

See also [`NodeLabel`](@ref), [`Link`](@ref).
"""
struct Node
    id::Int
    obj::Union{Propagator,GS}
    weight::Float64
    label::NodeLabel

    function Node(obj::Union{Propagator,GS,InputGS}, weight::Real, label::NodeLabel)
        obj = obj isa Propagator ? obj : GS(obj)
        if (obj isa Propagator) != (label.type == satellite)
            throw(
                ArgumentError(
                    "node role must agree with its satellite or ground-station payload"
                ),
            )
        end
        return new(_next_node_id(), obj, Float64(weight), label)
    end
end

"""
    Link(node1::Node, node2::Node, channel::C) where {C<:AbstractChannel}

Construct a link with process-local `id`, ordered endpoints `node1`/`node2`, and
`channel::C`. Retain all objects without copying.

IDs are independent of node IDs and do not provide cross-session identity.
Distinct constructions remain distinct under endpoint mutation.

See also [`Node`](@ref), [`AbstractChannel`](@ref).
"""
struct Link{C<:AbstractChannel}
    id::Int
    node1::Node
    node2::Node
    channel::C

    function Link(node1::Node, node2::Node, channel::C) where {C<:AbstractChannel}
        return new{C}(_next_link_id(), node1, node2, channel)
    end
end

"""
    is_satellite(node::Node)

Return whether `node.label.type` is `satellite`. The stored object is not inspected.

See also [`is_ground_station`](@ref).
"""
function is_satellite(node::Node)
    return node.label.type == satellite
end

"""
    is_ground_station(node::Node)

Return whether `node.label.type` is `ground_station`. The stored object is not inspected.

See also [`is_satellite`](@ref).
"""
function is_ground_station(node::Node)
    return node.label.type == ground_station
end

end
