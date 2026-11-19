using SatelliteToolboxPropagators: OrbitPropagatorSgp4

"""
    Propagator

Alias for `OrbitPropagatorSgp4{Float64,Float64}`, the concrete SGP4 propagator type
stored in [`Node`](@ref).
"""
const Propagator = OrbitPropagatorSgp4{Float64,Float64}

"""
    NodeTypes

Enum identifying a network node's role: `satellite = 0` or `ground_station = 1`.
The role is supplied through [`NodeLabel`](@ref).
"""
@enum NodeTypes begin
    satellite
    ground_station
end

"""
    NodeLabel(type::NodeTypes, tags::Set{Symbol}=Set{Symbol}())

Construct a node label with a role and optional tags, such as `:aux`.

# Fields

- `type::NodeTypes`: Satellite or ground-station role.
- `tags::Set{Symbol}`: Mutable tag set, stored without copying. Each omitted
  `tags` argument creates a fresh empty set.
"""
struct NodeLabel
    type::NodeTypes
    tags::Set{Symbol}

    NodeLabel(type::NodeTypes, tags::Set{Symbol}=Set{Symbol}()) = new(type, tags)
end

"""
    _make_id_counter()

Return a closure that produces consecutive integer IDs starting at one.
Each closure owns an independent counter.
"""
function _make_id_counter()
    count = 0
    return () -> (count += 1)
end

"""
    _next_node_id()

Return the next ID in the package-wide node sequence, independently of link IDs.
"""
_next_node_id = _make_id_counter()

"""
    _next_link_id()

Return the next ID in the package-wide link sequence, independently of node IDs.
"""
_next_link_id = _make_id_counter()

"""
    Node(obj::Union{Propagator,GS}, weight::Real, label::NodeLabel)

Construct a network node, assign its next node ID, and convert `weight` to
`Float64`. The supplied object and label are stored without copying.

# Fields

- `id::Int`: Automatically assigned node ID.
- `obj::Union{Propagator,GS}`: Satellite propagator or ground-station coordinates.
- `weight::Float64`: Application-defined node weight.
- `label::NodeLabel`: Role and tags. The constructor does not infer the role
  from `obj` or validate their agreement.

See also [`Link`](@ref), [`is_satellite`](@ref), [`is_ground_station`](@ref).
"""
struct Node
    id::Int
    obj::Union{Propagator,GS}
    weight::Float64
    label::NodeLabel

    function Node(obj::Union{Propagator,GS}, weight::Real, label::NodeLabel)
        return new(_next_node_id(), obj, Float64(weight), label)
    end
end

"""
    Link(node1::Node, node2::Node, channel::C) where {C<:AbstractChannel}

Construct a communication link and assign its next link ID. Endpoint order is
retained, and the endpoints and channel are stored without copying.

# Fields

- `id::Int`: Automatically assigned link ID, from a sequence independent of nodes.
- `node1::Node`, `node2::Node`: Link endpoints.
- `channel::C`: Channel model; its concrete type is the parameter of `Link{C}`.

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
