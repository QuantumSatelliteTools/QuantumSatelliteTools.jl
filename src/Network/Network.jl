"""
    Network

Network nodes, links, node types, and process-local identity.
"""
module Network

export Node, Link
export is_satellite, is_ground_station

using ..Satellites: Propagator
using ..AstronomyGeometry: GS, InputGS
using ..FreespaceChannels: AbstractChannel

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
    Node(obj::Union{Propagator,GS,InputGS};
         weight::Real=1, tags::Set{Symbol}=Set{Symbol}(), warn::Bool=true)

Construct a network node around the payload `obj`. The payload type is the node's
type parameter and decides what kind of node it is: a satellite is a
`Node{Propagator}` and a ground station is a `Node{GS}`, so methods can dispatch on
the kind of node. An [`InputGS`](@ref) tuple or static vector is converted with
`GS(obj)`.

# Keyword Arguments
- `weight`: relative importance of the node, a dimensionless multiplicative factor.
  A metric that uses it scales the node's contribution by `weight`, so a link counts
  in proportion to the product of its two node weights. The default `1` leaves a
  metric unchanged. Must be nonnegative. An infinite weight is accepted with a
  warning, because a metric that multiplies by it is `Inf`, or `NaN` where the
  other factor is zero.
- `tags`: symbolic labels for the caller's own use; the package does not read them.
  The supplied set is retained without copying; omitting it creates a fresh set.
- `warn`: whether to log the warning about an infinite weight. Pass `false` to
  silence it.

# Fields
- `id::Int`: process-local identifier, assigned in order of construction.
- `obj::P`: the satellite propagator or ground station.
- `weight::Float64`: relative importance.
- `tags::Set{Symbol}`: symbolic labels.

Retain the propagator without copying. Throw `ArgumentError` for a negative or
`NaN` weight, or for nonfinite station coordinates.

IDs are independent of link IDs and do not provide cross-session identity.
Distinct constructions remain distinct under tag/propagator mutation.

See also [`Link`](@ref).
"""
struct Node{P<:Union{Propagator,GS}}
    id::Int
    obj::P
    weight::Float64
    tags::Set{Symbol}

    function Node(
        obj::P; weight::Real=1, tags::Set{Symbol}=Set{Symbol}(), warn::Bool=true
    ) where {P<:Union{Propagator,GS}}
        weight = Float64(weight)
        if isnan(weight) || weight < 0
            throw(ArgumentError("node weight must be nonnegative, got $weight"))
        end
        # Test the stored value, so that overflow during conversion warns too.
        if isinf(weight) && warn
            @warn "Node weight is infinite: a metric that multiplies by it is Inf, or " *
                "NaN where the other factor is zero. Pass `warn=false` to silence this."
        end
        return new{P}(_next_node_id(), obj, weight, tags)
    end
end

function Node(obj::InputGS; kwargs...)
    return Node(GS(obj); kwargs...)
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

# The payload type parameter tells a satellite from a ground station.

"""
    is_satellite(node::Node)

Return whether `node` is a satellite, that is, a `Node{Propagator}`.

See also [`is_ground_station`](@ref).
"""
function is_satellite(node::Node)
    return node isa Node{Propagator}
end

"""
    is_ground_station(node::Node)

Return whether `node` is a ground station, that is, a `Node{GS}`.

See also [`is_satellite`](@ref).
"""
function is_ground_station(node::Node)
    return node isa Node{GS}
end

end
