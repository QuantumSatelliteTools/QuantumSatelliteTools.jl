"""
    Simulator

Time-stepped candidate-link construction and user-defined network evaluation.
"""
module Simulator

export build_optimized_constellation
export simulate

using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxBase: JD_J2000

using ..Types: Propagator, Node, Link, is_satellite, is_ground_station
using ..Helpers: _seconds_to_JD
using ..Helpers: validate_non_negative_finite
using ..FreespaceChannels: FreespaceChannel
using ..GenerateSatellites: generate_regular_array_TLEs
using ..LossCalculation: total_loss

"""
    build_optimized_constellation(; orbits=10)

Build SGP4 propagators for five fixed inclination families at 1000 km altitude.
Inclinations [deg] are `153.21`, `24.72`, `143.04`, `69.94`, and `149.05`, with
`45`, `37`, `15`, `1`, and `2` satellites per plane, respectively.

# Keywords

- `orbits::Integer`: Number of planes per family. Defaults to `10`.

# Returns

A `Vector{Propagator}` with `100 * orbits` elements for positive `orbits`, using
synthetic TLEs at epoch 2025-01-01. Nonpositive counts produce an empty vector.

# References

- [Constellation design](https://arxiv.org/abs/2603.02480).
"""
function build_optimized_constellation(; orbits::Integer=10)
    satellite_parameters = zip(
        deg2rad.([153.21, 24.72, 143.04, 69.94, 149.05]), [45, 37, 15, 1, 2]
    )

    propagators = Propagator[]

    for (inclination_rad, sats_per_orbit) in satellite_parameters
        tles = generate_regular_array_TLEs(;
            orbital_planes=orbits,
            sats_per_plane=sats_per_orbit,
            altitude_km=1000,
            inclination_rad,
        )

        append!(propagators, [Propagators.init(Val(:SGP4), tle) for tle in tles])
    end

    return propagators
end

"""
    create_link(node1::Node, node2::Node, pairwise_fns::Vector{<:Function}; kwargs...)

Evaluate pair predicates until an accepted pair yields a visible channel, then
return a new `Link`. Return `nothing` if no predicate succeeds or all accepted
channel constructions return `nothing`.

Each predicate receives `(node1, node2)` and returns a Boolean. Keywords are
forwarded to `FreespaceChannel`, which may mutate satellite propagators.
Endpoint objects are passed in their supplied order and must match a supported
channel constructor; predicates do not reorder them.
"""
function create_link(node1::Node, node2::Node, pairwise_fns::Vector{<:Function}; kwargs...)
    for pairwise_fn in pairwise_fns
        if pairwise_fn(node1, node2)
            channel = FreespaceChannel(node1.obj, node2.obj; kwargs...)
            if !isnothing(channel)
                return Link(node1, node2, channel)
            end
        end
    end
    return nothing
end

"""
    downlink_pairwise_fn(node1::Node, node2::Node)

Return whether the node labels identify one satellite and one ground station,
in either order. The node objects are not inspected or reordered.

See also [`intersat_pairwise_fn`](@ref).
"""
function downlink_pairwise_fn(node1::Node, node2::Node)
    return (is_satellite(node1) && is_ground_station(node2)) ||
        (is_ground_station(node1) && is_satellite(node2))
end

"""
    intersat_pairwise_fn(node1::Node, node2::Node)

Return whether both node labels identify satellites.

See also [`downlink_pairwise_fn`](@ref).
"""
function intersat_pairwise_fn(node1::Node, node2::Node)
    return is_satellite(node1) && is_satellite(node2)
end

"""
    default_evaluation_fn(links::Vector{Link})

Sum the individual link transmissivities `1 - total_loss(link.channel)`.
Return `0.0` for an empty vector. This metric does not perform network routing
or combine links into end-to-end paths.
"""
function default_evaluation_fn(links::Vector{Link})
    if isempty(links)
        return 0.0
    end
    return sum(1 - total_loss(link.channel) for link in links)
end

"""
    simulate_step(pairwise_fns::Vector{<:Function}, evaluation_fn::Function,
                  nodes::Vector{Node}, time::Real;
                  transmitter_diameter_m=0.6, receiver_diameter_m=0.6,
                  wavelength_nm=1550.0)

Evaluate every unordered node pair at absolute Julian date `time` [days].
Build visible links with [`create_link`](@ref), then return `evaluation_fn(links)`.

# Arguments

- `pairwise_fns`: Predicates `(node1, node2) -> Bool` selecting candidate pairs.
- `evaluation_fn`: Function receiving a `Vector{Link}`; its return value is unrestricted.
- `nodes`: Network nodes, paired in vector order with the earlier index first.

# Keywords

- `transmitter_diameter_m::Real`, `receiver_diameter_m::Real`: Telescope diameters
  [m], each defaulting to `0.6`.
- `wavelength_nm::Real`: Wavelength [nm], defaulting to `1550.0`.

Satellite propagation and ID allocation may mutate package and node state.

See also [`simulate`](@ref).
"""
function simulate_step(
    pairwise_fns::Vector{<:Function},
    evaluation_fn::Function,
    nodes::Vector{Node},
    time::Real;
    transmitter_diameter_m::Real=0.6,
    receiver_diameter_m::Real=0.6,
    wavelength_nm::Real=1550.0,
)
    links = Link[]
    for i in 1:length(nodes)
        for j in (i+1):length(nodes)
            link = create_link(
                nodes[i],
                nodes[j],
                pairwise_fns;
                time,
                transmitter_diameter_m,
                receiver_diameter_m,
                wavelength_nm,
            )
            if !isnothing(link)
                push!(links, link)
            end
        end
    end

    return evaluation_fn(links)
end

"""
    simulate(nodes::Vector{Node}, duration_s::Integer, step_s::Integer;
             epoch=JD_J2000, pairwise_fns=[downlink_pairwise_fn],
             evaluation_fn=default_evaluation_fn, transmitter_diameter_m=0.6,
             receiver_diameter_m=0.6, wavelength_nm=1550.0)

Simulate a network from `epoch` at elapsed times `0:step_s:duration_s` [s].
The initial epoch is included; the final duration is sampled only if it is a step
multiple. Print a progress line for each step and collect its evaluation result.

# Arguments

- `nodes`: Network nodes; their order determines endpoint order for pair construction.
- `duration_s`: Nonnegative simulation duration [s].
- `step_s`: Positive sampling interval [s].

# Keywords

- `epoch::Real`: Initial Julian date [days]. Defaults to `JD_J2000`.
- `pairwise_fns::Vector{<:Function}`: Candidate-pair predicates. Defaults to
  `[downlink_pairwise_fn]`.
- `evaluation_fn::Function`: Link-vector metric. Defaults to `default_evaluation_fn`.
- `transmitter_diameter_m::Real`, `receiver_diameter_m::Real`: Telescope diameters
  [m], each defaulting to `0.6`.
- `wavelength_nm::Real`: Wavelength [nm], defaulting to `1550.0`.

# Returns

A `Vector{Any}` containing one metric per sampled time. Satellite propagators are
mutated and new link IDs are allocated during evaluation.

# Throws

- `ArgumentError` for a negative duration, nonpositive step, non-finite epoch,
  or negative/non-finite telescope diameter or wavelength.

See also [`simulate_step`](@ref), [`create_link`](@ref).
"""
function simulate(
    nodes::Vector{Node},
    duration_s::Integer,
    step_s::Integer;
    epoch::Real=JD_J2000,
    pairwise_fns::Vector{<:Function}=[downlink_pairwise_fn],
    evaluation_fn::Function=default_evaluation_fn,
    transmitter_diameter_m::Real=0.6,
    receiver_diameter_m::Real=0.6,
    wavelength_nm::Real=1550.0,
)
    validate_non_negative_finite("duration_s", duration_s)
    validate_non_negative_finite("step_s", step_s)
    validate_non_negative_finite("transmitter_diameter_m", transmitter_diameter_m)
    validate_non_negative_finite("receiver_diameter_m", receiver_diameter_m)
    validate_non_negative_finite("wavelength_nm", wavelength_nm)
    if !isfinite(epoch)
        throw(ArgumentError("epoch must be finite, got $epoch"))
    end

    metrics = Any[]
    for t in 0.0:step_s:duration_s
        println("Simulating time step $t seconds...")
        push!(
            metrics,
            simulate_step(
                pairwise_fns,
                evaluation_fn,
                nodes,
                epoch + _seconds_to_JD(t);
                transmitter_diameter_m,
                receiver_diameter_m,
                wavelength_nm,
            ),
        )
    end

    return metrics
end

end
