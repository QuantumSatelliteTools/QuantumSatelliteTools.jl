"""
    Simulator

Time-stepped candidate-link construction and user-defined network evaluation.
"""
module Simulator

export simulate!

using ..AstronomyGeometry: _seconds_to_JD
using ..FreespaceChannels: FreespaceChannel
using ..LossCalculation: total_loss_prob
using ..Network: Node, Link, is_satellite, is_ground_station

"""
    create_link!(node1::Node, node2::Node, pairwise_fns::AbstractVector; kwargs...)

Return the first `Link` whose pair predicate accepts the endpoints and whose
channel is visible, or `nothing` if none succeeds. Preserve endpoint order.
Predicates `(node1, node2)` must return `Bool`; otherwise throw `ArgumentError`.
No channel model connects two ground stations, so a predicate that accepts such a
pair also throws `ArgumentError`.
Forward keywords to `FreespaceChannel`, which may mutate satellite propagators.
Callback exceptions propagate.
"""
function create_link!(node1::Node, node2::Node, pairwise_fns::AbstractVector; kwargs...)
    for pairwise_fn in pairwise_fns
        accepted = pairwise_fn(node1, node2)
        if !(accepted isa Bool)
            throw(
                ArgumentError("pair predicates must return Bool, got $(typeof(accepted))")
            )
        end
        if accepted
            if is_ground_station(node1) && is_ground_station(node2)
                throw(
                    ArgumentError(
                        "pair predicates must reject two ground stations, but one " *
                        "accepted nodes $(node1.id) and $(node2.id); no channel model " *
                        "connects ground stations",
                    ),
                )
            end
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
    default_evaluation_fn(links::AbstractVector{<:Link})

Sum the individual link transmissivities `1 - total_loss_prob(link.channel)`.
Return `0.0` for an empty vector. This metric does not perform network routing
or combine links into end-to-end paths. Accept any vector of links, including a
concretely typed one such as `Vector{Link{FreespaceChannel}}`.
"""
function default_evaluation_fn(links::AbstractVector{<:Link})
    if isempty(links)
        return 0.0
    end
    return sum(1 - total_loss_prob(link.channel) for link in links)
end

"""
    simulate_step!(pairwise_fns::AbstractVector, evaluation_fn,
                  nodes::Vector{Node}, time::Real;
                  transmitter_diameter_m=0.6, receiver_diameter_m=0.6,
                  wavelength_nm=1550.0)

Evaluate unordered node pairs at Julian date `time` [days] in vector order.
Return `evaluation_fn(links)`, with no restriction on its result type.
`pairwise_fns` contains predicates `(node1, node2) -> Bool`.

Telescope diameters use [m]; wavelength uses [nm]. Mutate satellite propagators
and allocate link IDs. See also [`simulate!`](@ref).
"""
function simulate_step!(
    pairwise_fns::AbstractVector,
    evaluation_fn,
    nodes::Vector{Node},
    time::Real;
    transmitter_diameter_m::Real=0.6,
    receiver_diameter_m::Real=0.6,
    wavelength_nm::Real=1550.0,
)
    links = Link[]
    for i in 1:length(nodes)
        for j in (i + 1):length(nodes)
            link = create_link!(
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
    simulate!(nodes::Vector{Node}, duration_s::Real, step_s::Real;
             epoch, pairwise_fns=[downlink_pairwise_fn],
             evaluation_fn=default_evaluation_fn, transmitter_diameter_m=0.6,
             receiver_diameter_m=0.6, wavelength_nm=1550.0, progress=false)

Return `Vector{Any}` containing one `evaluation_fn(links)` result per sample at
`0:step_s:duration_s` [s], starting from Julian date `epoch` [days]. Zero duration
produces one sample; the final duration is included only at a step multiple.

Predicates `(node1, node2)` in `pairwise_fns` must return `Bool` and must reject
pairs of ground stations; pair order follows the node vector.
`evaluation_fn` accepts any result type; its default sums link transmissivities.
Telescope diameters use [m]; wavelength uses [nm]. `progress=true` prints samples.

Mutate satellite propagators and allocate link IDs. Use fresh propagators for
independent runs. Throw `ArgumentError` for nonfinite parameters, negative duration,
nonpositive step/epoch/diameters/wavelength, invalid callbacks, or a predicate that
accepts two ground stations. Callback exceptions propagate.
"""
function simulate!(
    nodes::Vector{Node},
    duration_s::Real,
    step_s::Real;
    epoch::Real,
    pairwise_fns::AbstractVector=[downlink_pairwise_fn],
    evaluation_fn=default_evaluation_fn,
    transmitter_diameter_m::Real=0.6,
    receiver_diameter_m::Real=0.6,
    wavelength_nm::Real=1550.0,
    progress::Bool=false,
)
    _validate_simulation_args(
        duration_s,
        step_s,
        epoch,
        pairwise_fns,
        evaluation_fn,
        transmitter_diameter_m,
        receiver_diameter_m,
        wavelength_nm,
    )

    metrics = Any[]
    for t in 0:step_s:duration_s
        if progress
            println("Simulating time step $t seconds...")
        end
        push!(
            metrics,
            simulate_step!(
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

# Validate supported parameter ranges and callback interfaces.
function _validate_simulation_args(
    duration_s::Real,
    step_s::Real,
    epoch::Real,
    pairwise_fns::AbstractVector,
    evaluation_fn,
    transmitter_diameter_m::Real,
    receiver_diameter_m::Real,
    wavelength_nm::Real,
)
    for arg in (duration_s,)
        if arg < 0 || !isfinite(arg)
            throw(ArgumentError("Argument must be nonnegative and finite, got $arg"))
        end
    end

    for arg in (step_s, epoch, transmitter_diameter_m, receiver_diameter_m, wavelength_nm)
        if arg <= 0 || !isfinite(arg)
            throw(ArgumentError("Argument must be positive and finite, got $arg"))
        end
    end

    for arg in (pairwise_fns..., evaluation_fn)
        if isempty(methods(arg))
            throw(ArgumentError("Argument must be callable, got $(typeof(arg))"))
        end
    end
end
end
