@info "Starting ground-station placement driver" julia_version = VERSION
@info "Loading DrWatson; first-time compilation may take several minutes"
using DrWatson: @quickactivate, scriptsdir
@quickactivate "GroundStationPlacement"
@info "Experiment environment activated" project = Base.active_project()
@info "Loading satellite propagation dependencies"

using SatelliteToolboxPropagators: Propagators

@info "Loading graph and routing dependencies"
using DataStructures: PriorityQueue
using Graphs: neighbors, vertices
using SimpleWeightedGraphs: SimpleWeightedGraph, get_weight

@info "Loading QuantumSatelliteTools"
using QuantumSatelliteTools.Network:
    Node, Link, satellite, ground_station, NodeLabel, is_ground_station
using QuantumSatelliteTools.GroundStations:
    generate_population_center_gses, generate_grid_gses
using QuantumSatelliteTools.LossCalculation: dB_to_prob, swapping_loss_dB, total_loss_dB
using QuantumSatelliteTools.Simulator: simulate!
using QuantumSatelliteTools.AstronomyGeometry: GS
using QuantumSatelliteTools
@info "Dependencies loaded"

"""
    NodePair(node1::Node, node2::Node)

Store a node pair in ascending ID order for path indexing.
"""
struct NodePair
    node1::Node
    node2::Node

    function NodePair(node1::Node, node2::Node)
        return node1.id < node2.id ? new(node1, node2) : new(node2, node1)
    end
end

"""
    Path

Store path node count `length`, endpoints `end_node1`/`end_node2`, intermediate
nodes `inter_nodes`, and total `loss_dB` [dB].
"""
struct Path
    length::Int
    end_node1::Node
    end_node2::Node
    inter_nodes::Vector{Node}
    loss_dB::Float64
end

"""
    is_aux_gs(node::Node)

Check if a `node` is an auxiliary ground station.
"""
function is_aux_gs(node::Node)
    return is_ground_station(node) && :aux ∈ node.label.tags
end

"""
    is_non_aux_gs(node::Node)

Check if a `node` is a non-auxiliary ground station.
"""
function is_non_aux_gs(node::Node)
    return is_ground_station(node) && :aux ∉ node.label.tags
end

"""
    generate_population_center_gs_weights(n::Integer)

Return `(station, weight)` pairs for the first `n` selected population centers.
Stations are `GS` values with angles in radians and height 0 m. Weights are
normalized by the largest selected population.
"""
function generate_population_center_gs_weights(n::Integer)
    rows = generate_population_center_gses(Val(:rows), n)
    gs_populations = [
        (
            GS(deg2rad(parse(Float64, row.lat)), deg2rad(parse(Float64, row.lng))),
            parse(Int64, row.population),
        ) for row in rows
    ]
    max_population = maximum(population for (_, population) in gs_populations)

    return [(gs, population / max_population) for (gs, population) in gs_populations]
end

include(scriptsdir("constellation.jl"))

"""
    grid_gs_importance_evaluation_fn(links::Vector{Link})

Return auxiliary-station importance as `Dict{Node,Float64}`, accumulating
population-weighted transmission along the selected shortest paths. Links and
their nodes are not mutated.
"""
function grid_gs_importance_evaluation_fn(links::Vector{Link})
    all_nodes = unique(vcat([link.node1 for link in links], [link.node2 for link in links]))
    node_to_idx::Dict{Int,Int} = Dict(node.id => i for (i, node) in enumerate(all_nodes))
    idx_to_node::Vector{Node} = all_nodes

    sources::Vector{Int} = [node_to_idx[link.node1.id] for link in links]
    destinations::Vector{Int} = [node_to_idx[link.node2.id] for link in links]
    weights::Vector{Float64} = [total_loss_dB(link.channel) for link in links]

    graph = SimpleWeightedGraph(sources, destinations, weights)

    pop_center_gses::Vector{Node} = [node for node in all_nodes if is_non_aux_gs(node)]

    paths = Dict{NodePair,Path}()

    for (i, pop_center_gs) in enumerate(pop_center_gses)
        dists::Vector{Float64} = [
            idx_to_node[i] == pop_center_gs ? 0.0 : Inf for i in vertices(graph)
        ]
        prevs::Vector{Union{Nothing,Int}} = [nothing for i in vertices(graph)]
        pq = PriorityQueue{Int,Float64}()

        for node_idx in vertices(graph)
            push!(pq, node_idx => dists[node_idx])
        end

        while !isempty(pq)
            curr_node_idx, curr_dist = popfirst!(pq)
            curr_node = idx_to_node[curr_node_idx]

            is_swap_gs = curr_node ≠ pop_center_gs && is_ground_station(curr_node)
            node_cost = is_swap_gs ? swapping_loss_dB() : 0.0

            for neighbor_idx in neighbors(graph, curr_node_idx)
                new_dist =
                    curr_dist + node_cost + get_weight(graph, curr_node_idx, neighbor_idx)

                if new_dist < dists[neighbor_idx]
                    dists[neighbor_idx] = new_dist
                    prevs[neighbor_idx] = curr_node_idx
                    pq[neighbor_idx] = new_dist
                end
            end
        end

        for other_pop_center_gs in pop_center_gses[(i+1):end]
            path_nodes::Vector{Node} = []
            curr_idx = node_to_idx[other_pop_center_gs.id]
            source_idx = node_to_idx[pop_center_gs.id]
            while curr_idx ≠ source_idx && !isnothing(prevs[curr_idx])
                push!(path_nodes, idx_to_node[curr_idx])
                curr_idx = prevs[curr_idx]
            end

            if curr_idx == source_idx && length(path_nodes) > 2
                push!(path_nodes, pop_center_gs)
                path_loss_dB = dists[node_to_idx[other_pop_center_gs.id]]

                paths[NodePair(pop_center_gs, other_pop_center_gs)] = Path(
                    length(path_nodes),
                    pop_center_gs,
                    other_pop_center_gs,
                    path_nodes[2:(end-1)],
                    path_loss_dB,
                )
            end
        end
    end

    grid_gs_importance = Dict{Node,Float64}()
    for (pair::NodePair, path::Path) in paths
        path_weight = (pair.node1.weight + pair.node2.weight) / 2.0
        path_transmissivity = 1 - dB_to_prob(path.loss_dB)
        path_importance = path_weight * path_transmissivity

        for inter_node in path.inter_nodes
            if is_aux_gs(inter_node)
                grid_gs_importance[inter_node] =
                    get(grid_gs_importance, inter_node, 0.0) + path_importance
            end
        end
    end

    return grid_gs_importance
end

"""
    visualize_gs_importances(spacing, pop_center_gses, metrics)

Sum station importance across samples and display positive totals through the
plotting extension. Spacing uses [km]; station angles use [rad].
Return the plotting function result.
"""
function visualize_gs_importances(
    spacing::Integer,
    pop_center_gses::Vector{Tuple{GS,Float64}},
    metrics::Vector{Dict{Node,T}},
) where {T<:Real}
    importances = Dict{GS,Float64}()
    for time_step in metrics
        for (node, importance) in time_step
            importances[node.obj] = get(importances, node.obj, 0.0) + importance
        end
    end

    filtered_importances = Dict(
        gs => importance for (gs, importance) in importances if importance > 0.0
    )

    # The plotting extension can be loaded during this run of main.
    return Base.invokelatest() do
        plotting = Base.get_extension(QuantumSatelliteTools, :QuantumSatelliteToolsPyPlotExt)
        return plotting.plot_gs_selections(spacing, pop_center_gses, filtered_importances)
    end
end

"""
    main(; duration_s=86400, step_s=300, orbits=10, population_centers=100,
           grid_spacings_km=(200, 400, 800), plot=true)

Run the ground-station placement experiment over the requested grid spacings [km].
Duration and step use [s]; `orbits` sets planes per constellation family.
Use `plot=false` to run without loading the plotting dependencies.
Plotting requires Cartopy.
Report setup timings, per-sample link/evaluation progress, and scenario summaries.
"""
function main(;
    duration_s::Real=86400,
    step_s::Real=300,
    orbits::Integer=10,
    population_centers::Integer=100,
    grid_spacings_km=(200, 400, 800),
    plot::Bool=true,
)
    started_ns = time_ns()
    @info "Experiment configuration" duration_s step_s orbits population_centers grid_spacings_km plot
    if plot
        @info "Loading PyPlot and PyCall; initializing Python/Matplotlib"
        @eval import PyPlot, PyCall
    end
    @info "Building constellation" expected_satellites = 100 * orbits
    phase_ns = time_ns()
    satellites = build_optimized_constellation(; orbits)
    epoch = Propagators.epoch(first(satellites))
    @info "Constellation ready" satellites = length(satellites) epoch_jd = epoch elapsed_s = round(
        (time_ns() - phase_ns) / 1e9; digits=2
    )

    @info "Reading population centers from the bundled city catalog" requested =
        population_centers
    phase_ns = time_ns()
    pop_center_gses::Vector{Tuple{GS,Float64}} = generate_population_center_gs_weights(
        population_centers
    )

    @info "Population centers ready" selected = length(pop_center_gses) elapsed_s = round(
        (time_ns() - phase_ns) / 1e9; digits=2
    )
    @info "Generating land-only grids; geographic data may load/download on first use"
    grid_gses = Dict{Int,Vector{GS}}()
    for spacing in grid_spacings_km
        @info "Generating grid" spacing_km = spacing
        phase_ns = time_ns()
        grid_gses[spacing] = generate_grid_gses(;
            equatorial_distance_km=spacing, force_land=true
        )
        @info "Grid ready" spacing_km = spacing stations = length(grid_gses[spacing]) elapsed_s = round(
            (time_ns() - phase_ns) / 1e9; digits=2
        )
    end

    println("Performing experiments for each grid scenario...")
    for (spacing::Int, aux_gses::Vector{GS}) in grid_gses
        scenario_ns = time_ns()
        @info "Starting scenario" spacing_km = spacing auxiliary_stations = length(aux_gses)

        println("Constructing satellite nodes...")
        sat_nodes = [Node(deepcopy(sat), 0, NodeLabel(satellite)) for sat in satellites]

        println("Constructing population center ground station nodes...")
        pop_gs_nodes = [
            Node(gs, weight, NodeLabel(ground_station)) for (gs, weight) in pop_center_gses
        ]

        println("Constructing grid ground station nodes for this scenario...")
        aux_gs_nodes = [
            Node(aux_gs, 0, NodeLabel(ground_station, Set([:aux]))) for aux_gs in aux_gses
        ]

        nodes = vcat(sat_nodes, pop_gs_nodes, aux_gs_nodes)
        sample_count = length(0:step_s:duration_s)
        pair_count = length(nodes) * (length(nodes) - 1) ÷ 2
        @info "Scenario nodes ready" satellites = length(sat_nodes) population_centers = length(
            pop_gs_nodes
        ) auxiliary_stations = length(aux_gs_nodes) total_nodes = length(nodes) samples =
            sample_count unordered_pairs_per_sample = pair_count

        sample_index = 0
        function evaluate_links(links)
            sample_index += 1
            @info "Evaluating visible links" spacing_km = spacing sample = sample_index samples =
                sample_count elapsed_simulation_s = (sample_index - 1) * step_s visible_links = length(
                links
            )
            evaluation_ns = time_ns()
            importance = grid_gs_importance_evaluation_fn(links)
            @info "Sample evaluated" sample = sample_index scored_auxiliary_stations = length(
                importance
            ) evaluation_s = round((time_ns() - evaluation_ns) / 1e9; digits=2)
            return importance
        end

        println("Beginning simulation run for grid spacing $spacing km...")
        metrics::Vector{Dict{Node,Float64}} = simulate!(
            nodes, duration_s, step_s; epoch, evaluation_fn=evaluate_links, progress=true
        )

        scored_stations = Set(node.id for sample in metrics for node in keys(sample))
        @info "Simulation complete" spacing_km = spacing samples = length(metrics) scored_auxiliary_stations = length(
            scored_stations
        ) elapsed_s = round((time_ns() - scenario_ns) / 1e9; digits=2)

        if plot
            @info "Displaying selection map; close the plot window to continue. Cartopy may download map features." spacing_km =
                spacing
            visualize_gs_importances(spacing, pop_center_gses, metrics)
            @info "Map display finished" spacing_km = spacing
        else
            @info "Map display disabled" spacing_km = spacing
        end
    end
    @info "Experiment complete" scenarios = length(grid_gses) total_elapsed_s = round(
        (time_ns() - started_ns) / 1e9; digits=2
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(0)
end
