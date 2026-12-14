using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
Pkg.instantiate()

using Printf: @printf
using Statistics: mean

using SatelliteToolboxPropagators: Propagators

using QuantumSatelliteTools
using QuantumSatelliteTools.AstronomyGeometry: GS, SECONDS_PER_DAY
using QuantumSatelliteTools.FreespaceChannels: FreespaceChannel
using QuantumSatelliteTools.GroundStations: generate_equispaced_gses
using QuantumSatelliteTools.Satellites: Propagator, generate_regular_array_TLEs
using QuantumSatelliteTools.LossCalculation: total_loss_prob

"""
    build_constellation(; name_prefix, orbital_planes, sats_per_plane,
                         altitude_km, inclination_rad)

Return fresh SGP4 propagators for a synthetic constellation. Altitude uses [km] and inclination uses [rad]; other keywords follow
`generate_regular_array_TLEs`.
"""
function build_constellation(;
    name_prefix::String,
    orbital_planes::Integer,
    sats_per_plane::Integer,
    altitude_km::Real,
    inclination_rad::Real,
)
    tles = generate_regular_array_TLEs(;
        name_prefix=name_prefix,
        orbital_planes=orbital_planes,
        sats_per_plane=sats_per_plane,
        altitude_km=altitude_km,
        inclination_rad=inclination_rad,
    )
    return [Propagators.init(Val(:SGP4), tle) for tle in tles]
end

"""
    evaluate_constellation(propagators::Vector{Propagator}, gses::Vector{GS};
                           duration_s=5400, step_s=300)

Advance the supplied propagators over `0:step_s:duration_s` [s], starting at their
first element epoch. Return a named tuple containing satellite count, covered
station/time fraction, mean visible satellite count, and mean best-link
transmission over covered station/time points. Station angles use [rad].
Propagators are mutated.
"""
function evaluate_constellation(
    propagators::Vector{Propagator},
    gses::Vector{GS};
    duration_s::Real=5400,
    step_s::Real=300,
)
    t₀ = Propagators.epoch(first(propagators))

    total_points = 0
    covered_points = 0
    visible_sat_sum = 0
    best_link_transmissivities = Float64[]

    for Δt_s in 0:step_s:duration_s
        t = t₀ + Δt_s / SECONDS_PER_DAY

        for gs in gses
            total_points += 1
            visible_count = 0
            best_transmissivity = 0.0

            for sat in propagators
                channel = FreespaceChannel(sat, gs; time=t)
                if !isnothing(channel)
                    visible_count += 1
                    link_transmissivity = 1 - total_loss_prob(channel)
                    best_transmissivity = max(best_transmissivity, link_transmissivity)
                end
            end

            visible_sat_sum += visible_count
            if visible_count > 0
                covered_points += 1
                push!(best_link_transmissivities, best_transmissivity)
            end
        end
    end

    mean_best_link_transmissivity =
        isempty(best_link_transmissivities) ? 0.0 : mean(best_link_transmissivities)

    return (
        satellites=length(propagators),
        coverage_fraction=covered_points / total_points,
        mean_visible_satellites=visible_sat_sum / total_points,
        mean_best_link_transmissivity=mean_best_link_transmissivity,
    )
end

"""
    print_comparison(title_a::String, metrics_a::NamedTuple,
                     title_b::String, metrics_b::NamedTuple)

Print constellation sizes, coverage, visibility, and transmission side by side.
"""
function print_comparison(
    title_a::String, metrics_a::NamedTuple, title_b::String, metrics_b::NamedTuple
)
    println("\nConstellation Comparison")
    println("---------------------------------------------------------------")
    @printf("%-32s %-16s %-16s\n", "Metric", title_a, title_b)
    println("---------------------------------------------------------------")
    @printf("%-32s %-16d %-16d\n", "Satellites", metrics_a.satellites, metrics_b.satellites)
    @printf(
        "%-32s %-16.2f %-16.2f\n",
        "Coverage (% of station-time)",
        100 * metrics_a.coverage_fraction,
        100 * metrics_b.coverage_fraction
    )
    @printf(
        "%-32s %-16.2f %-16.2f\n",
        "Mean visible satellites",
        metrics_a.mean_visible_satellites,
        metrics_b.mean_visible_satellites
    )
    @printf(
        "%-32s %-16.4f %-16.4f\n",
        "Mean best-link transmissivity",
        metrics_a.mean_best_link_transmissivity,
        metrics_b.mean_best_link_transmissivity
    )
    return println("---------------------------------------------------------------")
end

# An odd count is required by the symmetric Fibonacci lattice.
gses::Vector{GS} = generate_equispaced_gses(9)

# Compare sparse and dense constellations at the same altitude and inclination.
constellation_a = build_constellation(;
    name_prefix="SPARSE",
    orbital_planes=4,
    sats_per_plane=4,
    altitude_km=550,
    inclination_rad=deg2rad(53.0),
)
constellation_b = build_constellation(;
    name_prefix="DENSE",
    orbital_planes=8,
    sats_per_plane=8,
    altitude_km=550,
    inclination_rad=deg2rad(53.0),
)

metrics_a = evaluate_constellation(constellation_a, gses; duration_s=5400, step_s=300)
metrics_b = evaluate_constellation(constellation_b, gses; duration_s=5400, step_s=300)

print_comparison("Sparse (4x4)", metrics_a, "Dense (8x8)", metrics_b)

println("\nInterpretation:")
println(
    "- Higher coverage means more ground stations have " *
    "at least one visible satellite at sampled times.",
)
println(
    "- Higher mean best-link transmissivity means " *
    "the strongest available link is better on average.",
)
