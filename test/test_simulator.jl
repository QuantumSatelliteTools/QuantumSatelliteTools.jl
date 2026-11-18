using Dates: DateTime
using Test: @test, @testset, @test_throws, @test_broken
using Suppressor: @capture_out
using SatelliteToolboxBase: OrbitStateVector
using SatelliteToolboxTle: read_tle
using SatelliteToolboxPropagators: Propagators
using QuantumSatelliteTools
using QuantumSatelliteTools.Types
using QuantumSatelliteTools.AstronomyGeometry
using QuantumSatelliteTools.FreespaceChannels
using QuantumSatelliteTools.Simulator

@testset "Simulator" begin
    simulation = QuantumSatelliteTools.Simulator
    sat = Propagators.init(Val(:SGP4), read_tle(TEST_TLES[:ISS]; verify_checksum=false))
    epoch = sat.sgp4d.epoch + 1 / 48
    state = Propagators.propagate!(sat, (epoch - sat.sgp4d.epoch) * 86400, OrbitStateVector)
    latitude, longitude, height = ecef_to_geodetic(eci_to_ecef(state; time=epoch))
    station = (latitude, longitude, 0.0)
    satellite_node = Node(sat, 1, NodeLabel(satellite))
    station_node = Node(station, 2, NodeLabel(ground_station))
    nodes = [satellite_node, station_node]

    @testset "pair selection and link creation" begin
        @test simulation.downlink_pairwise_fn(satellite_node, station_node)
        @test simulation.downlink_pairwise_fn(station_node, satellite_node)
        @test !simulation.downlink_pairwise_fn(station_node, station_node)
        @test simulation.intersat_pairwise_fn(satellite_node, satellite_node)
        @test !simulation.intersat_pairwise_fn(satellite_node, station_node)
        @test simulation.create_link(nodes..., Function[]; time=epoch) === nothing

        calls = Int[]
        predicates = Function[
            (a, b) -> (push!(calls, 1); false),
            (a, b) -> (push!(calls, 2); true),
            (a, b) -> error("should stop after creating the link"),
        ]
        link = simulation.create_link(nodes..., predicates; time=epoch, wavelength_nm=850)
        @test calls == [1, 2]
        @test link isa Link
        @test link.node1 === satellite_node
        @test link.node2 === station_node
        @test link.channel.wavelength_nm == 850

        blocked = Node(
            (-latitude, longitude > 0 ? longitude - π : longitude + π),
            1,
            NodeLabel(ground_station),
        )
        @test simulation.create_link(
            satellite_node, blocked, Function[(a, b) -> true]; time=epoch
        ) === nothing
        # Known defect: the symmetric predicate accepts this order, but the channel is not reordered.
        @test_broken simulation.create_link(
            station_node,
            satellite_node,
            Function[simulation.downlink_pairwise_fn];
            time=epoch,
        ) isa Link
    end

    @testset "default metric" begin
        diameter = 1.22 * 1550e-9 / 2e-6
        channel = FreespaceChannel(
            0, 0; transmitter_diameter_m=diameter, receiver_diameter_m=diameter
        )
        links = Link[Link(nodes..., channel), Link(nodes..., channel)]
        @test simulation.default_evaluation_fn(Link[]) == 0.0
        @test simulation.default_evaluation_fn(links) ≈ 2exp(-8)
    end

    @testset "step geometry and forwarded options" begin
        link = simulation.simulate_step(
            Function[simulation.downlink_pairwise_fn],
            only,
            nodes,
            epoch;
            transmitter_diameter_m=0.5,
            receiver_diameter_m=0.8,
            wavelength_nm=850,
        )
        @test link.channel.distance_m ≈ height atol=1
        @test link.channel.transmitter_diameter_m == 0.5
        @test link.channel.receiver_diameter_m == 0.8
        @test link.channel.wavelength_nm == 850
        @test simulation.simulate_step(Function[], length, nodes, epoch) == 0
    end

    @testset "time sampling" begin
        for (duration, step, count) in ((0, 60, 1), (120, 60, 3), (130, 60, 3), (30, 60, 1))
            metrics = nothing
            output = @capture_out metrics = simulate(
                Node[], duration, step; evaluation_fn=length
            )
            @test metrics == zeros(Int, count)
            @test metrics isa Vector{Any}
            @test length(findall("Simulating time step", output)) == count
        end
        distances = nothing
        @capture_out distances = simulate(
            nodes,
            120,
            60;
            epoch=epoch,
            evaluation_fn=links -> only(links).channel.distance_m,
        )
        reference = Propagators.init(
            Val(:SGP4), read_tle(TEST_TLES[:ISS]; verify_checksum=false)
        )
        for (distance, elapsed_s) in zip(distances, (0, 60, 120))
            time = epoch + elapsed_s / 86400
            state = Propagators.propagate!(
                reference, (time - reference.sgp4d.epoch) * 86400, OrbitStateVector
            )
            position = eci_to_ecef(state; time=time)
            expected = sqrt(sum(abs2, position .- geodetic_to_ecef(station)))
            @test distance ≈ expected atol=1e-6
        end
    end

    @testset "input validation" begin
        @test_throws ArgumentError simulate(Node[], -1, 1)
        @test_throws ArgumentError simulate(Node[], 1, 0)
        @test_throws ArgumentError simulate(Node[], 1, -1)
        for bad in (-1, Inf, NaN)
            @test_throws ArgumentError simulate(Node[], 0, 1; transmitter_diameter_m=bad)
            @test_throws ArgumentError simulate(Node[], 0, 1; receiver_diameter_m=bad)
            @test_throws ArgumentError simulate(Node[], 0, 1; wavelength_nm=bad)
        end
        for bad in (-Inf, Inf, NaN)
            @test_throws ArgumentError simulate(Node[], 0, 1; epoch=bad)
        end
    end

    @testset "constellation builder" begin
        @test isempty(build_optimized_constellation(; orbits=0))
        satellites = build_optimized_constellation(; orbits=1)
        @test length(satellites) == 100
        @test all(satellite -> satellite isa Propagator, satellites)
        for satellite in satellites
            position = Propagators.propagate!(satellite, 0, OrbitStateVector).r
            @test 7.3e6 < sqrt(sum(abs2, position)) < 7.5e6
        end
    end
end
