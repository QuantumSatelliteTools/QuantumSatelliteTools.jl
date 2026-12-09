using QuantumSatelliteTools.AstronomyGeometry: _seconds_to_JD
using Dates: DateTime
using Test: @test, @testset, @test_throws
using Suppressor: @capture_out
using SatelliteToolboxBase: OrbitStateVector
using SatelliteToolboxTle: read_tle
using SatelliteToolboxPropagators: Propagators
using QuantumSatelliteTools
using QuantumSatelliteTools.AstronomyGeometry
using QuantumSatelliteTools.Network
using QuantumSatelliteTools.Satellites: Propagator
using QuantumSatelliteTools.FreespaceChannels: Conditions, clear, fog, rain, snow
using QuantumSatelliteTools.FreespaceChannels
using QuantumSatelliteTools.Simulator

struct TestLinkCount end

function (::TestLinkCount)(links)
    return length(links)
end

struct TestAcceptPair end

function (::TestAcceptPair)(node1, node2)
    return true
end

@testset "Simulator" begin
    simulation = QuantumSatelliteTools.Simulator
    sat = Propagators.init(Val(:SGP4), read_tle(TEST_TLES[:ISS]; verify_checksum=false))
    epoch = sat.sgp4d.epoch + 1 / 48
    state = Propagators.propagate!(sat, (epoch - sat.sgp4d.epoch) * 86400, OrbitStateVector)
    latitude, longitude, height = ecef_to_geodetic(eci_to_ecef(state; time=epoch))
    station = (latitude, longitude, 0.0)
    satellite_node = Node(sat)
    station_node = Node(station)
    nodes = [satellite_node, station_node]

    @testset "pair selection and link creation" begin
        @test simulation.downlink_pairwise_fn(satellite_node, station_node)
        @test simulation.downlink_pairwise_fn(station_node, satellite_node)
        @test !simulation.downlink_pairwise_fn(station_node, station_node)
        @test simulation.intersat_pairwise_fn(satellite_node, satellite_node)
        @test !simulation.intersat_pairwise_fn(satellite_node, station_node)
        @test simulation.create_link!(nodes..., Function[]; time=epoch) === nothing

        calls = Int[]
        predicates = Function[
            (a, b) -> (push!(calls, 1); false),
            (a, b) -> (push!(calls, 2); true),
            (a, b) -> error("should stop after creating the link"),
        ]
        link = simulation.create_link!(nodes..., predicates; time=epoch, wavelength_nm=850)
        @test calls == [1, 2]
        @test link isa Link
        @test link.node1 === satellite_node
        @test link.node2 === station_node
        @test link.channel.wavelength_nm == 850

        blocked = Node((-latitude, longitude > 0 ? longitude - π : longitude + π))
        @test simulation.create_link!(
            satellite_node, blocked, Function[(a, b) -> true]; time=epoch
        ) === nothing
        @test simulation.create_link!(
            station_node,
            satellite_node,
            Function[simulation.downlink_pairwise_fn];
            time=epoch,
        ) isa Link

        # No channel model connects two ground stations, so accepting them is an error.
        station_pair = [station_node, blocked]
        @test station_pair isa Vector{Node{GS}}
        @test simulation.create_link!(
            station_pair..., Function[simulation.downlink_pairwise_fn]; time=epoch
        ) === nothing
        @test_throws ArgumentError simulation.create_link!(
            station_pair..., Function[(a, b) -> true]; time=epoch
        )
        @test_throws ArgumentError simulate!(
            station_pair, 0, 1; epoch, pairwise_fns=[(a, b) -> true]
        )
    end

    @testset "default metric" begin
        diameter = 1.22 * 1550e-9 / 2e-6
        channel = FreespaceChannel(
            1, 0; transmitter_diameter_m=diameter, receiver_diameter_m=diameter
        )
        links = Link[Link(nodes..., channel), Link(nodes..., channel)]
        @test simulation.default_evaluation_fn(Link[]) == 0.0
        @test simulation.default_evaluation_fn(links) ≈
            2 * (diameter / (diameter + 2e-6))^2 * exp(-8)

        # A comprehension over links yields a concretely typed vector.
        typed_links = [link for link in links[1:1]]
        @test typed_links isa Vector{Link{FreespaceChannel}}
        @test simulation.default_evaluation_fn(typed_links) ≈
            simulation.default_evaluation_fn(links) / 2

        # Each link counts in proportion to the weights of both of its nodes.
        heavy_satellite = Node(sat; weight=3)
        light_station = Node(station; weight=0.5)
        weighted_links = [
            Link(heavy_satellite, light_station, channel),
            Link(heavy_satellite, station_node, channel),
            Link(satellite_node, Node(station; weight=0), channel),
        ]
        @test simulation.default_evaluation_fn(weighted_links) ≈
            (3 * 0.5 + 3 * 1 + 1 * 0) * (diameter / (diameter + 2e-6))^2 * exp(-8)
    end

    @testset "step geometry and forwarded options" begin
        link = simulation.simulate_step!(
            Function[simulation.downlink_pairwise_fn],
            only,
            nodes,
            epoch;
            transmitter_diameter_m=0.5,
            receiver_diameter_m=0.8,
            wavelength_nm=850,
        )
        @test link.channel.distance_m ≈ height atol = 1
        @test link.channel.transmitter_diameter_m == 0.5
        @test link.channel.receiver_diameter_m == 0.8
        @test link.channel.wavelength_nm == 850
        @test simulation.simulate_step!(Function[], length, nodes, epoch) == 0
    end

    @testset "node vector types" begin
        function count_links(node_vector)
            return only(simulate!(node_vector, 0, 1; epoch, evaluation_fn=length))
        end
        @test nodes isa Vector{Node}
        @test count_links(nodes) == 1
        # A vector of one kind of node is concretely typed.
        satellite_nodes = [satellite_node, Node(sat)]
        @test satellite_nodes isa Vector{Node{Propagator}}
        @test count_links(satellite_nodes) == 0
        @test count_links(view(nodes, 1:2)) == 1
    end

    @testset "time sampling" begin
        for (duration, step, count) in
            ((0, 60, 1), (120, 60, 3), (130, 60, 3), (30, 60, 1), (1.3, 0.5, 3))
            metrics = nothing
            output = @capture_out metrics = simulate!(
                Node[], duration, step; epoch, evaluation_fn=length, progress=true
            )
            @test metrics == zeros(Int, count)
            @test metrics isa Vector{Any}
            @test length(findall("Simulating time step", output)) == count
        end
        distances = nothing
        @capture_out distances = simulate!(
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
            expected = sqrt(sum(abs2, position .- geodetic_to_ecef(GS(station))))
            @test distance ≈ expected atol = 1e-6
        end
    end

    @testset "callback contracts and progress" begin
        @test (@capture_out simulate!(Node[], 0, 1; epoch)) == ""
        @test simulate!(Node[], 1.0, 0.5; epoch, evaluation_fn=TestLinkCount()) == [0, 0, 0]
        @test simulation.create_link!(nodes..., [TestAcceptPair()]; time=epoch) isa Link
        @test_throws ArgumentError simulate!(nodes, 0, 1; epoch, pairwise_fns=[(a, b) -> 1])
        @test_throws ErrorException simulate!(
            Node[], 0, 1; epoch, evaluation_fn=links -> error("metric failed")
        )
        calls = Ref(0)
        function heterogeneous_metric(links)
            calls[] += 1
            if calls[] == 1
                return 1
            end
            return "second"
        end
        @test simulate!(Node[], 1, 1; epoch, evaluation_fn=heterogeneous_metric) ==
            Any[1, "second"]
    end

    @testset "independent runs" begin
        function fresh_nodes()
            propagator = Propagators.init(
                Val(:SGP4), read_tle(TEST_TLES[:ISS]; verify_checksum=false)
            )
            return [Node(propagator), Node(station)]
        end
        first_nodes = fresh_nodes()
        other_nodes = fresh_nodes()
        metric = links -> only(links).channel.distance_m
        expected = simulate!(first_nodes, 120, 60; epoch, evaluation_fn=metric)
        repeated = simulate!(first_nodes, 120, 60; epoch, evaluation_fn=metric)
        independent = simulate!(other_nodes, 120, 60; epoch, evaluation_fn=metric)
        @test expected ≈ repeated
        @test expected ≈ independent
        @test first_nodes[1].obj !== other_nodes[1].obj
        @test first_nodes[1].id != other_nodes[1].id
    end

    @testset "input validation" begin
        @test_throws UndefKeywordError simulate!(Node[], 0, 1)
        for bad in (Inf, NaN)
            @test_throws ArgumentError simulate!(Node[], bad, 1; epoch)
            @test_throws ArgumentError simulate!(Node[], 1, bad; epoch)
        end
        @test_throws ArgumentError simulate!(Node[], -1, 1; epoch)
        @test_throws ArgumentError simulate!(Node[], 1, 0; epoch)
        @test_throws ArgumentError simulate!(Node[], 1, -1; epoch)
        for bad in (-1, 0, Inf, NaN)
            @test_throws ArgumentError simulate!(
                Node[], 0, 1; epoch, transmitter_diameter_m=bad
            )
            @test_throws ArgumentError simulate!(
                Node[], 0, 1; epoch, receiver_diameter_m=bad
            )
            @test_throws ArgumentError simulate!(Node[], 0, 1; epoch, wavelength_nm=bad)
        end
        for bad in (-Inf, -1, 0, Inf, NaN)
            @test_throws ArgumentError simulate!(Node[], 0, 1; epoch=bad)
        end
    end
end

@testset "Julian-date intervals" begin
    @test _seconds_to_JD(43200) == 0.5
end
