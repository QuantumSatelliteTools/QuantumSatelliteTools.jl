using Test: @test, @testset, @test_logs, @test_throws
using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxTle: read_tle
using SatelliteToolboxBase: OrbitStateVector
using QuantumSatelliteTools.AstronomyGeometry: GS
using QuantumSatelliteTools.Network
using QuantumSatelliteTools.Satellites: Propagator
using QuantumSatelliteTools.FreespaceChannels: FreespaceChannel

@testset "Network models" begin
    @testset "node types" begin
        tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
        sat = Propagators.init(Val(:SGP4), tle)
        satellite_node = Node(sat)
        station_node = Node((0.0, 0.0))
        # The payload type is the node's type parameter.
        @test satellite_node isa Node{Propagator}
        @test station_node isa Node{GS}
        @test satellite_node.obj === sat
        # Station payloads are stored as `GS`, whichever form was supplied.
        @test station_node.obj === GS(0.0, 0.0)
        station = GS(0.1, 0.2, 30)
        @test Node(station).obj === station
        @test_throws ArgumentError Node((NaN, 0.0))
        @test_throws MethodError Node("station")
        # Nodes of both kinds share a vector whose element type is `Node`.
        @test [satellite_node, station_node] isa Vector{Node}
        @test [station_node, Node(station)] isa Vector{Node{GS}}
    end

    @testset "weights and tags" begin
        node = Node((0.0, 0.0))
        @test node.weight === 1.0
        @test isempty(node.tags)
        @test node.tags isa Set{Symbol}
        # Each node gets its own tag set unless one is supplied.
        @test Node((0.0, 0.0)).tags !== node.tags
        tags = Set([:hub])
        @test Node((0.0, 0.0); tags).tags === tags

        @test Node((0.0, 0.0); weight=2).weight === 2.0
        @test Node((0.0, 0.0); weight=1//4).weight === 0.25
        @test Node((0.0, 0.0); weight=0).weight === 0.0
        for bad in (-1, -Inf, NaN)
            @test_throws ArgumentError Node((0.0, 0.0); weight=bad)
        end
        # An infinite weight is stored with a warning, also when it comes from
        # overflow during conversion. `warn=false` silences the warning.
        infinite_weight_warning = (:warn, r"weight is infinite")
        for infinite in (Inf, big"1e400")
            node = @test_logs infinite_weight_warning Node((0.0, 0.0); weight=infinite)
            @test node.weight === Inf
            silent_node = @test_logs Node((0.0, 0.0); weight=infinite, warn=false)
            @test silent_node.weight === Inf
        end
        # A finite weight logs nothing.
        @test_logs Node((0.0, 0.0); weight=2)
        # The weight and tags are keywords; the positional forms are gone.
        @test_throws MethodError Node((0.0, 0.0), 1)
    end

    @testset "network identity allocation" begin
        node1 = Node((0.0, 0.0))
        node2 = Node((0.0, 1.0); weight=2)
        @test node2.id == node1.id + 1

        channel = FreespaceChannel(1000, 0.5)
        link1 = Link(node1, node2, channel)
        link2 = Link(node2, node1, channel)
        @test link2.id == link1.id + 1
        @test link1.node1 === node1
        @test link1.node2 === node2
        @test link1.channel === channel

        # Node and link construction advance independent sequences.
        node3 = Node((1.0, 0.0); weight=3)
        link3 = Link(node1, node3, channel)
        @test node3.id == node2.id + 1
        @test link3.id == link2.id + 1
    end
    @testset "shared state" begin
        sat = Propagators.init(Val(:SGP4), read_tle(TEST_TLES[:ISS]; verify_checksum=false))
        tags = Set([:original])
        node = Node(sat; tags)
        other = Node(sat; tags)
        @test node.obj === sat
        @test node.tags === tags
        @test node != other
        @test !isequal(node, other)
        link = Link(node, other, FreespaceChannel(1000, 0.5))
        other_link = Link(node, other, link.channel)
        @test link != other_link
        nodes = Dict(node => "present")
        links = Set([link])
        node_hash = hash(node)
        link_hash = hash(link)
        push!(tags, :changed)
        Propagators.propagate!(sat, 60, OrbitStateVector)
        @test :changed in node.tags
        @test hash(node) == node_hash
        @test hash(link) == link_hash
        @test nodes[node] == "present"
        @test link in links
        @test node == node
        @test isequal(node, node)
    end

    @testset "node predicates" begin
        tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
        satellite_node = Node(Propagators.init(Val(:SGP4), tle))
        station_node = Node((0.0, 0.0))
        @test is_satellite(satellite_node)
        @test !is_ground_station(satellite_node)
        @test is_ground_station(station_node)
        @test !is_satellite(station_node)
        nodes = [satellite_node, station_node, Node((0.0, 1.0))]
        @test filter(is_satellite, nodes) == [satellite_node]
        @test count(is_ground_station, nodes) == 2
    end
end
