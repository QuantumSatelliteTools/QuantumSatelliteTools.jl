using Test: @test, @testset, @test_throws
using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxTle: read_tle
using SatelliteToolboxBase: OrbitStateVector
using QuantumSatelliteTools.AstronomyGeometry: GS
using QuantumSatelliteTools.Network:
    Node, Link, NodeLabel, satellite, ground_station, is_satellite, is_ground_station
using QuantumSatelliteTools.FreespaceChannels: FreespaceChannel

@testset "Network models" begin
    @testset "node predicates" begin
        tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
        sat = Propagators.init(Val(:SGP4), tle)
        satellite_node = Node(sat, 1, NodeLabel(satellite))
        station_node = Node((0.0, 0.0), 1, NodeLabel(ground_station))
        @test is_satellite(satellite_node)
        @test !is_ground_station(satellite_node)
        @test is_ground_station(station_node)
        @test !is_satellite(station_node)
        # Station payloads are stored as `GS`, whichever form was supplied.
        @test station_node.obj === GS(0.0, 0.0)
        station = GS(0.1, 0.2, 30)
        @test Node(station, 1, NodeLabel(ground_station)).obj === station
        @test_throws ArgumentError Node((NaN, 0.0), 1, NodeLabel(ground_station))
    end

    @testset "network identity allocation" begin
        label1 = NodeLabel(ground_station)
        label2 = NodeLabel(ground_station)
        node1 = Node((0.0, 0.0), 1, label1)
        node2 = Node((0.0, 1.0), 2, label2)
        @test node2.id == node1.id + 1
        @test label1.tags !== label2.tags
        @test node1.weight === 1.0

        channel = FreespaceChannel(1000, 0.5)
        link1 = Link(node1, node2, channel)
        link2 = Link(node2, node1, channel)
        @test link2.id == link1.id + 1
        @test link1.node1 === node1
        @test link1.node2 === node2
        @test link1.channel === channel

        # Node and link construction advance independent sequences.
        node3 = Node((1.0, 0.0), 3, label1)
        link3 = Link(node1, node3, channel)
        @test node3.id == node2.id + 1
        @test link3.id == link2.id + 1
    end
    @testset "roles and shared state" begin
        sat = Propagators.init(Val(:SGP4), read_tle(TEST_TLES[:ISS]; verify_checksum=false))
        @test_throws ArgumentError Node(sat, 1, NodeLabel(ground_station))
        @test_throws ArgumentError Node((0.0, 0.0), 1, NodeLabel(satellite))
        tags = Set([:original])
        label = NodeLabel(satellite, tags)
        node = Node(sat, 1, label)
        other = Node(sat, 1, label)
        @test node.obj === sat
        @test node.label === label
        @test node.label.tags === tags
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
        @test :changed in node.label.tags
        @test hash(node) == node_hash
        @test hash(link) == link_hash
        @test nodes[node] == "present"
        @test link in links
        @test node == node
        @test isequal(node, node)
    end
end
