using Test: @test, @testset
using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxTle: read_tle
using QuantumSatelliteTools.Types:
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
end
