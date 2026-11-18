using Dates: DateTime
using Test: @testset, @test

using SatelliteToolboxTle: TLE, read_tle
using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxBase: OrbitStateVector

using QuantumSatelliteTools
using QuantumSatelliteTools.Constants
using QuantumSatelliteTools.Types
using QuantumSatelliteTools.FreespaceChannels
using QuantumSatelliteTools.AstronomyGeometry
using QuantumSatelliteTools.Helpers: norm

@testset "FreespaceChannel" begin
    @testset "direct construction with defaults" begin
        distance = 1_000_000  # 1000 km
        elevation = deg2rad(45)

        ch = FreespaceChannel(distance, elevation)
        @test ch isa FreespaceChannel
        @test ch.distance_m == distance
        @test ch.min_altitude_m == 0
        @test ch.elevation_angle_rad == elevation
        @test ch.transmitter_diameter_m == 0.6
        @test ch.receiver_diameter_m == 0.6
        @test ch.wavelength_nm == 1550
        @test ch.conditions == clear
        @test ch.light_condition == umbra
    end

    @testset "direct construction with keywords" begin
        distance = 500000.0
        elevation = deg2rad(30.0)

        ch = FreespaceChannel(
            distance,
            elevation;
            min_altitude_m=100,
            transmitter_diameter_m=0.5,
            receiver_diameter_m=0.8,
            wavelength_nm=850,
            conditions=rain,
            light_condition=penumbra,
        )
        @test ch isa FreespaceChannel
        @test ch.distance_m == distance
        @test ch.elevation_angle_rad == elevation
        @test ch.min_altitude_m == 100
        @test ch.transmitter_diameter_m == 0.5
        @test ch.receiver_diameter_m == 0.8
        @test ch.wavelength_nm == 850
        @test ch.conditions == rain
        @test ch.light_condition == penumbra
    end

    @testset "satellite distance and channel visibility agree" begin
        iss_tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
        noaa_tle = read_tle(TEST_TLES[:NOAA18]; verify_checksum=false)
        iss = Propagators.init(Val(:SGP4), iss_tle)
        noaa = Propagators.init(Val(:SGP4), noaa_tle)
        epoch = iss.sgp4d.epoch

        @test sat_sat_distance(iss, noaa; time=epoch) === nothing
        @test FreespaceChannel(iss, noaa; time=epoch) === nothing

        time = epoch + 30 / 1440
        distance = sat_sat_distance(iss, noaa; time=time)
        channel = FreespaceChannel(
            iss,
            noaa;
            time=DateTime(2026, 8, 13, 0, 30),
            transmitter_diameter_m=0.5,
            receiver_diameter_m=0.8,
            wavelength_nm=850,
            conditions=rain,
        )
        @test channel isa FreespaceChannel
        @test channel.distance_m ≈ distance
        @test channel.transmitter_diameter_m == 0.5
        @test channel.receiver_diameter_m == 0.8
        @test channel.wavelength_nm == 850
        @test channel.conditions == rain
        @test FreespaceChannel(noaa, iss; time=time).distance_m ≈ distance
        @test FreespaceChannel(iss, iss; time=time).distance_m == 0
    end

    @testset "Earth intersections beyond the satellites do not block a channel" begin
        # Circular equatorial orbits start on the same side of Earth at different radii.
        inner_tle = TLE(;
            epoch_year=26,
            epoch_day=225,
            inclination=0,
            raan=0,
            eccentricity=1e-7,
            argument_of_perigee=0,
            mean_anomaly=0,
            mean_motion=15,
        )
        outer_tle = TLE(;
            epoch_year=26,
            epoch_day=225,
            inclination=0,
            raan=0,
            eccentricity=1e-7,
            argument_of_perigee=0,
            mean_anomaly=0,
            mean_motion=14,
        )
        inner = Propagators.init(Val(:SGP4), inner_tle)
        outer = Propagators.init(Val(:SGP4), outer_tle)
        position1 = eci_to_ecef(inner; time=inner.sgp4d.epoch)
        position2 = eci_to_ecef(outer; time=outer.sgp4d.epoch)

        @test !isempty(
            ellipsoid_line_intersection(
                SEMIMAJOR_RADIUS, SEMIMINOR_RADIUS, position1, position2
            ),
        )
        expected_distance = norm(position1 .- position2)
        @test expected_distance > 0
        @test sat_sat_distance(inner, outer; time=inner.sgp4d.epoch) ≈ expected_distance
        @test FreespaceChannel(inner, outer; time=inner.sgp4d.epoch).distance_m ≈
            expected_distance
    end

    @testset "ground channel uses the propagated position" begin
        tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
        sat = Propagators.init(Val(:SGP4), tle)
        time = sat.sgp4d.epoch + 1 / 48
        elapsed_s = (time - sat.sgp4d.epoch) * SECONDS_PER_DAY
        state = Propagators.propagate!(sat, elapsed_s, OrbitStateVector)
        position = eci_to_ecef(state; time=time)
        latitude, longitude, height = ecef_to_geodetic(position)
        station = (latitude, longitude, 0.0)

        channel = FreespaceChannel(
            sat,
            station;
            time=DateTime(2026, 8, 13, 0, 30),
            transmitter_diameter_m=0.5,
            receiver_diameter_m=0.8,
            wavelength_nm=850,
            conditions=rain,
        )
        @test channel isa FreespaceChannel
        @test isapprox(channel.distance_m, height; atol=1)
        @test isapprox(channel.elevation_angle_rad, π/2; atol=1e-6)
        @test channel.light_condition == light_at_point(state.r, time)
        @test channel.min_altitude_m == 0
        @test channel.transmitter_diameter_m == 0.5
        @test channel.receiver_diameter_m == 0.8
        @test channel.wavelength_nm == 850
        @test channel.conditions == rain

        offset_station = (latitude + deg2rad(5), longitude, 0.0)
        low_cutoff = FreespaceChannel(sat, offset_station; time=time, min_angle=deg2rad(10))
        @test low_cutoff isa FreespaceChannel
        @test deg2rad(10) <= low_cutoff.elevation_angle_rad < deg2rad(60)
        @test FreespaceChannel(sat, offset_station; time=time, min_angle=deg2rad(60)) ===
            nothing
        opposite = (-latitude, longitude > 0 ? longitude - π : longitude + π, 0.0)
        @test FreespaceChannel(sat, opposite; time=time) === nothing
        @test FreespaceChannel(sat, (0.0, 0.0, 0.0); time=sat.sgp4d.epoch) === nothing
    end

    @testset "atmospheric conditions" begin
        distance = 500000.0
        elevation = deg2rad(45.0)

        conditions = [clear, rain, fog, snow]

        channels = [
            FreespaceChannel(distance, elevation; conditions=cond) for cond in conditions
        ]

        @test all(ch isa FreespaceChannel for ch in channels)
        @test all(ch.conditions == cond for (ch, cond) in zip(channels, conditions))
    end
end
