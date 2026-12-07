using Test: @test, @testset, @test_throws
using SatelliteToolboxTle: TLE
using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxBase: OrbitStateVector
using SatelliteAnalysis: GravityModels, IcgemFile, frozen_orbit
using QuantumSatelliteTools
using QuantumSatelliteTools.Satellites

@testset "Satellites" begin
    @testset "frozen-orbit units" begin
        model = GravityModels.load(
            IcgemFile, joinpath(@__DIR__, "..", "fixtures", "frozen-orbit.gfc")
        )
        inclination = deg2rad(53.0)
        radius = QuantumSatelliteTools.AstronomyGeometry.SEMIMAJOR_RADIUS + 500000
        eccentricity, perigee = frozen_orbit(radius, inclination; gravity_model=model)
        tles = generate_regular_array_TLEs(;
            orbital_planes=1,
            sats_per_plane=2,
            inclination_rad=inclination,
            frozen_orbits=true,
            gravity_model=model,
        )
        @test all(tle -> isapprox(tle.eccentricity, eccentricity), tles)
        @test all(tle -> isapprox(tle.argument_of_perigee, rad2deg(perigee)), tles)
        @test all(tle -> isapprox(tle.inclination, 53), tles)
        @test rad2deg(perigee) in (90, 270)
        satellites = generate_regular_array(;
            orbital_planes=1,
            sats_per_plane=1,
            inclination_rad=inclination,
            frozen_orbits=true,
            gravity_model=model,
        )
        @test all(isfinite, Propagators.propagate!(only(satellites), 0, OrbitStateVector).r)
    end

    @testset "synthetic parameter validation" begin
        for generate in (generate_regular_array_TLEs, generate_regular_array)
            @test_throws ArgumentError generate(; altitude_km=-1)
            for inclination in (-eps(), nextfloat(Float64(π)), NaN, Inf, -Inf)
                @test_throws ArgumentError generate(; inclination_rad=inclination)
            end
            for inclination in (0.0, Float64(π))
                @test length(
                    generate(;
                        orbital_planes=1,
                        sats_per_plane=1,
                        altitude_km=0,
                        inclination_rad=inclination,
                    ),
                ) == 1
            end
            for count in (0, -1)
                @test isempty(generate(; orbital_planes=count))
                @test isempty(generate(; sats_per_plane=count))
            end
            @test_throws ArgumentError generate(;
                orbital_planes=0, altitude_km=-1, frozen_orbits=true
            )
            @test_throws ArgumentError generate(;
                sats_per_plane=0, inclination_rad=NaN, frozen_orbits=true
            )
        end
        large_altitude = only(
            generate_regular_array_TLEs(;
                orbital_planes=1, sats_per_plane=1, altitude_km=typemax(Int)
            ),
        )
        @test isfinite(large_altitude.mean_motion) && large_altitude.mean_motion > 0
    end

    @testset "synthetic constellations" begin
        @test length(generate_regular_array_TLEs()) == 216
        tles = generate_regular_array_TLEs(;
            name_prefix="TEST",
            orbital_planes=3,
            sats_per_plane=2,
            altitude_km=500,
            inclination_rad=π / 4,
        )
        @test tles isa Vector{TLE}
        @test [tle.name for tle in tles] == ["TEST $i" for i in 1:6]
        @test [tle.raan for tle in tles] ≈ [0, 0, 60, 60, 120, 120]
        @test [tle.mean_anomaly for tle in tles] ≈ [0, 180, 60, 240, 120, 300]
        @test all(tle -> isapprox(tle.inclination, 45), tles)
        @test all(tle -> tle.epoch_year == 25 && tle.epoch_day == 1, tles)
        @test all(
            tle -> isapprox(tle.eccentricity, 1e-7) && tle.argument_of_perigee == 90, tles
        )
        @test isempty(generate_regular_array_TLEs(; orbital_planes=0))
        @test isempty(generate_regular_array_TLEs(; sats_per_plane=0))

        satellites = generate_regular_array(; orbital_planes=1, sats_per_plane=2)
        @test length(satellites) == 2
        for satellite in satellites
            state = Propagators.propagate!(satellite, 0, OrbitStateVector)
            @test all(isfinite, state.r)
            @test 6.85e6 < sqrt(sum(abs2, state.r)) < 6.9e6
        end
    end
end
