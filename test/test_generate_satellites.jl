using Test: @test, @testset
using SatelliteToolboxTle: TLE
using SatelliteToolboxPropagators: Propagators
using SatelliteToolboxBase: OrbitStateVector
using QuantumSatelliteTools
using QuantumSatelliteTools.GenerateSatellites

@testset "GenerateSatellites" begin
    @testset "synthetic constellations" begin
        @test length(generate_regular_array_TLEs()) == 216
        tles = generate_regular_array_TLEs(;
            name_prefix="TEST",
            orbital_planes=3,
            sats_per_plane=2,
            altitude_km=500,
            inclination_rad=π/4,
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
