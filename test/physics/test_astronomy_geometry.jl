using Dates: DateTime
using Random: Xoshiro, randn
using Test: @testset, @test, @test_throws, @test_nowarn

using LinearAlgebra: norm

using StaticArrays: SVector
using SatelliteToolboxBase:
    JD_J2000, WGS84_ELLIPSOID, Ellipsoid, OrbitStateVector, date_to_jd
using SatelliteToolboxTle: read_tle
using SatelliteToolboxPropagators: Propagators
using SatelliteAnalysis: sun_position_mod
using SatelliteToolboxTransformations: SatelliteToolboxTransformations

using QuantumSatelliteTools
using QuantumSatelliteTools.AstronomyGeometry
using QuantumSatelliteTools.Network
using QuantumSatelliteTools.Satellites: Propagator
using QuantumSatelliteTools.FreespaceChannels: Conditions, clear, fog, rain, snow

# Load both packages' exports, as a user of both would. Bare names that the two
# packages exported as different functions would be unusable here.
module SharedConversionNames

using SatelliteToolboxTransformations
using QuantumSatelliteTools.AstronomyGeometry

function station_round_trip(gs::GS)
    return ecef_to_geodetic(geodetic_to_ecef(gs))
end

end

# Return fresh mutable propagation state for each test.
function iss_state()
    tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
    sat = Propagators.init(Val(:SGP4), tle)
    return sat, Propagators.propagate!(sat, 0, OrbitStateVector)
end

@testset "AstronomyGeometry.jl" begin
    @testset "numeric types and validation" begin
        @testset "finite coordinates: $T" for T in (
            Int, Float32, Float64, BigFloat, Rational{Int}
        )
            point = (T(3), T(4), T(0))
            station = (T(0), T(0), T(100))
            equator = (T(SEMIMAJOR_RADIUS), T(0), T(0))
            left = (T(-2), T(0), T(0))
            right = (T(2), T(0), T(0))
            satellite = (T(7_000_000), T(0), T(0))

            @test validate_coordinates(station) === nothing
            @test validate_coordinates(SVector(station)) === nothing
            @test validate_coordinates(station[1:2]) === nothing
            @test validate_coordinates(SVector(station[1:2])) === nothing

            @test GS(station) === GS(0.0, 0.0, 100.0)
            @test GS(SVector(station)) === GS(0.0, 0.0, 100.0)
            @test GS(station[1:2]) === GS(0.0, 0.0, 0.0)
            @test GS(SVector(station[1:2])) === GS(0.0, 0.0, 0.0)

            expected_position = (SEMIMAJOR_RADIUS + 100, 0, 0)
            @test all(isapprox.(geodetic_to_ecef(GS(station)), expected_position; atol=1))
            @test all(isapprox.(ecef_to_geodetic(SVector(equator)), (0, 0, 0); atol=1))
            @test isapprox(gs_gs_distance(Val(:ECEF), equator, SVector(equator)), 0; atol=1)

            @test isapprox(gs_gs_distance(station, (0, 0, 200)), 100; atol=1)
            @test isapprox(gs_gs_distance(SVector(station), (0, 0, 200)), 100; atol=1)

            expected_intersections = [(-1, 0, 0), (1, 0, 0)]
            @test ellipsoid_line_intersection(T(1), T(1), left, right) ==
                expected_intersections
            @test ellipsoid_line_intersection(T(1), T(1), SVector(left), SVector(right)) ==
                expected_intersections

            expected_light = light_at_point((7_000_000.0, 0.0, 0.0), JD_J2000)
            @test light_at_point(satellite, JD_J2000) == expected_light
            @test light_at_point(SVector(satellite), JD_J2000) == expected_light
        end

        @testset "mixed numeric tuples" begin
            point = (0, 0.0f0, 100.0)
            @test validate_coordinates(point) === nothing
            @test GS(point) === GS(0.0, 0.0, 100.0)
            @test gs_gs_distance(point, (0, 0, 200)) ≈ 100
        end

        @testset "non-finite 2D coordinates: $T" for T in (Float32, Float64, BigFloat)
            for bad in (T(NaN), T(Inf), T(-Inf)), coords in ((bad, zero(T)), (zero(T), bad))
                for point in (coords, SVector(coords))
                    @test_throws ArgumentError validate_coordinates(point)
                    @test_throws ArgumentError GS(point)
                    @test_throws ArgumentError gs_gs_distance(point, (0, 0, 100))
                    @test_throws ArgumentError gs_gs_distance((0, 0, 100), point)
                end
                @test_throws ArgumentError validate_coordinates(coords...)
            end
        end

        @testset "non-finite 3D coordinates: $T" for T in (Float32, Float64, BigFloat)
            for bad in (T(NaN), T(Inf), T(-Inf)),
                coords in
                ((bad, zero(T), zero(T)), (zero(T), bad, zero(T)), (zero(T), zero(T), bad))

                for point in (coords, SVector(coords))
                    @test_throws ArgumentError validate_coordinates(point)
                    @test_throws ArgumentError GS(point)
                    @test_throws ArgumentError gs_gs_distance(point, (0, 0, 100))
                    @test_throws ArgumentError gs_gs_distance((0, 0, 100), point)
                    @test_throws ArgumentError gs_gs_distance(
                        Val(:ECEF), point, (7e6, 0, 0)
                    )
                    @test_throws ArgumentError eci_to_ecef(point; time=JD_J2000)
                    @test_throws ArgumentError eci_to_geodetic(point; time=JD_J2000)
                    @test_throws ArgumentError light_at_point(point, JD_J2000)
                    @test_throws ArgumentError ellipsoid_line_intersection(
                        1, 1, point, (2, 0, 0)
                    )
                    @test_throws ArgumentError ellipsoid_line_intersection(
                        1, 1, (2, 0, 0), point
                    )
                end
                @test_throws ArgumentError validate_coordinates(coords...)
                @test_throws ArgumentError GS(coords...)
                @test_throws ArgumentError eci_to_ecef(coords...; time=JD_J2000)
                @test_throws ArgumentError eci_to_geodetic(coords...; time=JD_J2000)
            end
        end

        @testset "non-finite semiaxes $T" for T in (Float32, Float64, BigFloat)
            @testset "$value" for value in (T(NaN), T(Inf), T(-Inf))
                @test_throws ArgumentError ellipsoid_line_intersection(
                    value, 1, (-2, 0, 0), (2, 0, 0)
                )
                @test_throws ArgumentError ellipsoid_line_intersection(
                    1, value, (-2, 0, 0), (2, 0, 0)
                )
            end
        end

        @testset "Float64 conversion overflow" begin
            large = BigFloat(floatmax(Float64)) * 2
            @test isfinite(large)
            @test isinf(Float64(large))
            for bad in (-large, large),
                coords in (
                    (bad, BigFloat(0), BigFloat(0)),
                    (BigFloat(0), bad, BigFloat(0)),
                    (BigFloat(0), BigFloat(0), bad),
                )

                for point in (coords, SVector(coords))
                    @test_throws ArgumentError light_at_point(point, JD_J2000)
                    @test_throws ArgumentError GS(point)
                end
            end
        end
    end

    @testset "GS" begin
        gs = GS(1, 2.0f0, 3 // 1)
        @test gs === GS(1.0, 2.0, 3.0)
        @test (gs.latitude_rad, gs.longitude_rad, gs.height_m) === (1.0, 2.0, 3.0)
        @test GS(1, 2) === GS(1.0, 2.0, 0.0)
        @test GS((1, 2)) === GS(SVector(1, 2)) === GS(1, 2)
        @test GS((1, 2, 3)) === GS(SVector(1, 2, 3)) === GS(1, 2, 3)
        @test GS(gs) === gs
        # Angles are stored as given, without normalization.
        @test GS(4π, -3π).longitude_rad == -3π
        # Stations compare and hash by value.
        @test length(unique([GS(0, 0), GS(0.0, 0.0, 0.0), GS(0, 0, 1)])) == 2
        @test_throws MethodError GS(1)
        @test_throws MethodError GS((1, 2, 3, 4))
    end

    @testset "conversions shared with SatelliteToolbox" begin
        geometry = QuantumSatelliteTools.AstronomyGeometry
        upstream = SatelliteToolboxTransformations
        # One function serves both packages, so loading both leaves the names usable.
        @test geometry.geodetic_to_ecef === upstream.geodetic_to_ecef
        @test geometry.ecef_to_geodetic === upstream.ecef_to_geodetic
        round_trip = SharedConversionNames.station_round_trip(GS(0.5, -1.0, 250))
        @test all(isapprox.(round_trip, (0.5, -1.0, 250); atol=1e-6))

        for ellipsoid in (WGS84_ELLIPSOID, Ellipsoid(6378137, 1 / 298.257222101))
            station = (π / 4, -π / 3, 100.0)
            expected_ecef = upstream.geodetic_to_ecef(station...; ellipsoid=ellipsoid)
            for input in (station, SVector(station))
                @test geodetic_to_ecef(GS(input); ellipsoid=ellipsoid) == expected_ecef
            end
            @test geodetic_to_ecef(GS(station...); ellipsoid=ellipsoid) == expected_ecef
        end

        # A station's height defaults to zero.
        @test geodetic_to_ecef(GS(0.3, 0.4)) == geodetic_to_ecef(GS(0.3, 0.4, 0))
        # SatelliteToolbox's own methods still answer for numbers and vectors.
        @test geodetic_to_ecef(0.3, 0.4, 5.0) == geodetic_to_ecef(GS(0.3, 0.4, 5))
        @test geodetic_to_ecef([0.3, 0.4, 5.0]) == geodetic_to_ecef(GS(0.3, 0.4, 5))
    end

    @testset "geodetic_to_ecef" begin
        #! format: off
        cases = [
            (label="equator, 90° east", atol=1e-9, rtol=1e-9,
             coords=(0, π/2, 0),
             expected=[0, SEMIMAJOR_RADIUS, 0]),

            (label="equator, 90° west", atol=1e-9, rtol=1e-9,
             coords=(0, -π/2, 0),
             expected=[0, -SEMIMAJOR_RADIUS, 0]),

            (label="equator, 180°", atol=1e-9, rtol=1e-9,
             coords=(0, π, 0),
             expected=[-SEMIMAJOR_RADIUS, 0, 0]),

            (label="north pole", atol=1e-9, rtol=1e-9,
             coords=(π/2, 0, 0),
             expected=[0, 0, SEMIMINOR_RADIUS]),

            (label="south pole", atol=1e-9, rtol=1e-9,
             coords=(-π/2, 0, 0),
             expected=[0, 0, -SEMIMINOR_RADIUS]),

            (label="near north pole", atol=1e-9, rtol=1e-9,
             coords=(deg2rad(89.9999999), 0, 0),
             expected=[0.011169397956, 0, 6_356_752.314245]),

            (label="North pole with nonzero longitude", atol=1e-9, rtol=1e-9,
             coords=(π/2, deg2rad(137), 0),
             expected=[0, 0, SEMIMINOR_RADIUS]),

            (label="shallow negative altitude", atol=1e-9, rtol=1e-9,
             coords=(0, 0, -1_000),
             expected=[SEMIMAJOR_RADIUS - 1_000, 0, 0]),

            (label="negative semimajor altitude", atol=1e-9, rtol=0,
             coords=(0, 0, -SEMIMAJOR_RADIUS),
             expected=[0, 0, 0]),

            (label="GEO altitude", atol=1e-9, rtol=1e-9,
             coords=(0, 0, 35_786_000),
             expected=[42_164_137, 0, 0]),

            (label="2-tuple input (no height)", atol=0, rtol=1e-5,
             coords=(0.7399184661914749, -1.265845699064137),
             expected=[1_416_435.823714, -4_499_938.662610, 4_278_031.082705]),

            (label="northeast", atol=0, rtol=1e-9,
             coords=(π/4, π/4, 0),
             expected=[3_194_419.145061, 3_194_419.145061, 4_487_348.408866]),

            (label="northeast, 1000 m height", atol=0, rtol=1e-9,
             coords=(π/4, π/4, 1000.0),
             expected=[3_194_919.145061, 3_194_919.145061, 4_488_055.515647]),

            (label="southwest", atol=0, rtol=1e-9,
             coords=(-π/4, -π/4, 0.0),
             expected=[3_194_419.145061, -3_194_419.145061, -4_487_348.408866]),

            (label="DC, 100 m height", atol=0, rtol=1e-9,
             coords=(deg2rad(39), deg2rad(-77), 100.0),
             expected=[1_116_523.199853, -4_836_193.303241, 3_992_379.954791]),
        ]
        #! format: on

        @testset "$(case.label)" for case in cases
            result = geodetic_to_ecef(GS(case.coords))
            @test all(
                isapprox.(result, Tuple(case.expected); atol=case.atol, rtol=case.rtol)
            )
        end

        @testset "origin" begin
            ecef = geodetic_to_ecef(GS(0, 0, 0))
            expected_ecef = [SEMIMAJOR_RADIUS, 0, 0]

            @test ecef isa AbstractVector
            @test all(isreal.(ecef))
            @test all(isfinite.(ecef))
            @test length(ecef) == 3

            @test all(isapprox.(ecef, expected_ecef; atol=1e-9, rtol=1e-9))
        end

        @testset "180° = -180°" begin
            ecef_180 = geodetic_to_ecef(GS(0.0, π, 0.0))
            ecef_neg_180 = geodetic_to_ecef(GS(0.0, -π, 0.0))

            @test all(isapprox.(ecef_180, ecef_neg_180; atol=1e-8, rtol=1e-9))
        end

        @testset "359° = -1°" begin
            ecef_359 = geodetic_to_ecef(GS(0.0, deg2rad(359), 0.0))
            ecef_neg_1 = geodetic_to_ecef(GS(0.0, deg2rad(-1), 0.0))

            @test all(isapprox.(ecef_359, ecef_neg_1; rtol=1e-9))
        end

        @testset "450° = 90°" begin
            ecef_450 = geodetic_to_ecef(GS(0.0, 5π / 2, 0.0))
            ecef_90 = geodetic_to_ecef(GS(0.0, π / 2, 0.0))

            @test all(isapprox.(ecef_450, ecef_90; atol=1e-8, rtol=1e-9))
        end

        @testset "different ellipsoid" begin
            ecef = geodetic_to_ecef(
                GS(deg2rad(39), deg2rad(-77), 100.0);
                ellipsoid=Ellipsoid(6378137, 1 / 298.257222101),
            )
            expected_ecef = [1_116_523.199860, -4_836_193.303272, 3_992_379.954685]

            @test all(isapprox.(ecef, expected_ecef; rtol=1e-9))
        end
    end

    @testset "ecef_to_geodetic" begin
        #! format: off
        cases = [
            (label="equator, 90° east", atol=1e-9, rtol=0,
             coords=(0.0, SEMIMAJOR_RADIUS, 0.0),
             expected=[0, π/2, 0]),

            (label="equator, 90° west", atol=1e-9, rtol=0,
             coords=(0.0, -SEMIMAJOR_RADIUS, 0.0),
             expected=[0, -π/2, 0]),

            (label="equator, 180°", atol=1e-9, rtol=0,
             coords=(-SEMIMAJOR_RADIUS, 0.0, 0.0),
             expected=[0, π, 0]),

            (label="north pole", atol=1e-4, rtol=0,
             coords=(0.0, 0.0, SEMIMINOR_RADIUS),
             expected=[π/2, 0, 0]),

            (label="south pole", atol=1e-4, rtol=0,
             coords=(0.0, 0.0, -SEMIMINOR_RADIUS),
             expected=[-π/2, 0, 0]),

            (label="near north pole", atol=1e-5, rtol=0,
             coords=(0.009673, 0.005585, 6_356_752.314245),
             expected=[deg2rad(89.9999999), deg2rad(30.00129205), 0]),

            (label="shallow negative altitude", atol=1e-4, rtol=1e-4,
             coords=(SEMIMAJOR_RADIUS - 1_000, 0.0, 0.0),
             expected=[0, 0, -1_000]),

            (label="GEO altitude", atol=0, rtol=1e-4,
             coords=(42_164_137, 0.0, 0.0),
             expected=[0, 0, 35_786_000]),

            (label="northeast", atol=1e-4, rtol=0,
             coords=(3_194_419.145061, 3_194_419.145061, 4_487_348.408866),
             expected=[π/4, π/4, 0]),

            (label="northeast, 1000 m height", atol=1e-4, rtol=0,
             coords=(3_194_919.145061, 3_194_919.145061, 4_488_055.515647),
             expected=[π/4, π/4, 1000]),

            (label="southwest", atol=1e-4, rtol=0,
             coords=(3_194_419.145061, -3_194_419.145061, -4_487_348.408866),
             expected=[-π/4, -π/4, 0]),

            (label="DC, 100 m height", atol=1e-4, rtol=0,
             coords=(1_116_523.199853, -4_836_193.303241, 3_992_379.954791),
             expected=[deg2rad(39), deg2rad(-77), 100]),

            (label="positive signed zero", atol=1e-4, rtol=0,
             coords=(-SEMIMAJOR_RADIUS, +0.0, 0.0),
             expected=[0, π, 0]),

            (label="negative signed zero", atol=1e-4, rtol=0,
             coords=(-SEMIMAJOR_RADIUS, -0.0, 0.0),
             expected=[0, -π, 0]),

            (label="small positive perturbation around zero", atol=1e-4, rtol=0,
             coords=(-SEMIMAJOR_RADIUS, 0.001, 0.0),
             expected=[0, deg2rad(179.9999999910), 0]),

            (label="small negative perturbation around zero", atol=1e-4, rtol=0,
             coords=(-SEMIMAJOR_RADIUS, -0.001, 0.0),
             expected=[0, deg2rad(-179.9999999910), 0]),
        ]
        #! format: on

        @testset "$(case.label)" for case in cases
            result = ecef_to_geodetic(SVector(case.coords))
            @test all(
                isapprox.(result, Tuple(case.expected); atol=case.atol, rtol=case.rtol)
            )
        end

        @testset "geodetic origin" begin
            geodetic = ecef_to_geodetic(SVector(SEMIMAJOR_RADIUS, 0.0, 0.0))
            expected_geodetic = [0, 0, 0]

            @test geodetic isa Tuple
            @test all(isreal.(geodetic))
            @test all(isfinite.(geodetic))
            @test length(geodetic) == 3

            @test all(isapprox.([geodetic...], expected_geodetic; atol=1e-9, rtol=1e-9))
        end

        @testset "geocenter" begin
            geodetic1 = [ecef_to_geodetic(SVector(0.0, 0.0, 0.0))...]
            geodetic2 = [ecef_to_geodetic(SVector(0.0, 0.0, 0.0))...]

            @test_nowarn ecef_to_geodetic(SVector(0.0, 0.0, 0.0))
            @test all(isfinite.(geodetic1))
            @test all(isapprox.(geodetic1, geodetic2; atol=1e-4))
        end

        @testset "different ellipsoid" begin
            geodetic = [
                ecef_to_geodetic(
                    SVector(1_116_523.199860, -4_836_193.303272, 3_992_379.954685);
                    ellipsoid=Ellipsoid(6378137, 1 / 298.257222101),
                )...,
            ]
            expected_geodetic = [deg2rad(39), deg2rad(-77), 100]

            @test all(isapprox.(geodetic, expected_geodetic; atol=1e-4))
        end

        @testset "longitude range convention" begin
            points = [
                (SEMIMAJOR_RADIUS, 0.0, 0.0),
                (0.0, SEMIMAJOR_RADIUS, 0.0),
                (0.0, -SEMIMAJOR_RADIUS, 0.0),
                (-SEMIMAJOR_RADIUS, 0.0, 0.0),
                # Known boundary: negative signed-zero y can produce longitude -π.
            ]
            longitudes = [ecef_to_geodetic(SVector(point))[2] for point in points]

            @test all(-π < lon <= π for lon in longitudes)
        end
    end

    @testset "geodetic_to_ecef & ecef_to_geodetic roundtrip" begin
        test_points = [
            (0.0, 0.0, 0.0),
            (π / 2, 0.0, 0.0),
            (-π / 2, 0.0, 0.0),
            (π / 4, π / 3, 1000.0),
            (π / 4, -2π / 3, 500_000.0),
            (0.7399264780724036, -1.2658364635579926, 80.0),
        ]
        roundtrips = [
            ecef_to_geodetic(geodetic_to_ecef(GS(point))) for point in test_points
        ]

        @test all(
            all(isapprox.(point, roundtrip_point; rtol=1e-4)) for
            (point, roundtrip_point) in zip(test_points, roundtrips)
        )
    end

    @testset "eci_to_ecef" begin
        @testset "OrbitStateVector input" begin
            sat, sv = iss_state()
            ecef = eci_to_ecef(sv; time=sv.t)

            @test length(ecef) == 3
            @test all(isreal.(ecef))
            @test all(isfinite.(ecef))
            @test ecef isa AbstractVector

            r = √(sum(ecef .^ 2))

            @test r > SEMIMAJOR_RADIUS
            @test r < SEMIMAJOR_RADIUS + 1_000_000
        end

        @testset "propagator advances to the requested epoch" begin
            sat, initial_state = iss_state()
            time = sat.sgp4d.epoch + 1 / 48
            elapsed_s = (time - sat.sgp4d.epoch) * SECONDS_PER_DAY
            state = Propagators.propagate!(sat, elapsed_s, OrbitStateVector)
            expected = eci_to_ecef(state; time=time)

            @test all(isapprox.(eci_to_ecef!(sat; time=time), expected; atol=1e-6))
            @test all(
                isapprox.(
                    eci_to_ecef!(sat; time=DateTime(2026, 8, 13, 0, 30)),
                    expected;
                    atol=1e-6,
                ),
            )
            @test all(
                isapprox.(
                    eci_to_geodetic!(sat; time=time), ecef_to_geodetic(expected); atol=1e-6
                ),
            )
            @test !all(
                isapprox.(expected, eci_to_ecef(initial_state; time=time); rtol=1e-6)
            )
        end

        @testset "Propagator input with time" begin
            tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
            sat = Propagators.init(Val(:SGP4), tle)
            ecef = eci_to_ecef!(sat; time=sat.sgp4d.epoch)

            @test length(ecef) == 3
            @test all(isreal.(ecef))
            @test all(isfinite.(ecef))
            @test ecef isa AbstractVector

            r = √(sum(ecef .^ 2))

            @test r > SEMIMAJOR_RADIUS
        end

        @testset "consistency across input formats" begin
            sat, sv = iss_state()

            ecef_sv = eci_to_ecef(sv; time=sat.sgp4d.epoch)
            ecef_tuple = eci_to_ecef(Tuple(sv.r); time=sat.sgp4d.epoch)
            ecef_xyz = eci_to_ecef(sv.r[1], sv.r[2], sv.r[3]; time=sat.sgp4d.epoch)

            @test all(isapprox.(ecef_sv, ecef_tuple; rtol=1e-10))
            @test all(isapprox.(ecef_sv, ecef_xyz; rtol=1e-10))
        end

        @testset "handles NaN/Inf gracefully" begin
            sat, sv = iss_state()

            @test_throws ArgumentError eci_to_ecef(
                sv.r[1], Inf, sv.r[3]; time=sat.sgp4d.epoch
            )
        end

        @testset "different times produce different results" begin
            sat, sv = iss_state()

            ecef1 = eci_to_ecef(Tuple(sv.r); time=sat.sgp4d.epoch)
            ecef2 = eci_to_ecef(Tuple(sv.r); time=sat.sgp4d.epoch + 1 / 24)  # 1 hour later

            @test !all(isapprox.(ecef1, ecef2; rtol=1e-6))
        end
    end

    @testset "eci_to_geodetic" begin
        @testset "OrbitStateVector input" begin
            sat, sv = iss_state()
            geodetic = eci_to_geodetic(sv; time=sv.t)

            @test all(isfinite.(geodetic))
            @test all(isreal.(geodetic))
            @test length(geodetic) == 3
            @test geodetic isa Tuple

            @test -π / 2 <= geodetic[1] <= π / 2
            @test -π <= geodetic[2] <= π
            @test geodetic[3] > 400_000    # ISS altitude ~400+ km
        end

        @testset "Propagator input with time" begin
            tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
            sat = Propagators.init(Val(:SGP4), tle)
            lat, lon, h = eci_to_geodetic!(sat; time=sat.sgp4d.epoch)

            @test -π / 2 <= lat <= π / 2
            @test -π <= lon <= π
            @test h > 400_000    # ISS altitude ~400+ km
        end

        @testset "consistency across input formats" begin
            sat, sv = iss_state()

            geodetic_sv = [eci_to_geodetic(sv; time=sv.t)...]
            geodetic_tuple = [eci_to_geodetic(Tuple(sv.r); time=sat.sgp4d.epoch)...]
            geodetic_xyz = [
                eci_to_geodetic(sv.r[1], sv.r[2], sv.r[3]; time=sat.sgp4d.epoch)...
            ]

            @test all(isapprox.(geodetic_sv, geodetic_tuple; rtol=1e-6))
            @test all(isapprox.(geodetic_sv, geodetic_xyz; rtol=1e-6))
        end

        @testset "infinite values" begin
            sat, sv = iss_state()

            @test_throws ArgumentError eci_to_geodetic(
                Inf, sv.r[2], sv.r[3]; time=sat.sgp4d.epoch
            )
        end

        @testset "NaN values" begin
            sat, sv = iss_state()

            @test_throws ArgumentError eci_to_geodetic(
                NaN, sv.r[2], sv.r[3]; time=sat.sgp4d.epoch
            )
        end
    end

    @testset "ellipsoid_line_intersection" begin
        @testset "nonpositive semiaxes" begin
            for T in (Int, Float32, Float64, BigFloat, Rational{Int}), axis in (T(-1), T(0))
                @test_throws ArgumentError ellipsoid_line_intersection(
                    axis, 1, (-2, 0, 0), (2, 0, 0)
                )
                @test_throws ArgumentError ellipsoid_line_intersection(
                    1, axis, (-2, 0, 0), (2, 0, 0)
                )
            end
        end

        @testset "coincident endpoints do not define a line" begin
            for point in ((0, 0, 0), (1, 0, 0), (2, 0, 0)), only_between in (false, true)
                @test_throws ArgumentError ellipsoid_line_intersection(
                    1, 1, point, point; only_between
                )
                @test_throws ArgumentError ellipsoid_line_intersection(
                    1, 1, SVector(point), SVector(point); only_between
                )
                @test_throws ArgumentError ellipsoid_line_intersection(
                    1, 1, point, SVector(Float64.(point)); only_between
                )
            end
        end

        @testset "line through center" begin
            p1, p2 = (2, 0, 0), (-2, 0, 0)
            xs = ellipsoid_line_intersection(1, 1, p1, p2)

            @test length(xs) == 2
            @test all(isapprox(sqrt(sum(Tuple(x) .^ 2)), 1; atol=1e-9) for x in xs)
        end

        @testset "line misses ellipsoid" begin
            p1, p2 = (10, 10, 0), (10, 20, 0)
            xs = ellipsoid_line_intersection(1, 1, p1, p2)

            @test length(xs) == 0
        end

        @testset "tangent line" begin
            p1, p2 = (1, 5, 0), (1, -5, 0)
            xs = ellipsoid_line_intersection(1, 1, p1, p2)

            @test length(xs) == 1
        end

        @testset "oblate ellipsoid" begin
            xs = ellipsoid_line_intersection(
                SEMIMAJOR_RADIUS,
                SEMIMINOR_RADIUS,
                (SEMIMAJOR_RADIUS * 2, 0, 0),
                (-SEMIMAJOR_RADIUS * 2, 0, 0),
            )

            @test length(xs) == 2
            @test all(isapprox(x[3], 0; atol=1e-9) for x in xs)
        end

        @testset "segment filter: $label" for (label, p1, p2, count) in (
            ("none", (2, 0, 0), (3, 0, 0), 0),
            ("one", (2, 0, 0), (0.5, 0, 0), 1),
            ("two", (-2, 0, 0), (2, 0, 0), 2),
        )
            @test length(ellipsoid_line_intersection(1, 1, p1, p2; only_between=true)) ==
                count
            @test length(ellipsoid_line_intersection(1, 1, p1, p2)) == 2
        end

        @testset "intersection properties" begin
            major, minor = 2, 1.5
            p1, p2 = (4, 0, 0), (-4, 0, 0)
            xs = ellipsoid_line_intersection(major, minor, p1, p2)

            for x in xs
                @test isapprox(x[2], 0; atol=1e-9)
                @test isapprox(x[3], 0; atol=1e-9)

                ellipsoid_eq = (x[1]^2 / major^2) + (x[2]^2 / minor^2) + (x[3]^2 / minor^2)
                @test isapprox(ellipsoid_eq, 1; atol=1e-9)
            end
        end

        @testset "return type" begin
            p1, p2 = (2, 0, 0), (-2, 0, 0)
            xs = ellipsoid_line_intersection(1, 1, p1, p2)

            @test xs isa Vector
            @test all(x isa Tuple for x in xs)
            @test all(length(x) == 3 for x in xs)
        end
    end

    @testset "gs_gs_distance" begin
        @testset "same location" begin
            gs, gs_mid = (0, 0, 0), (π / 4, -2π / 3, 100.0)
            dist = gs_gs_distance(gs, gs)
            dist_mid = gs_gs_distance(gs_mid, gs_mid)

            @test isapprox(dist, 0; atol=1)
            @test isapprox(dist_mid, 0; atol=1)
        end

        @testset "symmetry" begin
            gs1, gs2 = (0, 0, 0), (π / 4, π / 2, 0.0)
            dist1 = gs_gs_distance(gs1, gs2)
            dist2 = gs_gs_distance(gs2, gs1)

            @test isapprox(dist1, dist2; rtol=1e-9)
        end

        @testset "non-negative" begin
            test_pairs = [
                ((0, 0, 0), (π / 4, π / 4, 0.0)),
                ((π / 2, 0.0, 0.0), (-π / 2, 0.0, 0.0)),
                ((π / 4, -2π / 3, 100.0), (deg2rad(35), deg2rad(-110), 500.0)),
            ]
            dists = [gs_gs_distance(gs1, gs2) for (gs1, gs2) in test_pairs]

            @test all(dist >= 0 for dist in dists)
        end

        @testset "equator quarter circle" begin
            gs1, gs2 = (0, 0, 0), (0.0, π / 2, 0.0)
            dist = gs_gs_distance(gs1, gs2)
            expected_dist = (π / 2) * SEMIMAJOR_RADIUS

            @test isapprox(dist, expected_dist; rtol=0.01)
        end

        @testset "explicit format tags" begin
            gs1, gs2 = (0, 0, 0), (π / 4, π / 2, 0.0)
            dist = gs_gs_distance(gs1, gs2)
            dist_latlon = gs_gs_distance(Val(:lat_lon), gs1, gs2)

            @test isapprox(dist, dist_latlon; rtol=1e-9)
        end

        @testset "ECEF format" begin
            ecef1, ecef2 = (SEMIMAJOR_RADIUS, 0.0, 0.0), (0.0, SEMIMAJOR_RADIUS, 0.0)
            dist = gs_gs_distance(Val(:ECEF), ecef1, ecef2)
            expected_dist = (π / 2) * SEMIMAJOR_RADIUS

            @test isapprox(dist, expected_dist; rtol=0.01)
        end

        @testset "with altitude" begin
            gs_sea, gs_alt = (0, 0, 0), (0, 0, 1_000)
            dist = gs_gs_distance(gs_sea, gs_alt)

            @test isapprox(dist, 1_000; rtol=1e-9)
        end

        @testset "two altitude points" begin
            gs1, gs2 = (0, 0, 5_000), (0, 0, 10_000)
            dist = gs_gs_distance(gs1, gs2)

            @test dist > 0
            @test isapprox(dist, 5_000; rtol=1e-3)
        end

        @testset "poles" begin
            gs1, gs2 = (π / 2, 0, 0), (-π / 2, 0, 0)
            dist = gs_gs_distance(gs1, gs2)
            expected_dist = π * SEMIMINOR_RADIUS

            @test isapprox(dist, expected_dist; rtol=0.01)
        end

        @testset "equator antipode" begin
            gs1 = (0.0, 0.0, 0.0)
            gs2 = (0.0, π, 0.0)

            dist = gs_gs_distance(gs1, gs2)
            expected_dist = π * SEMIMAJOR_RADIUS
            @test isapprox(dist, expected_dist; rtol=0.01)
        end

        @testset "antipode off the equator" begin
            # For this pair, rounding puts the cosine of the central angle below -1.
            gs1 = (deg2rad(-12), deg2rad(-180))
            gs2 = (deg2rad(12), deg2rad(-180) + π)

            dist = gs_gs_distance(gs1, gs2)
            mean_radius = (SEMIMAJOR_RADIUS + SEMIMINOR_RADIUS) / 2
            @test dist ≈ π * mean_radius
        end

        @testset "return type" begin
            gs1, gs2 = (0, 0, 0), (π / 4, π / 4, 0.0)
            dist = gs_gs_distance(gs1, gs2)

            @test dist isa Number
            @test dist >= 0
        end

        @testset "short distances" begin
            gs1, gs2 = (0, 0, 0), (1e-6, 1e-6, 0.0)
            dist = gs_gs_distance(gs1, gs2)

            @test dist > 0
            @test dist < 1000
        end

        @testset "2-tuple input" begin
            gs1, gs2 = (0, 0), (0.0, π / 2)
            dist = gs_gs_distance(gs1, gs2)
            expected_dist = (π / 2) * SEMIMAJOR_RADIUS

            @test isapprox(dist, expected_dist; rtol=0.01)
        end

        @testset "GS input" begin
            gs1, gs2 = (π / 4, -2π / 3, 100.0), (deg2rad(35), deg2rad(-110), 500.0)
            dist = gs_gs_distance(gs1, gs2)

            @test gs_gs_distance(GS(gs1), GS(gs2)) == dist
            @test gs_gs_distance(GS(gs1), gs2) == dist
            @test gs_gs_distance(Val(:lat_lon), gs1, GS(gs2)) == dist
        end
    end

    @testset "Earth obstruction uses the connecting segment" begin
        obstructed = QuantumSatelliteTools.AstronomyGeometry._earth_obstructs_segment
        radius = SEMIMAJOR_RADIUS
        @test !obstructed((2radius, 0, 0), (3radius, 0, 0))
        @test !obstructed((3radius, 0, 0), (2radius, 0, 0))
        @test obstructed((-2radius, 0, 0), (2radius, 0, 0))
        @test obstructed((-radius, radius, 0), (radius, radius, 0))
        @test !obstructed((2radius, 0, 0), (2radius, 0, 0))
        @test obstructed((0, 0, 0), (0, 0, 0))
        @test obstructed((0, 0, -2SEMIMINOR_RADIUS), (0, 0, 2SEMIMINOR_RADIUS))
    end

    @testset "sat_sat_distance" begin
        iss_tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
        noaa_tle = read_tle(TEST_TLES[:NOAA18]; verify_checksum=false)
        iss = Propagators.init(Val(:SGP4), iss_tle)
        noaa = Propagators.init(Val(:SGP4), noaa_tle)
        epoch = iss.sgp4d.epoch

        @testset "Earth obstruction" begin
            @test sat_sat_distance!(iss, noaa; time=epoch) === nothing
            @test sat_sat_distance!(noaa, iss; time=epoch) === nothing
        end

        @testset "visible satellites" begin
            # These fixtures have an unobstructed line 30 minutes after their shared epoch.
            time = epoch + 30 / 1440
            distance = sat_sat_distance!(iss, noaa; time=time)
            @test distance isa Real
            @test isapprox(distance, 3.3602821542511987e6; rtol=1e-8)
            @test 1_000_000 < distance < 20_000_000
            @test isapprox(sat_sat_distance!(noaa, iss; time=time), distance; rtol=1e-9)
            @test isapprox(
                sat_sat_distance(iss_tle, noaa_tle; time=time), distance; rtol=1e-9
            )
            @test isapprox(
                sat_sat_distance!(iss, noaa; time=DateTime(2026, 8, 13, 0, 30)),
                distance;
                rtol=1e-9,
            )

            later_distance = sat_sat_distance!(iss, noaa; time=time + 1 / 1440)
            @test later_distance isa Real
            @test !isapprox(later_distance, distance; rtol=1e-6)
        end

        @testset "same satellite" begin
            distance = sat_sat_distance!(iss, iss; time=epoch)
            @test distance == 0
        end
    end

    @testset "sun_position" begin
        @testset "epoch $time" for time in (
            JD_J2000,
            JD_J2000 + 1,
            JD_J2000 + 365,
            JD_J2000 + 3650,
            DateTime(2000, 1, 1, 12),
        )
            sun = sun_position(time)
            @test sun isa AbstractVector
            @test length(sun) == 3
            @test isapprox(sqrt(sum(sun .^ 2)), AU_M; atol=2.5e9)
        end

        @testset "orbital motion" begin
            sun1 = sun_position(JD_J2000)
            sun2 = sun_position(JD_J2000 + 90)  # 90 days later

            cos_angle =
                (sun1[1] * sun2[1] + sun1[2] * sun2[2] + sun1[3] * sun2[3]) /
                (sqrt(sum(sun1 .^ 2)) * sqrt(sum(sun2 .^ 2)))
            angle = acos(clamp(cos_angle, -1, 1))

            @test isapprox(angle, π / 2; rtol=0.01)
        end

        @testset "random points all valid" begin
            rng = Xoshiro(42)
            for _ in 1:20
                point = Tuple(randn(rng, 3) .* 1e11)
                cond = light_at_point(point, JD_J2000)

                @test cond in [sunlight, penumbra, umbra]
            end
        end

        @testset "specific known cases" begin
            # Reference cases from SatelliteAnalysis.lighting_condition.
            time = DateTime(2021, 12, 8, 0, 0, 25)

            @testset "$expected" for (point, expected) in (
                ((1.06746e6, 3.22132e6, -6.2841e6), sunlight),
                ((2.52449e6, 4.89401e6, -4.54648e6), penumbra),
                ((3.9575e6, 5.91988e6, -489577.0), umbra),
            )
                @test light_at_point(point, time) == expected
            end

            @testset "direct sunlight" begin
                sun_pos = sun_position_mod(date_to_jd(time))
                point = sun_pos / norm(sun_pos) * 7000e3  # 7000 km in direction of Sun
                condition = light_at_point(point, time)

                @test condition == sunlight
            end
        end
    end
end

@testset "coordinate conversion" begin
    @test AstronomyGeometry._to_float64((1, 2)) === (1.0, 2.0)
    @test AstronomyGeometry._to_float64(1, 2, 3) === (1.0, 2.0, 3.0)
    @test AstronomyGeometry._to_float64(1, 2) === (1.0, 2.0)
    @test AstronomyGeometry._to_float64(SVector(1, 2, 3)) === SVector(1.0, 2.0, 3.0)
    @test AstronomyGeometry._JD_to_seconds(1) == 86400
    @test AstronomyGeometry._JD_to_seconds(-0.5) == -43200
end

@testset "finite evaluation epochs" begin
    sat, state = iss_state()
    Propagators.propagate!(sat, 60)
    previous_time = Propagators.last_instant(sat)
    other = Propagators.init(
        Val(:SGP4), read_tle(TEST_TLES[:NOAA18]; verify_checksum=false)
    )
    other_time = Propagators.last_instant(other)
    tle = read_tle(TEST_TLES[:ISS]; verify_checksum=false)
    point = (7e6, 0.0, 0.0)
    station = (0.0, 0.0)

    for T in (Float32, Float64, BigFloat), time in (T(NaN), T(Inf), T(-Inf))
        @test_throws ArgumentError AstronomyGeometry._to_JD(time)
        @test_throws ArgumentError eci_to_ecef(state; time)
        @test_throws ArgumentError eci_to_ecef(point; time)
        @test_throws ArgumentError eci_to_ecef(point...; time)
        @test_throws ArgumentError eci_to_geodetic(state; time)
        @test_throws ArgumentError eci_to_geodetic(point; time)
        @test_throws ArgumentError eci_to_geodetic(point...; time)
        @test_throws ArgumentError eci_to_ecef!(sat; time)
        @test_throws ArgumentError eci_to_geodetic!(sat; time)
        @test_throws ArgumentError sat_sat_distance!(sat, other; time)
        @test_throws ArgumentError sat_sat_distance(tle, tle; time)
        @test_throws ArgumentError sun_position(time)
        @test_throws ArgumentError light_at_point(point, time)
        @test_throws ArgumentError FreespaceChannels.FreespaceChannel(sat, station; time)
        @test_throws ArgumentError FreespaceChannels.FreespaceChannel(station, sat; time)
        @test_throws ArgumentError FreespaceChannels.FreespaceChannel(sat, other; time)
        @test Propagators.last_instant(sat) == previous_time
        @test Propagators.last_instant(other) == other_time
    end

    for time in (0, -1, 2451545, 2451545.0f0, 2451545.0, big"2451545.0", 1 // 2)
        @test AstronomyGeometry._to_JD(time) === time
    end
    @test AstronomyGeometry._to_JD(DateTime(2000, 1, 1, 12)) == JD_J2000
    @test all(isfinite, sun_position(0))
    @test all(isfinite, sun_position(-1))
end
