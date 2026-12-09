using Test: @testset, @test, @test_nowarn, @test_throws
using Statistics: mean
using Random: Xoshiro, rand, default_rng
using StaticArrays: SVector
using CSV: Rows

using Suppressor: @capture_out

using QuantumSatelliteTools
using QuantumSatelliteTools.AstronomyGeometry
using QuantumSatelliteTools.Network
using QuantumSatelliteTools.Satellites: Propagator
using QuantumSatelliteTools.FreespaceChannels: Conditions, clear, fog, rain, snow
using QuantumSatelliteTools.GroundStations

# Helpers

function haversine_for_tests(lat1, lon1, lat2, lon2)
    dlat, dlon = lat2 - lat1, lon2 - lon1
    a = sin(dlat / 2)^2 + cos(lat1) * cos(lat2) * sin(dlon / 2)^2
    return 6371 * 2 * asin(sqrt(a))
end

# Latitude and longitude [rad] of a `GS` or a station tuple.
function lat_lon(gs)
    station = GS(gs)
    return (station.latitude_rad, station.longitude_rad)
end

function check_min_distance_constraint(gses, min_dist)
    for i in eachindex(gses)
        for j in (i + 1):length(gses)
            d = haversine_for_tests(lat_lon(gses[i])..., lat_lon(gses[j])...)
            if d < min_dist * 0.99
                return false
            end
        end
    end
    return true
end

function is_approx_in(point, collection; atol=1e-3)
    return any(all(isapprox.(lat_lon(point), lat_lon(p); atol)) for p in collection)
end

function in_coord_range(gs::GS)
    return -π / 2 <= gs.latitude_rad <= π / 2 && -π <= gs.longitude_rad <= π
end

const NYC = (deg2rad(40.7), deg2rad(-73.9))
const LONDON = (deg2rad(51.5), deg2rad(-0.1))
const TOKYO = (deg2rad(35.7), deg2rad(139.7))
const SYDNEY = (deg2rad(-33.9), deg2rad(151.2))
const ST_PAUL = (deg2rad(44.95), deg2rad(-93.09))

@testset "GroundStations" begin
    @testset "station utilities" begin
        @test GroundStations._parse_lat_lon("45", "-90") == (deg2rad(45), deg2rad(-90))
        @test is_duplicate((0, 0), [(0.0, 0.0, 100.0)])
        @test !is_duplicate((1, 0), [(0.0, 0.0)])
        # A `GS` always has a height; a two-element tuple compares angles only.
        @test is_duplicate(GS(0, 0), [GS(0.0, 0.0)])
        @test is_duplicate((0, 0), [GS(0.0, 0.0, 100.0)])
        @test !is_duplicate(GS(0, 0), [(0.0, 0.0, 100.0)])
        @test !is_duplicate(GS(0, 0, 100), [GS(0.0, 0.0)])
    end

    @testset "is_outside_min_distance" begin
        @testset "basic functionality" begin
            @test is_outside_min_distance(π / 4, -2π / 3, [], 100) == true
            @test is_outside_min_distance(π / 4, π / 2, [(0, 0, 0)], 100) == true
            @test is_outside_min_distance(0, 0, [(1.7e-4, 1.7e-4, 0)], 500) == false
            @test is_outside_min_distance(π / 4, -2π / 3, [(π / 4, -2π / 3, 0)], 10) ==
                false
        end

        @testset "multiple stations" begin
            gses = [(0, 0, 0), (π / 18, π / 18, 0.0), (-π / 18, π / 18, 0)]
            @test is_outside_min_distance(π / 3, 2π / 3, gses, 100) == true
            @test is_outside_min_distance(1.7e-4, 1.7e-4, gses, 100) == false
        end

        @testset "geographic edge cases" begin
            @test is_outside_min_distance(0, π, [(0, 0, 0)], 1000) == true    # Antipodal
            @test is_outside_min_distance(π / 2, 0, [(0, 0, 0)], 100) == true   # North Pole
            @test is_outside_min_distance(0, -π, [(0, π, 0)], 100) == false   # Date line
        end

        @testset "distance thresholds" begin
            @test is_outside_min_distance(
                deg2rad(45.01), deg2rad(-120.01), [(π / 4, -2π / 3, 0)], 0
            ) == true
            @test is_outside_min_distance(1.7e-4, 1.7e-4, [(0, 0, 0)], 1) == true
            @test is_outside_min_distance(π / 18, π / 18, [(0, 0, 0)], 5000) == false
        end

        @testset "altitude variations" begin
            @test is_outside_min_distance(0, 0, [(0, 0, 0)], 10) == false
            @test is_outside_min_distance(0, 0, [(0, 0, 5000)], 10) == false
            @test is_outside_min_distance(0, 0, [(0, 0, 0), (0, 0, 1000)], 100) == false
        end

        @testset "dense station network" begin
            gses = [(deg2rad(i * 10), deg2rad(i * 10), 0) for i in -5:5 for j in -9:9]
            @test is_outside_min_distance(deg2rad(85), deg2rad(170), gses, 100) == true
        end

        @testset "return type" begin
            @test is_outside_min_distance(π / 4, π / 2, [], 100) isa Bool
        end

        @testset "error handling" begin
            for val in [-Inf, NaN, Inf]
                @test_throws ArgumentError is_outside_min_distance(val, 0, [], 100)
                @test_throws ArgumentError is_outside_min_distance(0, val, [], 100)
                @test_throws ArgumentError is_outside_min_distance(0, 0, [], val)
                for gs in [(val, 0, 0), (0, val, 0), (0, 0, val)]
                    @test_throws ArgumentError is_outside_min_distance(0, 0, [gs], 100)
                end
            end
            @test_throws ArgumentError is_outside_min_distance(0, 0, [], -100)
        end
    end

    @testset "is_land" begin
        @testset "known locations" begin
            # Land
            @test is_land(NYC) == true
            @test is_land(LONDON) == true
            @test is_land(TOKYO) == true
            @test is_land(SYDNEY) == true
            # Ocean (just offshore)
            @test is_land(deg2rad(40.6), deg2rad(-73.5)) == false  # Near NYC
            @test is_land(deg2rad(51.5), deg2rad(1)) == false      # Near London
            @test is_land(deg2rad(35.5), deg2rad(140)) == false    # Near Tokyo
            @test is_land(deg2rad(-33.9), deg2rad(152)) == false   # Near Sydney

            # Ocean
            @test is_land(π / 6, deg2rad(-50)) == false              # Mid-Atlantic
            @test is_land(0, deg2rad(-140)) == false               # Pacific Ocean
            @test is_land(π / 18, deg2rad(70)) == false              # Indian Ocean
        end

        @testset "special regions" begin
            # Poles
            @test is_land(π / 2, 0) == false                      # North Pole
            @test is_land(-π / 2, 0) == true                      # South Pole

            # Deserts
            @test is_land(π / 9, deg2rad(5)) == true              # Sahara Desert
            @test is_land(deg2rad(-25), deg2rad(133)) == true   # Australian Outback

            # Around Prime Meridian
            @test is_land(deg2rad(46), deg2rad(2)) == true      # Central France
            @test is_land(0, deg2rad(25)) == true               # Central Africa

            # Around International Date Line
            @test is_land(deg2rad(-41), deg2rad(175)) == true   # New Zealand
            @test is_land(π / 4, π) == false                      # Far from land

            # Around Equator
            @test is_land(0, π / 9) == true                       # Africa
            @test is_land(0, -2π / 3) == false                    # Pacific Ocean
        end

        @testset "return type" begin
            @test is_land((0, 0, 0)) isa Bool  # Tuple input
            @test is_land(GS(NYC)) == is_land(NYC) # Station input
            @test is_land(0, 0, 0) isa Bool    # Separate arguments
        end

        @testset "error handling" begin
            for val in [Inf, -Inf, NaN]
                @test_throws ArgumentError is_land(val, 0)
                @test_throws ArgumentError is_land(0, val)
            end
        end
    end

    @testset "generate_population_center_gses" begin
        @testset "basic generation" begin
            for n in [0, 1, 5, 10, 100]
                gses = generate_population_center_gses(n)
                @test length(gses) == n
                @test count(is_land, gses) >= 0.98 * n
                @test all(in_coord_range, gses)
            end
        end

        @testset "no duplicates" begin
            gses = generate_population_center_gses(20)
            @test length(unique(gses)) == length(gses)
        end

        @testset "min_distance parameter" begin
            gses = generate_population_center_gses(10; min_distance=500)
            @test check_min_distance_constraint(gses, 500)

            gses2 = generate_population_center_gses(10; min_distance=0)
            @test length(gses2) == 10
        end

        @testset "max_rows parameter" begin
            gses_small = generate_population_center_gses(10; max_rows=5)
            gses_large = generate_population_center_gses(10)    # max_rows = nothing
            @test 0 < length(gses_small) <= length(gses_large)
        end

        @testset "verbose parameter" begin
            @test_nowarn generate_population_center_gses(3)

            output = @capture_out generate_population_center_gses(
                5; max_rows=3, verbose=true
            )
            @test occursin("Row limit", output)
        end

        @testset "other_gses parameter: builder pattern" begin
            gses = generate_population_center_gses(5; other_gses=[NYC])
            @test length(gses) == 6
            @test is_approx_in(NYC, gses)
            existing = [NYC, LONDON, TOKYO, SYDNEY]
            gses = generate_population_center_gses(5; other_gses=existing)
            @test length(gses) == 9
            @test all(gs -> is_approx_in(gs, gses), existing)
            gses = generate_population_center_gses(5; other_gses=[])
            @test length(gses) == 5
            gses = generate_population_center_gses(5; other_gses=[NYC])
            gses2 = generate_population_center_gses(5; other_gses=[(NYC[1], NYC[2], 0)])
            @test length(gses) == length(gses2) == 6
        end

        @testset "other_gses parameter: distance constraint" begin
            min_dist = 1000
            gses = generate_population_center_gses(
                5; other_gses=[NYC], min_distance=min_dist
            )
            @test check_min_distance_constraint(gses, min_dist)
        end

        @testset "other_gses parameter: max_rows constraint" begin
            gses_small = generate_population_center_gses(10; other_gses=[NYC], max_rows=5)
            gses_large = generate_population_center_gses(
                10; other_gses=[NYC], max_rows=nothing
            )
            @test 1 <= length(gses_small) <= length(gses_large)
        end

        @testset "other_gses parameter: removes duplicates" begin
            existing = generate_population_center_gses(1)
            gses = generate_population_center_gses(5; other_gses=existing, min_distance=0.1)
            @test length(unique(gses)) == length(gses) == 6
        end

        @testset "return type" begin
            gses = generate_population_center_gses(5)
            @test gses isa Vector{GS}
            @test all(gs -> gs.height_m == 0, gses)
        end

        @testset "error handling" begin
            for val in [-Inf, -5, NaN, Inf]
                expected = val isa Integer ? ArgumentError : MethodError
                @test_throws expected generate_population_center_gses(val)
                @test_throws ArgumentError generate_population_center_gses(
                    5; min_distance=val
                )
            end
            for val in [-Inf, -5, NaN]
                @test_throws ArgumentError generate_population_center_gses(5; max_rows=val)
            end
            for val in [-Inf, NaN, Inf]
                for gses in [(val, 0, 0), (0, val, 0), (0, 0, val)]
                    @test_throws ArgumentError generate_population_center_gses(
                        5; other_gses=[gses]
                    )
                end
            end
        end
    end

    @testset "generate_population_center_gses (:rows)" begin
        @testset "basic generation and return type" begin
            for n in [0, 1, 5, 10, 100]
                rows = generate_population_center_gses(Val(:rows), n)
                @test rows isa Vector
                @test length(rows) == n
                @test all(r -> length(r) == 11, rows)
            end
        end

        @testset "catalog exhaustion returns partial results" begin
            catalog_size = count(_ -> true, Rows(GroundStations.CITY_DATA_FILE))
            rows = generate_population_center_gses(Val(:rows), catalog_size + 1)
            expected = Set(
                (parse(Float64, row.lat), parse(Float64, row.lng)) for
                row in Rows(GroundStations.CITY_DATA_FILE)
            )
            @test length(rows) == length(expected)
        end

        @testset "min_distance parameter" begin
            min_dist = 500
            rows = generate_population_center_gses(Val(:rows), 10; min_distance=min_dist)
            gses = [
                (deg2rad(parse(Float64, row.lat)), deg2rad(parse(Float64, row.lng))) for
                row in rows
            ]
            @test check_min_distance_constraint(gses, min_dist)
        end

        @testset "max_rows parameter" begin
            rows_small = generate_population_center_gses(Val(:rows), 100; max_rows=5)
            rows_large = generate_population_center_gses(Val(:rows), 100)   # max_rows = nothing
            @test 0 < length(rows_small) <= length(rows_large)
        end

        @testset "verbose parameter" begin
            @test_nowarn generate_population_center_gses(Val(:rows), 3)

            output = @capture_out generate_population_center_gses(
                Val(:rows), 5; max_rows=3, verbose=true
            )
            @test occursin("Row limit", output)
        end

        @testset "error handling" begin
            for val in [-Inf, -5, NaN, Inf]
                expected = val isa Integer ? ArgumentError : MethodError
                @test_throws expected generate_population_center_gses(Val(:rows), val)
                @test_throws ArgumentError generate_population_center_gses(
                    Val(:rows), 5; min_distance=val
                )
            end
            for val in [-Inf, -5, NaN]
                @test_throws ArgumentError generate_population_center_gses(
                    Val(:rows), 5; max_rows=val
                )
            end
        end
    end

    @testset "generate_city_gses" begin
        @testset "basic generation" begin
            gses = generate_city_gses(["New York", "London", "Tokyo", "Sydney"])
            @test length(gses) == 4
            @test all(is_land, gses)
            @test all(in_coord_range, gses)

            gses2 = generate_city_gses(Vector{String}())
            @test length(gses2) == 0
        end

        @testset "unknown city" begin
            gses = generate_city_gses(["New York", "XyzUnknownCity123", "London"])
            @test length(gses) == 2
        end

        @testset "case sensitivity" begin
            gses_lower = generate_city_gses(["new york", "london"])
            gses_upper = generate_city_gses(["NEW YORK", "LONDON"])
            gses_mixed = generate_city_gses(["New York", "London"])
            @test gses_lower == gses_upper == gses_mixed
        end

        @testset "duplicate city names" begin
            city_names = ["Paris", "Paris", "London"]
            gses = generate_city_gses(city_names)
            @test length(gses) == 2
        end

        @testset "special characters" begin
            city_names = ["São Paulo", "Montréal"]
            gses = generate_city_gses(city_names)
            @test length(gses) == 2
        end

        @testset "no duplicates" begin
            city_names = ["New York", "London", "Tokyo"]
            gses = generate_city_gses(city_names)
            @test length(unique(gses)) == length(gses)
        end

        @testset "verbose parameter" begin
            @test_nowarn generate_city_gses(["New York", "UnknownCity123"])

            output = @capture_out generate_city_gses(
                ["New York", "UnknownCity123"];
                other_gses=generate_city_gses(["New York"]),
                verbose=true,
            )
            @test occursin("unknowncity123", output)
            @test occursin("Duplicate", output)
        end

        @testset "other_gses parameter: builder pattern" begin
            gses = generate_city_gses(["London", "Tokyo", "Sydney"]; other_gses=[NYC])
            @test length(gses) == 4
            @test is_approx_in(NYC, gses)
            gses = generate_city_gses(["London", "Tokyo"]; other_gses=[NYC, SYDNEY])
            @test length(gses) == 4
            @test all(gs -> is_approx_in(gs, gses), [NYC, SYDNEY])
            gses = generate_city_gses(["London", "Tokyo"]; other_gses=[])
            @test length(gses) == 2
            gses = generate_city_gses(["London", "Tokyo"]; other_gses=[NYC])
            gses2 = generate_city_gses(
                ["London", "Tokyo"]; other_gses=[(NYC[1], NYC[2], 0)]
            )
            @test length(gses) == length(gses2) == 3
            @test all(gs::GS -> is_approx_in(gs, gses2), gses)
        end

        @testset "other_gses parameter: removes duplicates" begin
            existing = generate_city_gses(["New York"])
            gses = generate_city_gses(["New York", "London", "Tokyo"]; other_gses=existing)
            @test length(gses) == 3
        end

        @testset "return type" begin
            gses = generate_city_gses(["New York", "London", "Tokyo"])
            @test gses isa Vector{GS}
            @test all(gs -> gs.height_m == 0, gses)
        end

        @testset "error handling" begin
            for val in [-Inf, NaN, Inf]
                for gses in [(val, 0, 0), (0, val, 0), (0, 0, val)]
                    @test_throws ArgumentError generate_city_gses(
                        ["New York"]; other_gses=[gses]
                    )
                end
            end
        end
    end

    @testset "generate_random_gses" begin
        @testset "basic generation" begin
            for n in [0, 1, 5, 10, 100]
                gses = generate_random_gses(n; seed=42)
                @test length(gses) == n
                @test all(in_coord_range, gses)
            end
        end

        @testset "distribution" begin
            gses = generate_random_gses(100; seed=42)
            lats = [gs.latitude_rad for gs in gses]
            lons = [gs.longitude_rad for gs in gses]
            @test minimum(lats) < 0 && maximum(lats) > 0
            @test minimum(lons) < 0 && maximum(lons) > 0
        end

        @testset "no duplicates" begin
            gses = generate_random_gses(20)
            @test length(unique(gses)) == length(gses)
        end

        @testset "force_land parameter" begin
            gses = generate_random_gses(20; force_land=true, seed=42)
            @test all(is_land, gses)
        end

        @testset "min_distance parameter" begin
            gses = generate_random_gses(20; min_distance=1000, seed=42)
            @test check_min_distance_constraint(gses, 1000)
        end

        @testset "max_attempts parameter" begin
            gses = generate_random_gses(100; max_attempts=10, seed=42)
            @test 1 <= length(gses) <= 10

            gses = generate_random_gses(
                5; max_attempts=100, force_land=true, min_distance=500, seed=42
            )
            @test length(gses) <= 5
            @test all(is_land, gses)

            gses = generate_random_gses(50; force_land=true, max_attempts=25, seed=42)
            @test length(gses) <= 25
            @test all(is_land, gses)

            output = @capture_out generate_random_gses(
                50; force_land=true, max_attempts=25, verbose=true, seed=42
            )
            @test occursin("Attempt limit", output)
        end

        @testset "seed parameter" begin
            gses1 = generate_random_gses(10; seed=12345)
            gses2 = generate_random_gses(10; seed=12345)
            @test gses1 == gses2

            gses3 = generate_random_gses(10; seed=11111)
            @test gses1 != gses3
        end

        @testset "verbose parameter" begin
            @test_nowarn generate_random_gses(5)

            output = @capture_out generate_random_gses(5; verbose=true)
            @test occursin("Generating", output)
        end

        @testset "other_gses parameter: builder pattern" begin
            gses = generate_random_gses(5; other_gses=[NYC], seed=42)
            @test length(gses) == 6
            @test is_approx_in(NYC, gses)

            gses = generate_random_gses(5; other_gses=[NYC, LONDON], seed=42)
            @test length(gses) == 7
        end

        @testset "other_gses parameter: distance constraint" begin
            min_dist = 1000
            gses = generate_random_gses(5; other_gses=[NYC], min_distance=min_dist, seed=42)
            @test check_min_distance_constraint(gses, min_dist)
        end

        @testset "other_gses parameter: max_attempts constraint" begin
            gses_small = generate_random_gses(10; other_gses=[NYC], max_attempts=5, seed=42)
            gses_large = generate_random_gses(10; other_gses=[NYC], seed=42)
            @test 1 <= length(gses_small) <= length(gses_large)
        end

        @testset "other_gses parameter: force_land constraint" begin
            gses = generate_random_gses(
                5; other_gses=[NYC], force_land=true, min_distance=500, seed=42
            )
            @test all(is_land, gses)
        end

        @testset "other_gses parameter: consistency" begin
            existing = [NYC, LONDON]
            gses1 = generate_random_gses(5; other_gses=existing, seed=42)
            gses2 = generate_random_gses(5; other_gses=existing, seed=42)
            @test gses1 == gses2
        end

        @testset "return type" begin
            gses = generate_random_gses(5)
            @test gses isa Vector{GS}
            @test all(gs -> gs.height_m == 0, gses)
        end

        @testset "error handling" begin
            for val in [-Inf, -5, NaN, Inf]
                expected = val isa Integer ? ArgumentError : MethodError
                @test_throws expected generate_random_gses(val)
                @test_throws ArgumentError generate_random_gses(5; min_distance=val)
            end
            for val in [-Inf, -5, NaN]
                @test_throws ArgumentError generate_random_gses(5; max_attempts=val)
            end
            for val in [-Inf, NaN, Inf]
                for gses in [(val, 0, 0), (0, val, 0), (0, 0, val)]
                    @test_throws ArgumentError generate_random_gses(5; other_gses=[gses])
                end
            end
        end
    end

    @testset "generate_equispaced_gses" begin
        @testset "odd n values" begin
            for n in [1, 3, 5, 11, 21, 101]
                gses = generate_equispaced_gses(n)
                @test length(gses) == n
                @test all(in_coord_range, gses)
            end
        end

        @testset "even n handling" begin
            for n in [2, 4, 6, 8, 10]
                @test_throws ErrorException generate_equispaced_gses(n)

                gses = generate_equispaced_gses(n; fail_on_even=false)
                @test length(gses) == n + 1
            end

            gses = generate_equispaced_gses(7; fail_on_even=false)
            @test length(gses) == 7  # Should not increment odd numbers
        end

        @testset "no duplicates" begin
            gses = generate_equispaced_gses(25)
            @test length(unique(gses)) == length(gses)
        end

        @testset "distribution" begin
            gses = generate_equispaced_gses(25)
            lats = [gs.latitude_rad for gs in gses]
            lons = [gs.longitude_rad for gs in gses]
            @test maximum(lats) - minimum(lats) > π / 2
            @test minimum(lats) < 0 && maximum(lats) > 0
            @test minimum(lons) < 0 && maximum(lons) > 0

            gses = generate_equispaced_gses(17)
            avg_dist = mean(
                haversine_for_tests(lat_lon(gses[i])..., lat_lon(gses[j])...) for
                i in eachindex(gses) for j in (i + 1):length(gses)
            )
            @test avg_dist > 1000  # More than 1000 km for 17 points
        end

        @testset "return type" begin
            gses = generate_equispaced_gses(5)
            @test gses isa Vector{GS}
            @test all(gs -> gs.height_m == 0, gses)
        end

        @testset "error handling" begin
            for val in [-Inf, -5, NaN, Inf]
                expected = val isa Integer ? ArgumentError : MethodError
                @test_throws expected generate_equispaced_gses(val)
            end
        end
    end

    @testset "generate_grid_gses" begin
        @testset "basic parameters" begin
            gses = generate_grid_gses()
            @test length(gses) > 0

            gses_dense = generate_grid_gses(equatorial_distance_km=200)
            gses_sparse = generate_grid_gses(equatorial_distance_km=800)
            @test length(gses_dense) > length(gses_sparse)
        end

        @testset "coordinate ranges" begin
            gses = generate_grid_gses(equatorial_distance_km=200)
            @test all(in_coord_range, gses)

            near_equator = count(gs::GS -> abs(gs.latitude_rad) < π / 6, gses)
            near_poles = count(gs::GS -> abs(gs.latitude_rad) > 5 * π / 12, gses)
            @test near_equator > near_poles
        end

        @testset "global coverage" begin
            gses = generate_grid_gses(equatorial_distance_km=600)
            lons = [gs.longitude_rad for gs in gses]
            lats = [gs.latitude_rad for gs in gses]
            @test minimum(lons) < -π / 2 && maximum(lons) > π / 2
            @test minimum(lats) < -π / 4 && maximum(lats) > π / 4
        end

        @testset "no duplicates" begin
            gses = generate_grid_gses()
            @test length(unique(gses)) == length(gses)
        end

        @testset "force_land parameter" begin
            gses_all = generate_grid_gses(equatorial_distance_km=500)
            gses_land = generate_grid_gses(equatorial_distance_km=500; force_land=true)
            @test length(gses_land) <= length(gses_all)

            @test all(is_land, gses_land)
        end

        @testset "discount_func parameter" begin
            discount_identity = lat_rad -> 0
            gses = generate_grid_gses(
                equatorial_distance_km=500; discount_func=discount_identity
            )
            @test length(gses) > 0

            discount_poles = lat_rad -> abs(lat_rad) / (π / 2)
            gses = generate_grid_gses(
                equatorial_distance_km=500; discount_func=discount_poles
            )

            near_poles = count(gs::GS -> abs(gs.latitude_rad) > 5 * π / 12, gses)
            near_equator = count(gs::GS -> abs(gs.latitude_rad) < π / 8, gses)
            @test near_equator >= near_poles
        end

        @testset "equatorial_distance_km parameter" begin
            gses = generate_grid_gses(equatorial_distance_km=500)
            near_equator = count(gs::GS -> abs(gs.latitude_rad) < 0.1, gses)
            @test near_equator > 0

            gses = generate_grid_gses(equatorial_distance_km=2000)
            @test length(gses) >= 1

            gses = generate_grid_gses(equatorial_distance_km=100)
            @test length(gses) > 100
        end

        @testset "force_land with discount_func" begin
            discount = lat_rad -> 0.3 * abs(lat_rad)
            gses = generate_grid_gses(
                equatorial_distance_km=500; force_land=true, discount_func=discount
            )
            @test length(gses) > 0
        end

        @testset "discount_func affects spacing" begin
            discount_none = lat_rad -> 0
            discount_heavy = lat_rad -> abs(lat_rad)

            gses_none = generate_grid_gses(
                equatorial_distance_km=500; discount_func=discount_none
            )
            gses_heavy = generate_grid_gses(
                equatorial_distance_km=500; discount_func=discount_heavy
            )

            @test length(gses_heavy) <= length(gses_none)
        end

        @testset "other_gses parameter: builder pattern" begin
            existing = [NYC, LONDON]
            gses = generate_grid_gses(equatorial_distance_km=500; other_gses=existing)
            @test length(gses) >= length(existing)
            @test all(gs -> is_approx_in(gs, gses), existing)
        end

        @testset "other_gses parameter: with force_land" begin
            gses = generate_grid_gses(
                equatorial_distance_km=500; other_gses=[NYC], force_land=true
            )
            @test all(is_land, gses)
        end

        @testset "return type" begin
            gses = generate_grid_gses()
            @test gses isa Vector{GS}
            @test all(gs -> gs.height_m == 0, gses)
        end

        @testset "error handling" begin
            for val in [-Inf, -5, NaN, Inf]
                expected = val isa Integer ? ArgumentError : TypeError
                @test_throws expected generate_grid_gses(equatorial_distance_km=val)
            end
        end
    end
    @testset "generation contracts" begin
        existing = [(0, 0, 100), (0, 0, 100)]
        original = copy(existing)
        results = (
            ("population", generate_population_center_gses(0; other_gses=existing)),
            ("cities", generate_city_gses(String[]; other_gses=existing)),
            ("random", generate_random_gses(0; other_gses=existing, seed=1)),
            (
                "grid",
                generate_grid_gses(; equatorial_distance_km=40000, other_gses=existing),
            ),
        )
        for (name, result) in results
            @testset "$name" begin
                @test result isa Vector{GS}
                @test result[1:2] == [GS(0.0, 0.0, 100.0), GS(0.0, 0.0, 100.0)]
            end
        end
        @test existing == original
        @test !is_outside_min_distance(1, 1, [(0.0, 0.0)], typemax(Int))
        retained = [SVector(0, 0, 100)]
        @test first(generate_random_gses(0; other_gses=retained)) === GS(0.0, 0.0, 100.0)
        @test_throws ArgumentError generate_population_center_gses(-1)
        @test_throws ArgumentError generate_population_center_gses(Val(:rows), -1)
        @test_throws ArgumentError generate_random_gses(-1)
        @test_throws ArgumentError generate_equispaced_gses(-1)
        @test isempty(generate_equispaced_gses(0))
        @test isempty(generate_equispaced_gses(0; fail_on_even=false))

        first_city = generate_population_center_gses(1)
        next_city = generate_population_center_gses(1; other_gses=first_city)
        @test first(next_city) == only(first_city)
        @test length(next_city) == 2
        @test next_city[2] != next_city[1]
        @test generate_population_center_gses(1; other_gses=first_city, max_rows=1) ==
            first_city
        @test generate_population_center_gses(1; other_gses=first_city, max_rows=0) ==
            first_city
        @test isempty(generate_population_center_gses(Val(:rows), 1; max_rows=0))
        @test isempty(generate_random_gses(1; max_attempts=0, seed=42))
        @test generate_random_gses(0; other_gses=[(0, 0)], force_land=true, seed=42) ==
            [GS(0.0, 0.0)]
        candidate = generate_random_gses(1; seed=42)
        @test generate_random_gses(1; other_gses=candidate, max_attempts=1, seed=42) ==
            candidate
        @test generate_random_gses(1; other_gses=candidate, min_distance=1e9, seed=42) ==
            candidate
        grid = generate_grid_gses(; equatorial_distance_km=40000)
        extended = generate_grid_gses(;
            equatorial_distance_km=40000, other_gses=[first(grid)]
        )
        @test length(extended) == length(grid)
        @test length(unique(extended)) == length(extended)
        for bad in (0.5, -1, Inf, NaN)
            @test_throws ArgumentError generate_population_center_gses(1; max_rows=bad)
            @test_throws ArgumentError generate_random_gses(1; max_attempts=bad)
        end
        @test_throws ArgumentError generate_grid_gses(; equatorial_distance_km=0)
        @test_throws ArgumentError generate_grid_gses(; other_gses=[(Inf, 0)])
        for adjustment in (-500, -501, Inf, NaN, nothing)
            @test_throws ArgumentError generate_grid_gses(;
                equatorial_distance_km=500, discount_func=lat -> adjustment
            )
        end
    end

    @testset "independent RNGs" begin
        rng = Xoshiro(42)
        reference = Xoshiro(42)
        @test generate_random_gses(5; rng) == generate_random_gses(5; rng=reference)
        @test rand(rng) == rand(reference)
        @test generate_random_gses(5; seed=42) == generate_random_gses(5; rng=Xoshiro(42))
        untouched = copy(default_rng())
        generate_random_gses(5; seed=123)
        @test rand(default_rng()) == rand(untouched)
        for seed in (false, true, -1)
            @test_throws ArgumentError generate_random_gses(1; seed)
        end
        @test_throws ArgumentError generate_random_gses(1; rng=Xoshiro(1), seed=1)
        @test generate_random_gses(0; rng=Xoshiro(1)) == GS[]
    end
end

@testset "Spacing numeric types and validation" begin
    for spacing in (0, 1, 0.0f0, big"1.0", 1 // 2)
        @test is_outside_min_distance(0, 0, GS[], spacing)
    end
    for spacing in (-1, -Inf, NaN, Inf)
        @test_throws ArgumentError is_outside_min_distance(0, 0, GS[], spacing)
    end
end
