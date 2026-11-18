using Test: @test, @testset, @test_throws
using StaticArrays: SVector
using QuantumSatelliteTools.Helpers

@testset "Numerical helpers" begin
    @testset "loss conversions" begin
        for (decibels, fraction) in ((0.0, 0.0), (10.0, 0.9), (20.0, 0.99), (Inf, 1.0))
            @test dB_to_prob(decibels) ≈ fraction
            @test prob_to_dB(fraction) ≈ decibels
        end
        @test dB_to_prob(-10) ≈ -9
        @test prob_to_dB(-1) ≈ -3.010299956639812
        @test_throws DomainError prob_to_dB(1.1)
        @test isnan(dB_to_prob(NaN))
        @test isnan(prob_to_dB(NaN))
    end

    @testset "coordinate conversion" begin
        @test Helpers._to_float64((1, 2)) === (1.0, 2.0)
        @test Helpers._to_float64(1, 2, 3) === (1.0, 2.0, 3.0)
        @test Helpers._to_float64(1, 2) === (1.0, 2.0)
        @test Helpers._to_float64(SVector(1, 2, 3)) === SVector(1.0, 2.0, 3.0)
        @test Helpers._JD_to_seconds(1) == 86400
        @test Helpers._seconds_to_JD(43200) == 0.5
        @test Helpers._JD_to_seconds(-0.5) == -43200
    end

    @testset "scalar validation" begin
        for value in (0, 1, 0.0f0, big"1.0", 1 // 2)
            @test validate_non_negative_finite("value", value) === nothing
            @test Helpers._validate_timeout(value) === nothing
        end
        @test Helpers._validate_timeout(Inf) === nothing
        for value in (-1, -Inf, NaN, Inf)
            @test_throws ArgumentError validate_non_negative_finite("value", value)
        end
        for value in (-1, -Inf, NaN)
            @test_throws ArgumentError Helpers._validate_timeout(value)
        end
    end
    @testset "norm" begin
        @test norm((0, 0, 0)) == 0
        #! format: off
        cases = [
            (label="x axis", point=(1, 0, 0), expected=1, atol=1e-9, rtol=0),
            (label="y axis", point=(0, 1, 0), expected=1, atol=1e-9, rtol=0),
            (label="z axis", point=(0, 0, 1), expected=1, atol=1e-9, rtol=0),
            (label="3-4-5", point=(3, 4, 0), expected=5, atol=1e-9, rtol=0),
            (label="negative", point=(-3, -4, 0), expected=5, atol=1e-9, rtol=0),
            (label="diagonal", point=(1, 1, 1), expected=sqrt(3), atol=1e-9, rtol=0),
            (label="small", point=(1e-9, 1e-9, 1e-9), expected=sqrt(3) * 1e-9, atol=1e-9, rtol=0),
            (label="large", point=(1e10, 1e10, 1e10), expected=sqrt(3) * 1e10, atol=0, rtol=1e-9),
            (label="static vector", point=SVector(3, 4, 0), expected=5, atol=1e-9, rtol=0),
        ]
        #! format: on

        @testset "$(case.label)" for case in cases
            @test isapprox(norm(case.point), case.expected; atol=case.atol, rtol=case.rtol)
        end

        @testset "wrong dimension" begin
            @test_throws MethodError norm((1, 2))
            @test_throws MethodError norm((1, 2, 3, 4))
        end

        @testset "wrong type" begin
            @test_throws MethodError norm([1, 2, 3])
            @test_throws MethodError norm(("a", "b", "c"))
            @test_throws MethodError norm((1 + 1im, 2, 3))
        end
    end
end
