using Test: @test, @testset, @test_throws
using QuantumSatelliteTools.FreespaceChannels: FreespaceChannel
using QuantumSatelliteTools.LossCalculation
using QuantumSatelliteTools.FreespaceChannels: clear, rain

@testset "LossCalculation" begin
    @testset "geometric and pointing losses" begin
        # Choose wavelength and aperture so the diffraction angle is exactly 1 μrad.
        channel = FreespaceChannel(
            1e6,
            0;
            transmitter_diameter_m=1.22,
            receiver_diameter_m=2.22,
            wavelength_nm=1000,
        )
        @test LossCalculation.waist_radius(channel) ≈ 1e-6
        @test geometric_loss_dB(channel) ≈ 0 atol = 1e-12
        @test pointing_loss_dB(channel; pointing_jitter=0) == 0
        @test pointing_loss_dB(channel; pointing_jitter=1) ≈ 34.74355855226014
        @test pointing_loss_dB(channel; pointing_jitter=100) ≈ 347435.5855226014
        @test_throws ArgumentError pointing_loss_dB(channel; pointing_jitter=-1)
        @test_throws ArgumentError pointing_loss_dB(channel; pointing_jitter=Inf)
        @test pointing_loss_dB(channel) ≈ 4 * pointing_loss_dB(channel; pointing_jitter=1)
    end

    @testset "atmospheric path geometry" begin
        for (distance, elevation, altitude, expected) in (
            (1000, 0, 0, 0),
            (1000, π / 2, 20000, 0),
            (1000, π / 2, 18000, 0),
            (1000, π / 2, 17999, 1),
            (1000, -π / 6, 17900, 200),
            (1000, π / 2, 0, 1000),
            (100_000, π / 2, 0, 18_000),
            (100_000, π / 6, 1000, 34_000),
        )
            channel = FreespaceChannel(distance, elevation; min_altitude_m=altitude)
            @test LossCalculation.atmosphere_distance(channel) ≈ expected
        end
        @test atmospheric_loss_dB(FreespaceChannel(1000, π / 2; min_altitude_m=20000)) == 0
        zero_distance = FreespaceChannel(0, π / 2)
        @test LossCalculation.atmosphere_distance(zero_distance) === 0.0
        @test atmospheric_loss_dB(zero_distance) === 0.0
        for altitude in (-100, 0, 100)
            channel = FreespaceChannel(1000, π / 2; min_altitude_m=altitude)
            @test LossCalculation.atmosphere_distance(channel; atmosphere_height_m=0.0) ===
                0.0
        end
        for height in (-1.0, -Inf, Inf, NaN)
            @test_throws ArgumentError LossCalculation.atmosphere_distance(
                zero_distance; atmosphere_height_m=height
            )
        end
        channel = FreespaceChannel(100_000, π / 2)
        @test LossCalculation.atmosphere_distance(channel; atmosphere_height_m=10_000.0) ≈
            10_000
    end

    @testset "wavelength coefficients" begin
        for (wavelength, expected) in ((550, 0.13), (690, 0.01), (850, 0.41), (1550, 0.01))
            channel = FreespaceChannel(1000, π / 2; wavelength_nm=wavelength)
            @test atmospheric_loss_dB(channel) ≈ expected
        end
        @test_throws ErrorException atmospheric_loss_dB(
            FreespaceChannel(1000, π / 2; wavelength_nm=777)
        )
        @test atmospheric_loss_dB(FreespaceChannel(1000, π / 2; conditions=rain)) ==
            atmospheric_loss_dB(FreespaceChannel(1000, π / 2; conditions=clear))
    end

    @testset "composition and independent factors" begin
        channel = FreespaceChannel(
            1e6,
            0;
            transmitter_diameter_m=1.22,
            receiver_diameter_m=2.22,
            wavelength_nm=1550,
        )
        components =
            geometric_loss_dB(channel) +
            atmospheric_loss_dB(channel) +
            pointing_loss_dB(channel)
        @test total_loss_dB(channel) ≈ components
        @test total_loss_prob(channel) ≈ 1 - 10^(-components / 10)
        @test reflector_loss_prob() == 0.05
        @test swapping_loss_prob() == 0.4
        @test swapping_loss_prob(; memory_read_write_loss=0) == 0
        @test swapping_loss_prob(; memory_read_write_loss=1) == 0.5
        @test swapping_loss_dB(; memory_read_write_loss=1) ≈ 3.010299956639812
    end
end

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

@testset "small probability conversions" begin
    for T in (Float32, Float64, BigFloat)
        loss = T(1e-16)
        expected = -expm1(-BigFloat(loss) * log(big(10)) / 10)
        @test dB_to_prob(loss) > 0
        @test dB_to_prob(loss) ≈ T(expected)
        @test prob_to_dB(dB_to_prob(loss)) ≈ loss
    end
    @test dB_to_prob(Inf) == 1
    @test prob_to_dB(1) == Inf
    @test_throws DomainError prob_to_dB(1.01)
end
