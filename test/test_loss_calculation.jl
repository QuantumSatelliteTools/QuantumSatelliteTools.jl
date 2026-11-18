using Test: @test, @testset, @test_throws
using QuantumSatelliteTools.FreespaceChannels: FreespaceChannel
using QuantumSatelliteTools.LossCalculation
using QuantumSatelliteTools.Types: clear, rain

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
        @test geometric_loss_dB(channel) ≈ 0 atol=1e-12
        @test pointing_loss_dB(channel; pointing_jitter=0) == 0
        @test pointing_loss_dB(channel; pointing_jitter=1) ≈ 34.74355855226014
        @test pointing_loss_dB(channel) ≈ 4 * pointing_loss_dB(channel; pointing_jitter=1)
    end

    @testset "atmospheric path geometry" begin
        for (distance, elevation, altitude, expected) in (
            (1000, 0, 0, 0),
            (1000, π/2, 0, 1000),
            (100_000, π/2, 0, 18_000),
            (100_000, π/6, 1000, 34_000),
        )
            channel = FreespaceChannel(distance, elevation; min_altitude_m=altitude)
            @test LossCalculation.atmosphere_distance(channel) ≈ expected
        end
        channel = FreespaceChannel(100_000, π/2)
        @test LossCalculation.atmosphere_distance(channel; atmosphere_height_m=10_000.0) ≈
            10_000
    end

    @testset "wavelength coefficients" begin
        for (wavelength, expected) in ((550, 0.13), (690, 0.01), (850, 0.41), (1550, 0.01))
            channel = FreespaceChannel(1000, π/2; wavelength_nm=wavelength)
            @test atmospheric_loss_dB(channel) ≈ expected
        end
        @test_throws ErrorException atmospheric_loss_dB(
            FreespaceChannel(1000, π/2; wavelength_nm=777)
        )
        @test atmospheric_loss_dB(FreespaceChannel(1000, π/2; conditions=rain)) ==
            atmospheric_loss_dB(FreespaceChannel(1000, π/2; conditions=clear))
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
        @test total_loss(channel) ≈ 1 - 10^(-components / 10)
        @test reflector_loss() == 0.05
        @test swapping_loss() == 0.4
        @test swapping_loss(; memory_read_write_loss=0) == 0
        @test swapping_loss(; memory_read_write_loss=1) == 0.5
        @test swapping_loss_dB(; memory_read_write_loss=1) ≈ 3.010299956639812
    end
end
