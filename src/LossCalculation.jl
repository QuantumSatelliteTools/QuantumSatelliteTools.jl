"""
    LossCalculation

Geometric, atmospheric, and pointing-loss models for free-space channels, plus
separate reflector and entanglement-swapping loss factors.
"""
module LossCalculation

export atmospheric_loss_dB, geometric_loss_dB, pointing_loss_dB
export reflector_loss
export swapping_loss, swapping_loss_dB
export total_loss, total_loss_dB

using ..FreespaceChannels: FreespaceChannel
using ..Helpers: dB_to_prob, prob_to_dB

"""
    waist_radius(channel::FreespaceChannel)

Return the diffraction angle `1.22λ / Dₜ` [rad], using the channel wavelength
converted from [nm] to [m] and the transmitter diameter [m]. This factor is used
by the geometric spreading and pointing-loss models.
"""
function waist_radius(channel::FreespaceChannel)
    return 1.22 * (channel.wavelength_nm * 1e-9) / channel.transmitter_diameter_m
end

"""
    geometric_loss_dB(channel::FreespaceChannel)

Compute geometric loss [dB] as `20log10((Dₜ + Lθ) / Dᵣ)`, using link length `L` [m],
transmitter and receiver diameters [m], and the diffraction angle from
[`waist_radius`](@ref). The result is not clamped to nonnegative values.
"""
function geometric_loss_dB(channel::FreespaceChannel)
    return 20*log10(
        (channel.transmitter_diameter_m + channel.distance_m * waist_radius(channel)) /
            channel.receiver_diameter_m,
    )
end

"""
    atmosphere_distance(channel::FreespaceChannel; atmosphere_height_m=18e3)

Estimate the channel path length [m] inside an atmospheric layer whose upper
height is `atmosphere_height_m::Float64` [m], defaulting to `18e3`.
Use the channel elevation and `min_altitude_m` to limit the vertical path;
exactly zero elevation returns zero. Input heights and the result are not clamped.

See also [`atmospheric_loss_dB`](@ref).
"""
function atmosphere_distance(channel::FreespaceChannel; atmosphere_height_m::Float64=18e3)
    if channel.elevation_angle_rad == 0
        atmospheric_distance_m = 0
    else
        vertical_distance_m = channel.distance_m * sin(channel.elevation_angle_rad)
        atmospheric_height_m = min(
            vertical_distance_m, atmosphere_height_m - channel.min_altitude_m
        )
        atmospheric_distance_m = atmospheric_height_m / sin(channel.elevation_angle_rad)
    end
    return atmospheric_distance_m
end

"""
    atmospheric_loss_dB(channel::FreespaceChannel)

Compute atmospheric loss [dB] by multiplying the path length from
[`atmosphere_distance`](@ref), converted to [km], by a wavelength-specific
coefficient [dB/km]. Supported wavelengths [nm] and coefficients are
`550 => 0.13`, `690 => 0.01`, `850 => 0.41`, and `1550 => 0.01`.
The stored atmospheric condition does not alter this model.

# Throws

- `ErrorException` if the wavelength is not one of the supported values.
"""
function atmospheric_loss_dB(channel::FreespaceChannel)
    atmospheric_distance_m = atmosphere_distance(channel)

    if channel.wavelength_nm == 550
        attenuation_db_per_km = 0.13
    elseif channel.wavelength_nm == 690
        attenuation_db_per_km = 0.01
    elseif channel.wavelength_nm == 850
        attenuation_db_per_km = 0.41
    elseif channel.wavelength_nm == 1550
        attenuation_db_per_km = 0.01
    else
        error("Molecular absorption is not defined for other wavelengths")
    end

    return attenuation_db_per_km * (atmospheric_distance_m / 1000)
end

"""
    pointing_loss_dB(channel::FreespaceChannel; pointing_jitter=2.0)

Compute pointing loss [dB] from the factor `exp(-8σ² / θ²)`, converting
`pointing_jitter::Real` from [μrad] to [rad] for `σ`. The default jitter is `2.0`;
`θ` is the diffraction angle from [`waist_radius`](@ref).
"""
function pointing_loss_dB(channel::FreespaceChannel; pointing_jitter::Real=2.0)
    pointing_transmittance = exp(-8 * (pointing_jitter * 1e-6)^2 / waist_radius(channel)^2)

    return -10 * log10(pointing_transmittance)
end

"""
    reflector_loss()

Return the fixed reflector loss fraction `0.05`. This contribution is not included
in [`total_loss`](@ref).
"""
function reflector_loss()
    return 0.05
end

"""
    swapping_loss(; memory_read_write_loss=0.8)

Return the model's dimensionless entanglement-swapping loss fraction,
`0.5 * memory_read_write_loss`. The multiplier defaults to `0.8` and is not
range-checked. This contribution is not included in [`total_loss`](@ref).

See also [`swapping_loss_dB`](@ref).
"""
function swapping_loss(; memory_read_write_loss::Real=0.8)
    # Bell-state measurement factor
    return 0.5 * memory_read_write_loss
end

"""
    swapping_loss_dB(; memory_read_write_loss=0.8)

Convert [`swapping_loss`](@ref), with the same keyword and default, to loss [dB]
using `Helpers.prob_to_dB`.
"""
function swapping_loss_dB(; memory_read_write_loss::Real=0.8)
    return prob_to_dB(swapping_loss(; memory_read_write_loss=memory_read_write_loss))
end

"""
    total_loss_dB(channel::FreespaceChannel)

Return the sum of geometric, atmospheric, and pointing losses [dB], using each
model's default keywords. Reflector and entanglement-swapping losses are excluded.

See also [`total_loss`](@ref), [`geometric_loss_dB`](@ref),
[`atmospheric_loss_dB`](@ref), [`pointing_loss_dB`](@ref).
"""
function total_loss_dB(channel::FreespaceChannel)
    geometric_loss = geometric_loss_dB(channel)
    atmospheric_loss = atmospheric_loss_dB(channel)
    pointing_loss = pointing_loss_dB(channel)

    return geometric_loss + atmospheric_loss + pointing_loss
end

"""
    total_loss(channel::FreespaceChannel)

Convert [`total_loss_dB`](@ref) to the dimensionless loss fraction
`1 - 10^(-loss_dB / 10)`. The result is not clamped to `[0, 1]`.
"""
function total_loss(channel::FreespaceChannel)
    return dB_to_prob(total_loss_dB(channel))
end

end
