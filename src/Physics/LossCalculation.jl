"""
    LossCalculation

Geometric, atmospheric, and pointing-loss models for free-space channels, plus
separate reflector and entanglement-swapping loss factors.
"""
module LossCalculation

export dB_to_prob, prob_to_dB
export atmospheric_loss_dB, geometric_loss_dB, pointing_loss_dB
export reflector_loss_prob
export swapping_loss_prob, swapping_loss_dB
export total_loss_prob, total_loss_dB

using ..FreespaceChannels: FreespaceChannel

"""
    dB_to_prob(loss_dB::Real)

Convert a loss [dB] to the dimensionless loss fraction `1 - 10^(-loss_dB / 10)`.
Zero loss gives zero; positive infinite loss gives one. Inputs are not range-checked.

See also [`prob_to_dB`](@ref).
"""
function dB_to_prob(loss_dB::Real)
    # expm1 preserves small losses that subtraction from one would round away.
    return -expm1(loss_dB / -10 * log(oftype(float(loss_dB), 10)))
end

"""
    prob_to_dB(loss_prob::Real)

Convert a dimensionless loss fraction to loss [dB] as `-10log10(1 - loss_prob)`.
The nominal range is `[0, 1]`; one gives positive infinity. Throw `DomainError`
when the logarithm receives a negative real argument.

See also [`dB_to_prob`](@ref).
"""
function prob_to_dB(loss_prob::Real)
    # log1p preserves precision when the loss fraction is close to zero.
    return -10 * log1p(-loss_prob) / log(oftype(float(loss_prob), 10))
end

"""
    waist_radius(channel::FreespaceChannel)

Return the diffraction angle `1.22λ / Dₜ` [rad], using the channel wavelength
converted from [nm] to [m] and transmitter diameter [m].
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
    return 20 * log10(
        (channel.transmitter_diameter_m + channel.distance_m * waist_radius(channel)) /
        channel.receiver_diameter_m,
    )
end

"""
    atmosphere_distance(channel::FreespaceChannel; atmosphere_height_m=18e3)

Return the plane-parallel atmospheric path [m], bounded by `channel.distance_m`.
`atmosphere_height_m::Float64` is the layer top [m]; use the lower endpoint height
and elevation magnitude. Zero distance, layer height, or elevation returns zero.
Horizontal and satellite-pair atmospheric crossings are not modeled.

Throw `ArgumentError` for negative/nonfinite distance or layer height, or nonfinite
endpoint height/elevation. Finite below-surface endpoint heights are accepted.

See also [`atmospheric_loss_dB`](@ref).
"""
function atmosphere_distance(channel::FreespaceChannel; atmosphere_height_m::Float64=18e3)
    for arg in (channel.distance_m, atmosphere_height_m)
        if arg < 0 || !isfinite(arg)
            throw(ArgumentError("Argument must be nonnegative and finite, got $arg"))
        end
    end
    for arg in (channel.min_altitude_m, channel.elevation_angle_rad)
        if !isfinite(arg)
            throw(ArgumentError("Argument must be finite, got $arg"))
        end
    end
    if channel.distance_m == 0 ||
        atmosphere_height_m == 0 ||
        channel.elevation_angle_rad == 0
        return 0.0
    end
    # Plane-parallel layer: cap the slant path at the endpoint separation.
    available_height_m = max(0, atmosphere_height_m - channel.min_altitude_m)
    return min(
        channel.distance_m, available_height_m / abs(sin(channel.elevation_angle_rad))
    )
end

"""
    atmospheric_loss_dB(channel::FreespaceChannel)

Return atmospheric loss [dB] from [`atmosphere_distance`](@ref) [km] times the
coefficient [dB/km]: `550 => 0.13`, `690 => 0.01`, `850 => 0.41`, or `1550 => 0.01`,
indexed by wavelength [nm]. Stored weather conditions do not change this model.
Throw `ErrorException` for unsupported wavelengths.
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

Return pointing loss [dB] for transmission `exp(-8σ² / θ²)`. `pointing_jitter`
is σ [μrad]; θ is the diffraction angle [rad] from [`waist_radius`](@ref).
Throw `ArgumentError` for negative/nonfinite jitter.
"""
function pointing_loss_dB(channel::FreespaceChannel; pointing_jitter::Real=2.0)
    if pointing_jitter < 0 || !isfinite(pointing_jitter)
        throw(
            ArgumentError("Argument must be nonnegative and finite, got $pointing_jitter")
        )
    end
    jitter_ratio = pointing_jitter * 1e-6 / waist_radius(channel)
    # Convert exp(-8σ²/θ²) directly to dB to avoid exponential underflow.
    return (80 / log(10)) * jitter_ratio^2
end

"""
    reflector_loss_prob()

Return the fixed reflector loss fraction `0.05`. This contribution is not included
in [`total_loss_prob`](@ref).
"""
function reflector_loss_prob()
    return 0.05
end

"""
    swapping_loss_prob(; memory_read_write_loss=0.8)

Return the model's dimensionless entanglement-swapping loss fraction,
`0.5 * memory_read_write_loss`. The multiplier defaults to `0.8` and is not
range-checked. This contribution is not included in [`total_loss_prob`](@ref).

See also [`swapping_loss_dB`](@ref).
"""
function swapping_loss_prob(; memory_read_write_loss::Real=0.8)
    return 0.5 * memory_read_write_loss
end

"""
    swapping_loss_dB(; memory_read_write_loss=0.8)

Convert [`swapping_loss_prob`](@ref), with the same keyword and default, to loss [dB]
using [`prob_to_dB`](@ref).
"""
function swapping_loss_dB(; memory_read_write_loss::Real=0.8)
    return prob_to_dB(swapping_loss_prob(; memory_read_write_loss=memory_read_write_loss))
end

"""
    total_loss_dB(channel::FreespaceChannel)

Return the sum of geometric, atmospheric, and pointing losses [dB], using each
model's default keywords. Reflector and entanglement-swapping losses are excluded.

See also [`total_loss_prob`](@ref), [`geometric_loss_dB`](@ref),
[`atmospheric_loss_dB`](@ref), [`pointing_loss_dB`](@ref).
"""
function total_loss_dB(channel::FreespaceChannel)
    geometric_loss = geometric_loss_dB(channel)
    atmospheric_loss = atmospheric_loss_dB(channel)
    pointing_loss = pointing_loss_dB(channel)

    return geometric_loss + atmospheric_loss + pointing_loss
end

"""
    total_loss_prob(channel::FreespaceChannel)

Convert [`total_loss_dB`](@ref) to the dimensionless loss fraction
`1 - 10^(-loss_dB / 10)`. The result is not clamped to `[0, 1]`.
"""
function total_loss_prob(channel::FreespaceChannel)
    return dB_to_prob(total_loss_dB(channel))
end

end
